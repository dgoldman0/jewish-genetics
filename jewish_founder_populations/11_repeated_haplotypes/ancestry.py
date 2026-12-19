"""Local genealogy benchmark with linked chromosomes and the six frozen histories."""
import sys,time,copy
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from regions import *
sys.path[:0]=[str(D/'work/mslibs'),str(G)]
from background import frozen, HIST
from forecast import histories,rates
import msprime,tskit
assert msprime.__version__=='1.3.4' and tskit.__version__=='0.6.4'
GEN=(40,60,80)
SPAN=[(int(r['chrom']),float(r['cm'])) for r in table('alignment',E) if r['chrom']!='4']
DETECTION=[(float(r['truth']),int(r['n8'])/int(r['trials'])) for r in table('recovery',E)
           if r['type']=='implant' and r['mask']=='modern']
PARAM=frozen()
EXTENDED='--extra' in sys.argv
FULL='--full' in sys.argv or EXTENDED
LEGACY='--legacy' in sys.argv
# Sample every third test background for the six histories.
PANEL=list(range(300,600,3))

def model(i,f,rng):
    p={k:v[i:i+1] for k,v in PARAM.items()}
    div,events=histories(rng,f,p)
    split=int(div[0])
    start=int(p['start'][0])
    end=int(p['end'][0])
    demo=msprime.Demography()
    names=['I','A']
    demo.add_population(name='old',initial_size=float(p['ancestral'][0]))
    for j,name in enumerate(names):
        now=float(p['modern'][0,j])
        base=float(p['base'][0,j])
        demo.add_population(name=name,initial_size=now,growth_rate=np.log(now/base)/start)
        if start<split:
            demo.add_population_parameters_change(time=start-.5,initial_size=float(p['bottle'][0,j]),
                                                   growth_rate=0,population=name)
        if end+1<split:
            demo.add_population_parameters_change(time=end+.5,initial_size=float(p['deep'][0,j]),
                                                   growth_rate=0,population=name)
    for pulse,frac,source in events:
        j=int(source[0])
        demo.add_mass_migration(time=float(pulse[0])-.5,source=names[j],dest=names[1-j],proportion=float(frac[0]))
    demo.add_population_split(time=split-.5,derived=names,ancestral='old')
    demo.sort_events()
    return demo

def active(rows):
    # Intersections with positive width, maximal under set inclusion.
    last=-1
    regions=0
    possible=set()
    for j,(l,r,*_) in enumerate(rows):
        regions+=int(l>=last)
        last=max(last,r)
        z=tuple(k for k in range(j+1) if rows[k][1]>l)
        if len(z)>1:
            possible.add(z)
    maximal=[a for a in possible if not any(set(a)<set(b) for b in possible)]
    return regions,sorted(maximal)

def trace(ts,rows,groups):
    counts=Counter()
    for group in groups:
        rows0=[rows[j] for j in group]
        left=max(s[0] for s in rows0)
        right=min(s[1] for s in rows0)
        if right-left<2:
            continue
        counts['overlaps']+=1
        samples=sorted({u for r in rows0 for u in r[2:4]})
        tree=ts.at((left+right)/2)
        # A participant using two different homologues cannot be assigned a
        # single transmitted copy even when the homologues coalesce deeper.
        counts['split_person']+=len({u//2 for u in samples})<len(samples)
        for gen in GEN:
            nodes=set()
            for u in samples:
                while tree.parent(u)!=-1 and tree.time(tree.parent(u))<=gen:
                    u=tree.parent(u)
                nodes.add(u)
            counts[f'common{gen}']+=len(nodes)==1
            if EXTENDED and len({u//2 for u in samples})==len(samples):
                counts[f'one_{gen}']+=len(nodes)==1
    return counts

def response():
    # Integral by differences of expected tail counts at 0.125 cM spacing.
    lengths=np.arange(8,40.01,.125)
    width=np.maximum(0,np.array([s for _,s in SPAN])[:,None]/100-lengths[None,:]/100)
    path=np.arange(601)[:,None]
    tail=np.exp(-path*lengths/100)*((width>0).sum(0)+path*width.sum(0))
    masses=-np.diff(tail,axis=1,append=0)
    detect=np.interp(lengths+.0625,*zip(*DETECTION))
    val=4*180*np.stack((masses.sum(1),masses@detect),axis=1)
    val[241:]=0
    return np.stack([val]*3)

WEIGHTS=response()

def simulate(job):
    i,f,pilot=job[:3]
    repeat=job[3] if EXTENDED and len(job)>3 else 0
    seed=117550+i*19+f+200000*repeat
    rng=np.random.default_rng(seed)
    demo=model(i,f,rng)
    out=Counter()
    if FULL:
        par={k:v[i:i+1] for k,v in PARAM.items()}
        hist=histories(np.random.default_rng(seed),f,par)
        truth,detected=rates(par,*hist,WEIGHTS)[0,0]
        out.update(expected_true=truth,expected_detected=detected)
    for c,size in (SPAN[:2] if pilot else SPAN):
        ts=msprime.sim_ancestry(samples={'I':10,'A':18},demography=demo,sequence_length=size,
              recombination_rate=.01,discrete_genome=False,end_time=120,coalescing_segments_only=not FULL,
              random_seed=int(rng.integers(1,2**31)))
        a,b=[ts.samples(population=demo[k].id) for k in ('I','A')]
        assert len(a)==20 and len(b)==36 and set(a)==set(range(20))
        seg=ts.ibd_segments(between=[a,b],min_span=6,store_segments=True)
        seq=rng
        if FULL:
            simple=ts.simplify()
            for x in (.25,.5,.75):
                u,v=ts.at(x*size),simple.at(x*size)
                for j in range(4):
                    j0,j1=int(a[j]),int(b[j])
                    def age(t):
                        node=t.mrca(j0,j1)
                        return -1 if node<0 else t.time(node)
                    assert age(u)==age(v)
                    out['checks']+=1
            reduced=simple.ibd_segments(between=[a,b],min_span=6,store_segments=True)
            out['simplified']+=sum(z.right-z.left>=8 for ss in reduced.values() for z in ss)
            # Keep chromosome seeds fixed across the two detection rules.
            # The legacy stream can reuse a draw on the next chromosome.
            seq=copy.deepcopy(rng) if LEGACY else np.random.default_rng([seed,17873,c])
            rng.random(reduced.num_segments)
        keep=[]
        small=[]
        for (u,v),group in seg.items():
            for z in group:
                length=z.right-z.left
                if length>=8:
                    out['truth']+=1
                if seq.random()<np.interp(length,*zip(*DETECTION)):
                    if length>=8:
                        keep.append((z.left,z.right,int(u),int(v)))
                    else:
                        out['subthreshold']+=1
        keep.sort()
        nr,g=active(keep)
        out.update(trace(ts,keep,g))
        out.update(segments=len(keep),regions=nr,extra=len(keep)-nr,chromosomes=int(bool(keep)))
    keys=('truth','segments','subthreshold','regions','extra','chromosomes','overlaps','split_person','common40','common60','common80')
    if FULL:
        keys+=('simplified','checks','expected_true','expected_detected')
    if EXTENDED:
        out['repeat']=repeat
        keys+=('repeat','one_40','one_60','one_80')
    return dict(history=HIST[f],index=i,**{k:out[k] for k in keys})

def run():
    pilot='--pilot' in sys.argv
    t=time.monotonic()
    if pilot:
        for f in (0,2,5):
            print(simulate((PANEL[0],f,True)),time.monotonic()-t,flush=True)
        return
    rows=[]
    workers=int(sys.argv[sys.argv.index('--workers')+1]) if '--workers' in sys.argv else 3
    jobs=([(b,2,False,j) for j in [1,2] for b in range(300,600)] if EXTENDED else
          [(b,f,False) for b in PANEL for f in range(6)])
    with ProcessPoolExecutor(workers) as pool:
        for i,r in enumerate(pool.map(simulate,jobs)):
            rows.append(r)
            if (i+1)%60==0:
                print(i+1,round(time.monotonic()-t,2),flush=True)
    name='comparable' if EXTENDED else 'retained' if FULL else 'simulations'
    if FULL and not LEGACY:
        name='independent_extra' if EXTENDED else 'independent'
    save(name,rows)

if __name__=='__main__':
    run()
