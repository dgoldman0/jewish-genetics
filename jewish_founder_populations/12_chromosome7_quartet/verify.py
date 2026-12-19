"""Replay network, phasing, genotype, secondary array and decision checks."""
from collections import Counter
from math import comb
from quartet import *
from public import audit,replay
from compare import calculate
from score import calibration,scores,pilot_stats
from signals import signal
from analyze import decisions

def network():
    z=roster()
    assert Counter(z.values())=={'F':6,'W':9,'E':9,'I':10}
    assert [z[i] for i in FOCUS]==list('WWIF')
    assert all(r['source']=='Ashkenazi_French_Jewish' for r in table('participants') if r['group']=='F')
    old=sorted([(*sorted((int(r['i']),int(r['j']))),int(r['chrom']),int(r['start_bp']),int(r['end_bp']),
                 float(r['cm']),int(r['unused']),int(r['opposite'])) for r in table('edges',NINE)
                 if int(r['i']) in z and int(r['j']) in z])
    current=[]
    for r in table('segments'):
        i,j=int(r['i']),int(r['j'])
        assert i<j and int(r['typed'])>=75 and int(r['bad'])*100<=int(r['typed'])
        assert round(float(r['end_cm'])-float(r['start_cm']),3)==float(r['cm'])>=8
        if r['method']=='pool' and not z[i]==z[j]=='F':
            current.append((i,j,int(r['chrom']),int(r['start']),int(r['end']),float(r['cm']),
                            int(r['typed']),int(r['bad'])))
    assert sorted(current)==old and len(old)==323
    pts=table('endpoints')
    assert len(pts)==24
    for r in pts:
        assert (r['passes']=='True')==(float(r['cm'])>=8 and int(r['typed'])>=75 and
                                      100*int(r['bad'])<=int(r['typed']))
        matches=[a for a in table('segments') if a['chrom']=='7' and
                 all(a[k]==r[k] for k in ('method','i','j','start','end','typed','bad','cm'))]
        assert len(matches)==int(r['passes']=='True')
    for k,v in calculate().items():
        replay(HERE,k,v)
    assert len(table('quartets'))==1 and table('quartets')[0]['indices']==textids(FOCUS)
    for r in table('opportunities'):
        if r['partners']=='all':
            assert int(r['opportunities'])==10*comb(24,3)
    # Integer contrasts computed directly from the observed French totals.
    people=[r for r in table('by_person') if r['method']=='pool' and r['group'] in 'FW']
    counts=[int(r['matches']) for r in people]
    f=sum(int(r['matches']) for r in people if r['group']=='F')
    assert (f,sum(counts))==(30,61)
    tail=sum(abs(15*sum(u)-6*sum(counts))>=abs(15*f-6*sum(counts)) for u in itertools.combinations(counts,6))
    assert tail==1507 and np.isclose(float(table('population_decision')[0]['tail']),tail/comb(15,6))

def copies():
    original=table('original')
    assert len(original)==len({r['bp'] for r in original})==429
    assert sum(r['forced']=='True' for r in original)==397
    assert all(LO<=int(r['bp'])<=HI and r['complete']=='True' and r['conflict']=='False' for r in original)
    grid=table('grid')[0]
    assert sum(int(grid[k]) for k in ['search','check','new'])==int(grid['aligned_inside'])==428
    assert sum(t['aligned']=='True' for t in original)==428
    assert np.isclose(float(grid['last'])-float(grid['first']),8.900845)
    jobs=table('phasing')
    assert len(jobs)==len({(r['role'],r['seed']) for r in jobs})==12
    manifest={r['source']:r['sha256'] for r in table('inputs')}
    for r in jobs:
        assert (int(r['samples']),int(r['markers']))==(2175,2837)
        for k,path in [('genotype','window{role}.vcf'),('map','map'),('phased','first{role}_{replicate}.npy')]:
            assert manifest[str((WORK/path.format(**r)).relative_to(ROOT))]==r[k]
    assert table('pilot')[0]['identical']=='405'
    recs=table('scores')
    assert len(recs)==len({(r['index'],r['kind'],r['trial']) for r in recs})==4*(1+5*404)
    for r in recs:
        disc,n,a,b=[int(r[k]) for k in ('discovery','held','left','right')]
        assert n==a+b
        good=disc>=10 and n>=20 and min(a,b)>=5
        ok=int(r['bad'])*100<=int(r['typed']) and int(r['tv_bad'])<=1
        assert (r['adequate']=='True')==good and (r['compatible']=='True')==ok
        for k in range(3):
            h,x,y=[int(r[q+str(k)]) for q in ('hit','left','right')]
            assert h==x+y and x<=a and y<=b
            ok=ok and 100*h>=95*n and 10*x>=9*a and 10*y>=9*b
        assert (r['passes']=='True')==(good and ok)
    replay(HERE,'recovery',calibration(recs))
    if (WORK/'panel.npz').exists():
        d=load()
        replay(HERE,'scores',scores(d))
        replay(HERE,'pilot',pilot_stats(np.load(WORK/'pilot.npy'),np.load(WORK/'first0_0.npy')))
        for name,v in signal(d).items():
            replay(HERE,name,v)
        print('Replayed the pilot, all 12 phased panels, allele predictions and candidate subsets.')

def checks():
    for name in ['withheld','subsets','halves']:
        for r in table(name):
            n,b,t,v=[int(r[k]) for k in ('typed','bad','tv','tv_bad')]
            assert (r['passes']=='True')==(n>=50 and t>=10 and b*100<=n and v<=1)
    q=[r for r in table('subsets') if int(r['size'])>=3 and r['passes']=='True']
    assert len(q)==1 and q[0]['indices']=='304,356,384'
    assert len(table('subsets'))==26
    assert sum(r['passes']=='True' for r in table('withheld')[:1])==0
    assert all(int(table('mapping')[0][k])==117 for k in ('earlier','earlier_mapped'))
    rows={(r['grid'],r['side']):r for r in table('halves')}
    for key in ('typed','bad','tv','tv_bad'):
        for side in ('left','right','all'):
            assert int(rows['combined',side][key])==sum(int(rows[g,side][key]) for g in ('earlier','withheld'))
            a,=[r for r in table('withheld') if r['size']=='5' and r['side']==side]
            assert a[key]==rows['withheld',side][key]
        for name in ('earlier','withheld','combined','all_nine'):
            assert int(rows[name,'all'][key])==sum(int(rows[name,side][key]) for side in ('left','right'))
    assert (rows['combined','right']['typed'],rows['combined','right']['bad'])==('325','0')
    assert (rows['all_nine','right']['typed'],rows['all_nine','right']['selection'])==('65','62')
    assert all(int(r['n'])==5000 for r in table('random_halves'))
    assert len(table('discordance'))==20 and len(table('duplicates'))==404
    for r in table('discordance'):
        assert np.isclose(int(r['bad'])/int(r['typed']),float(r['rate']))
        assert int(r['typed'])>=10000 and float(r['rate'])>.02 and r['flag']=='False'
    assert all(float(r['minimum'])>=.05 and r['duplicate']=='False' for r in table('duplicates'))
    for r in table('relatedness'):
        fn=np.mean if r['statistic']=='mean' else np.max
        assert np.isclose(fn([float(s['score']) for s in table('similarity')]),float(r['score']))
    replay(HERE,'decisions',decisions())

if __name__=='__main__':
    audit(HERE)
    network()
    copies()
    checks()
    print('Chromosome 7 calls, label allocations, reference controls, second array and decisions verified.')
