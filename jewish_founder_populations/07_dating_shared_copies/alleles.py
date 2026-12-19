"""Run GEVA on sequence variants. The three putative carriers never enter this panel."""
import sys
import subprocess
import numpy as np
import pysam
from study import ROOT,WORK,PRE,KG,REF,CASES,MU,read,resume,load,fixed,digest
from build_geva import BASE,ARCHIVE,HASH

sys.path.insert(0,str(WORK/'mslibs'))
import msprime

GEVA=BASE/'geva_v1beta'
SOFTWARE='pkalbers/geva edeafb75c1aeccba784a4ba678607fa2ab62a5da'
PROBS=[BASE/f'hmm/hmm_{k}_probs.txt' for k in ('initial','emission')]
PATH=WORK/'geva_runs'
N=120

def panel(e):
    e.bind(ARCHIVE,SOFTWARE,HASH)
    for p in [GEVA,BASE/'src/util/Random.h']:
        e.bind(p,SOFTWARE+', shared C++17 random seed')
    for p in PROBS:
        e.bind(p,SOFTWARE)
    panel=e.bind(PRE/'work/integrated_call_samples_v3.20130502.ALL.panel',KG,
                 'b4023dc6ee2d62ee89c8d4d347db4d348e65518d66d346574cdae7a4bbd76858')
    book=read(panel)
    ids=[r['sample'] for k in ('TSI','CEU','GBR','IBS') for r in sorted(
        (item for item in book if item['pop']==k),key=lambda r:r['sample'])[:30]]
    assert len(set(ids))==N
    return ids

def header(f,c):
    print('##fileformat=VCFv4.2',f'##contig=<ID={c}>',
          '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',sep='\n',file=f)
    print('#CHROM','POS','ID','REF','ALT','QUAL','FILTER','INFO','FORMAT',
          *[f'p{j}' for j in range(N)],sep='\t',file=f)

def simulate():
    assert msprime.__version__=='1.3.4'
    a=msprime.sim_ancestry(N,sequence_length=4_000_000,population_size=10_000,
                          recombination_rate=1e-8,random_seed=98403)
    ts=msprime.sim_mutations(a,rate=MU,model='binary',random_seed=9017)
    hits=[]
    gt=np.array(['0|0','0|1','1|0','1|1'])
    with (PATH/'control.vcf').open('w') as f:
        header(f,1)
        n=0
        for v in ts.variants():
            if len(v.site.mutations)!=1 or v.site.position<1:
                continue
            p=int(v.site.position)
            g=v.genotypes
            ac=int(g.sum())
            if not 0<ac<2*N:
                continue
            n+=1
            print(1,p,'s'+str(p),'A','G','.','PASS','.','GT',*gt[g[::2]*2+g[1::2]],sep='\t',file=f)
            if 4<=ac<2*N*.1:
                hits.append((abs(p-2_000_000),p,ac,v.site.mutations[0].time))
    _,p,ac,t=min(hits)
    return dict(dataset='control',variant='s'+str(p),bp=p,ancestral='A',derived='G',
                copies=ac,chromosomes=2*N,eligible=len(hits),sites=n,known_gen=t)

def modern(e,c,ids):
    prior={r['source']:r['sha256'] for r in read(PRE/'outputs/inputs.tsv')}
    def check(p):
        return e.bind(p,KG,prior[str(p.relative_to(ROOT))])
    d=load(c)
    shared=fixed(d)
    aa={(int(r['bp']),r['alt']+r['ref']):r for r in read(WORK/f'chr{c}.aa.tsv')}
    possible={}
    for j in np.flatnonzero((shared==1)&(d['gp']>=.9)):
        r=aa.get((d['bp'][j],d['ab'][j]))
        if r and r['aa']==r['ref']:
            possible[int(d['bp'][j])]=r
    src=check(REF/f'ALL.chr{c}.biallelic_snps.bcf')
    check(src.with_suffix('.bcf.csi'))
    mapfile=check(REF/f'gmaps/chr{c}.b37.gmap.gz')
    bp,cm=np.loadtxt(mapfile,skiprows=1,usecols=[0,2],unpack=True)
    lo,hi=CASES[c][3]-1_000_000,CASES[c][4]+1_000_000
    sl=slice(np.searchsorted(bp,lo)-1,np.searchsorted(bp,hi)+2)
    bp,cm=bp[sl],cm[sl]
    rates=1e6*np.diff(cm)/np.diff(bp)
    np.savetxt(PATH/f'chr{c}.map',np.column_stack([np.full(len(bp),c),bp,np.r_[rates,rates[-1]],cm]),
               fmt=['chr%i','%i','%.9f','%.9f'],header='Chromosome Position(bp) Rate(cM/Mb) Map(cM)',comments='')
    hits=[]
    n=0
    with pysam.VariantFile(src) as data,(PATH/f'chr{c}.vcf').open('w') as f:
        data.subset_samples(ids)
        assert set(data.header.samples)==set(ids)
        header(f,c)
        last=0
        for var in data.fetch(str(c),lo-1,hi):
            if var.pos<=last:
                continue
            row=str(var).rstrip().split('\t')
            assert row[8]=='GT' and len(row)==N+9
            calls='\t'.join(row[9:])
            assert calls.count('|')==N and '.' not in calls
            ac=calls.count('1')
            if ac==0 or ac==2*N:
                continue
            n+=1
            last=var.pos
            print(*row[:7],'.','GT',calls,sep='\t',file=f)
            if last in possible and 4<=ac<2*N*.1:
                a=possible[last]
                assert var.ref==a['ref'] and var.alts[0]==a['alt']
                hits.append((ac,last))
    print(c,len(possible),len(hits),n,flush=True)
    if not hits:
        return dict(dataset=f'chr{c}',variant='none',bp=0,ancestral='.',derived='.',copies=0,
                    chromosomes=2*N,eligible=0,sites=n,known_gen='unknown')
    ac,p=min(hits)
    r=possible[p]
    return dict(dataset=f'chr{c}',variant=r['id'],bp=p,ancestral=r['ref'],derived=r['alt'],
                copies=ac,chromosomes=2*N,eligible=len(hits),sites=n,known_gen='unknown')

def date(row):
    name=row['dataset']
    if not row['eligible']:
        return
    args=['--rec','1e-8'] if name=='control' else ['--map',name+'.map']
    with (PATH/(name+'.logfile')).open('w') as f:
        for cmd in ([GEVA,'--vcf',name+'.vcf',*args,'-o',name],
                    [GEVA,'-i',name+'.bin','-o',name+'_age','--position',str(row['bp']),
                     '--Ne','10000','--mut',str(MU),'--hmm',*PROBS,'--seed','1907','-t','0',
                     '--maxConcordant','10000','--maxDiscordant','10000']):
            subprocess.run(cmd,cwd=PATH,stdout=f,stderr=f,check=True,timeout=110)
        rerun=cmd.copy()
        rerun[rerun.index('-o')+1]=name+'_repeat'
        subprocess.run(rerun,cwd=PATH,stdout=f,stderr=f,check=True,timeout=110)
    for suffix in ('.err','_age.err','_repeat.err'):
        assert not (PATH/(name+suffix)).read_text().strip()
    # Near::Near runs the queue on the calling thread and opens t extra workers.
    hashes=dict(dataset=name,seed=1907,threads=1,extra_workers=0)
    for suffix in ('sites','pairs'):
        h=digest(PATH/f'{name}_age.{suffix}.txt')
        assert h==digest(PATH/f'{name}_repeat.{suffix}.txt')
        hashes[suffix+'_sha256']=h
    markers=(PATH/(name+'.marker.txt')).read_text().splitlines()[1:]
    pos,cm=np.array([(q.split()[2],q.split()[-1]) for q in markers],float).T
    if name=='control':
        expected=pos*1e-6
    else:
        x,y=np.loadtxt(PATH/(name+'.map'),usecols=[1,3],skiprows=1,unpack=True)
        expected=np.interp(pos,x,y)
    assert len(pos)==row['sites'] and np.allclose(cm,expected,atol=.0001,rtol=0),np.max(abs(cm-expected))
    i=int(np.searchsorted(pos,row['bp']))
    assert pos[i]==row['bp'] and int(markers[i].split()[6])==row['copies']
    values=[]
    for line in (PATH/(name+'_age.sites.txt')).read_text().splitlines()[1:]:
        ix,clock,filtered,con,dis,mean,mode,median=line.split()
        assert int(ix)==i
        values.append(dict(dataset=name,marker=ix,cm=cm[i],clock=clock,filtered=filtered,
                           concordant=con,discordant=dis,mean_gen=mean,mode_gen=mode,median_gen=median))
    print(name,cm[i],values[-1],flush=True)
    return values,hashes

def run():
    PATH.mkdir(exist_ok=True)
    e=resume()
    ids=panel(e)
    rows=[simulate()]
    for c in CASES:
        rows.append(modern(e,c,ids))
    e.save('variants',rows)
    e.close()
    paired=[date(row) for row in rows if row['eligible']]
    e.save('ages',[item for values,_ in paired for item in values])
    e.save('replication',[h for _,h in paired])

if __name__=='__main__':
    run()
