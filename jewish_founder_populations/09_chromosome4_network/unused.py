"""Compatibility among Bray participants at GRCh37 sites absent from the selection grid."""
import itertools
import numpy as np
import pysam
from locus import (HERE,WORK,OUT,ROOT,SHARED,TS,REF,LO,HI,read,resume,digest,freq,BRAY)
from prepare import orient

def extract(e,d):
    base=TS/'work/gse23636'
    def checked(p):
        record=e.manifest[str(p.relative_to(ROOT))]
        assert digest(p)==record['sha256']
        return p
    fam=[l.split()[1] for l in checked(base/'gse23636.fam').open()]
    rows=np.array([fam.index(r['ind_id']) for r in read(checked(TS/'outputs/ashkenazi_cline_per_individual.tsv'))
                   if r['cohort']=='GSE23636_unrel' and r['is_ancestry_outlier']=='False'])
    assert len(np.unique(rows))==467
    panel={}
    for i,line in enumerate(checked(base/'gse23636.bim').open()):
        c,rs,_,p,a,b=line.split()
        if c=='4':
            panel[rs]=None if rs in panel else (i,a+b)
    matches={}
    with pysam.VariantFile(checked(REF/'ALL.chr4.biallelic_snps.bcf')) as f:
        for r in f.fetch('4',LO-1,HI):
            if r.id in panel and panel[r.id] and len(r.alleles)==2:
                matches[r.id]=None if r.id in matches else (r.pos,r.alts[0]+r.ref)
    keys={int(t[3]):t[1] for t in (l.split() for l in checked(next(SHARED.glob('khazar3*.bim'))).open())
          if t[0]=='4' and LO<=int(t[3])<=HI}
    aadr={t[0]:int(t[3]) for t in (l.split() for l in checked(next(SHARED.glob('*2M*PUB.snp'))).open())
          if t[1]=='4' and t[0] in panel}
    common=[]
    for j in np.flatnonzero(d['valid']&(d['bg']<3).any(0)):
        bp=d['bp'][j]
        rs=keys[bp]
        kg=matches.get(rs)
        common.append(dict(bp=bp,marker=rs,kg=bool(kg and kg==(bp,d['ab'][j])),aadr=aadr.get(rs)==bp))
    e.save('locations',common)
    print('locations',len(common),sum(r['kg'] for r in common),sum(r['aadr'] for r in common),
          sum(r['kg'] or r['aadr'] for r in common),flush=True)
    seen=set(d['bp'])
    extra={}
    for rs,v in matches.items():
        if v is None:
            continue
        p,ab=v
        if p in seen:
            continue
        i,pair=panel[rs]
        if orient(pair,ab) is not None:
            extra[p]=None if p in extra else (i,ab)
    bp=np.array(sorted(p for p,v in extra.items() if v))
    raw=np.memmap(checked(base/'gse23636.bed'),dtype='u1',mode='r')[3:].reshape(-1,(len(fam)+3)//4)
    cells=raw[[extra[p][0] for p in bp]][:,rows//4]
    g=np.array([2,3,1,0],'i1')[((cells>>((rows%4)*2).astype('u1'))&3).T]
    af=freq(g)
    keep=((g<3).mean(0)>=.98)&(af>=.05)&(af<=.95)
    bp=bp[keep]
    tv=np.isin([extra[p][1] for p in bp],['AC','CA','TG','GT'])
    a,_,b=np.loadtxt(checked(REF/'gmaps/chr4.b37.gmap.gz'),skiprows=1,unpack=True)
    cm=np.interp(bp,a,b)
    assert not np.intersect1d(bp,d['bp']).size
    return bp,cm,tv,g[:,keep]

def run():
    e=resume()
    d=dict(np.load(WORK/'data.npz'))
    bp,cm,tv,g=extract(e,d)
    candidates={int(r['index']):r for r in read(OUT/'third.tsv') if r['array']=='Bray' and r['kind']=='observed'}
    six=[i for i,r in candidates.items() if r['passes']=='True']
    assert len(candidates)==11 and len(six)==6
    def limits(indices):
        return max(float(candidates[i]['start_cm']) for i in indices),min(float(candidates[i]['end_cm']) for i in indices)
    def group(indices,region,kind):
        a,b=region
        x=g[indices]
        valid=(cm>=a)&(cm<=b)&(x<3).all(0)
        op=valid&(x==0).any(0)&(x==2).any(0)
        n=valid.sum()
        t=(tv&valid).sum()
        return dict(group=kind,indices=','.join(map(str,indices)),start_cm=a,end_cm=b,
                    n=n,bad=op.sum(),tv=t,tv_bad=(tv&op).sum(),
                    passes=n>=50 and t>=10 and op.sum()*100<=n and (tv&op).sum()<=1)
    region=limits(six)
    result=[group(six,region,'six')]
    for i in six:
        result.append(group([j for j in six if i!=j],region,'leave_one'))
    for i,j in itertools.combinations(candidates,2):
        a,b=limits([i,j])
        if b-a>=4-1e-9:
            result.append(group([i,j],(a,b),'pair'))
    rng=np.random.default_rng(912221)
    trials=[group(rng.choice(467,6,replace=False),region,'random') for _ in range(5000)]
    vals=[r['bad']/max(1,r['n']) for r in trials]
    e.save('unused',result)
    e.save('random_groups',[dict(markers=len(cm),n=len(vals),passed=sum(r['passes'] for r in trials),
                                 low=np.quantile(vals,.025),median=np.median(vals),high=np.quantile(vals,.975),
                                 at_most=sum(v<=result[0]['bad']/max(1,result[0]['n']) for v in vals))])
    print(result[0],len(result)-7,sum(r['passes'] for r in result[7:]))
    e.close()

if __name__=='__main__':
    run()
