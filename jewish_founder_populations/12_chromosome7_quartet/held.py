"""Test fixed Bray candidates on positions absent from both earlier grids."""
from collections import Counter
import pysam
from quartet import *
from prepare import orient

THREE=(304,356,384)
FIVE=(36,304,356,384,442)
def extract(e):
    folder=TS/'work/gse23636'
    fam=[l.split()[1] for l in bind(e,folder/'gse23636.fam').open()]
    idx=np.array([fam.index(r['ind_id']) for r in read(bind(e,TS/'outputs/ashkenazi_cline_per_individual.tsv'))
                  if r['cohort']=='GSE23636_unrel' and r['is_ancestry_outlier']=='False'])
    assert len(set(idx))==467
    variants={}
    for j,line in enumerate(bind(e,folder/'gse23636.bim').open()):
        c,rs,_,_,u,v=line.split()
        if c=='7':
            variants[rs]=None if rs in variants else (j,u+v)
    original={int(s[3]) for s in (l.split() for l in bind(e,next(SHARED.glob('khazar3*.bim'))).open())
              if s[0]=='7' and LO<=int(s[3])<=HI}
    with np.load(PREV/'work/r16.npz') as d:
        earlier=set(d['extra_pos'][core(d['extra_pos'])])
    assert not original&earlier and len(original)==429
    previous={}
    for line in bind(e,next(SHARED.glob('*2M*PUB.snp'))).open():
        rs,c,_,p,*_=line.split()
        if c=='7' and int(p) in earlier and variants.get(rs):
            previous[rs]=int(p)
    records={}
    with pysam.VariantFile(bind(e,REF/'ALL.chr7.biallelic_snps.bcf')) as f:
        for v in f.fetch('7',LO-1,HI):
            if variants.get(v.id) and len(v.alleles)==2:
                records[v.id]=None if v.id in records else (v.pos,v.alts[0]+v.ref)
    mapped={k:v for k,v in records.items() if v is not None}
    old={k:mapped[k][0] for k in previous if k in mapped}
    assert old and all(previous[k]==v for k,v in old.items())
    counts=Counter(v[0] for v in mapped.values())
    usable=sorted((p,variants[rs][0],ab) for rs,(p,ab) in mapped.items() if counts[p]==1
            and rs not in previous and p not in original|earlier and orient(variants[rs][1],ab) is not None)
    bp,cols,ab=map(np.array,zip(*usable))
    assert not set(bp)&(original|earlier)
    raw=np.memmap(bind(e,folder/'gse23636.bed'),dtype='u1',mode='r')
    assert list(raw[:3])==[108,27,1]
    packed=raw[3:].reshape(-1,(len(fam)+3)//4)
    g=np.array([2,3,1,0],'i1')[((packed[cols][:,idx//4]>>((idx%4)*2).astype('u1'))&3).T]
    af=freq(g)
    ok=((g<3).mean(0)>=.98)&(af>=.05)&(af<=.95)
    a,_,b=np.loadtxt(bind(e,REF/'gmaps/chr7.b37.gmap.gz'),skiprows=1,unpack=True)
    cm=np.interp(bp[ok],a,b)
    tv=np.isin(ab[ok],['AC','CA','GT','TG'])
    meta=dict(array=len(original),earlier=len(earlier),earlier_mapped=len(old),new=len(bp),retained=ok.sum(),tv=tv.sum())
    return bp[ok],cm,g[:,ok],tv,meta

def run():
    e=resume()
    bp,cm,g,tv,meta=extract(e)
    mid=(7.717261+16.618106)/2
    def group(indices,side='all'):
        x=g[list(indices)]
        valid=(x<3).all(0)
        if side!='all':
            valid&=(cm<mid if side=='left' else cm>=mid)
        bad=valid&(x==2).any(0)&(x==0).any(0)
        n,b,t,u=valid.sum(),bad.sum(),(valid&tv).sum(),(bad&tv).sum()
        return dict(indices=textids(indices),size=len(indices),side=side,typed=n,bad=b,tv=t,tv_bad=u,
                    passes=n>=50 and t>=10 and b*100<=n and u<=1)
    rows=[group(q,side) for q in [THREE,FIVE] for side in ('all','left','right')]
    rows.extend(group(q) for q in itertools.combinations(FIVE,2))
    rng=np.random.default_rng(712736)
    draws=[group(rng.choice(len(g),3,replace=False)) for _ in range(5000)]
    rates=[r['bad']/r['typed'] for r in draws]
    x=rows[0]
    meta.update(draws=len(rates),passed=sum(r['passes'] for r in draws),median=np.median(rates),
                 at_most=sum(v<=x['bad']/x['typed'] for v in rates))
    save('withheld',rows)
    save('mapping',[meta])
    e.close()
    print(meta,rows[0])
if __name__=='__main__':
    run()
