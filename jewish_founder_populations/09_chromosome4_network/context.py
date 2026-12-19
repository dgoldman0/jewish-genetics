"""Measure joint compatibility locally and genotype similarity elsewhere."""
import itertools
import sys
import numpy as np
from locus import (HERE,WORK,OUT,TRACK,TS,SHARED,REF,PAIR,read,resume,freq)
from markers import forced
sys.path.insert(0,str(TRACK/'01_founder_ancestry'))
from scan import grids,bed

def run():
    e=resume()
    d=dict(np.load(WORK/'data.npz'))
    row=read(OUT/'unused.tsv')[0]
    six=list(map(int,row['indices'].split(',')))
    a,b=map(float,(row['start_cm'],row['end_cm']))
    p,_,m=np.loadtxt(REF/'gmaps/chr4.b37.gmap.gz',skiprows=1,unpack=True)
    lo,hi=np.rint(np.interp([a,b],m,p)).astype(int)
    region=(d['cm']>=a)&(d['cm']<=b)&(d['bg']<3).any(0)
    orig=d['gt'][d['ids']]
    selected=forced(*orig)[0]>=0
    z=np.vstack([orig,d['bg'][six]])
    called=(z<3).all(0)
    op=(z==0).any(0)&(z==2).any(0)
    resolved=((z==0)|(z==2)).any(0)&~op
    rows=[]
    for key,q in [('all',region),('transversions',region&d['tv'])]:
        valid=q&called
        rows.append(dict(grid=key,start_bp=lo,end_bp=hi,sites=q.sum(),called=valid.sum(),
                         constrained=(selected&valid).sum(),resolved=(resolved&valid).sum(),bad=(valid&op).sum()))
    e.save('joint',rows)
    # Regenerate the original grid in this study's own untracked directory.
    e.bind(TRACK/'01_founder_ancestry/scan.py','Bray grid construction and PLINK pruning')
    e.out=WORK
    ch,bp,cm,x,t,q,hcm,h,tv,diffs=grids(e)
    e.out=OUT
    assert len(ch)==55613 and len(t)==71223
    af=freq(x)
    keep=(ch!=4)&(af>=.05)&(af<=.95)&((x<3).mean(0)>=.98)
    xx=x[:,keep]
    ff=af[keep]
    normal=np.where(xx<3,xx-2*ff,0)/np.sqrt(2*ff*(1-ff))
    metric=normal@normal.T/len(ff)
    def scores(indices):
        return [metric[i,j] for i,j in itertools.combinations(indices,2)]
    e.save('similarity',[dict(i=i,j=j,score=metric[i,j]) for i,j in itertools.combinations(six,2)])
    rng=np.random.default_rng(194529)
    trials=np.array([scores(rng.choice(467,6,replace=False)) for _ in range(5000)])
    result=[]
    for kind,fun in [('mean',np.mean),('maximum',np.max)]:
        v=fun(scores(six))
        random=fun(trials,axis=1)
        result.append(dict(measure=kind,markers=len(ff),value=v,n=len(random),at_least=(random>=v).sum(),
                           low=np.quantile(random,.025),median=np.median(random),high=np.quantile(random,.975)))
    e.save('relatedness',result)
    # Rebuild the same ordered Behar overlap, preserving the orientation of h.
    loc={(int(c),int(pos)):i for i,l in enumerate(next(SHARED.glob('khazar3*.bim')).open())
         for c,rs,_,pos,u,v in [l.split()] if c.isdigit()}
    cols=[loc[key] for key in zip(t,q)]
    focal=bed(next(SHARED.glob('khazar3*.bed')),cols,list(d['ids']),1774)
    pairs=[]
    for j,i in enumerate(PAIR):
        for k in six:
            sel=(t!=4)&(focal[j]<3)&(h[k]<3)
            different=sel&(focal[j]!=h[k])
            pairs.append(dict(index=i,bray=k,n=sel.sum(),discordant=different.sum(),rate=different.sum()/sel.sum()))
    e.save('discordance',pairs)
    e.close()
    print(rows,result,min(r['rate'] for r in pairs),max(r['rate'] for r in pairs))

if __name__=='__main__':
    run()
