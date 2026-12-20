"""Check the nominated interval on the published map and between its markers."""
import argparse
from pathlib import Path

import numpy as np

from prepare import IDS, WORK, OUT, C, LO, HI, check, rows, save, setup, sha

setup()
import counts
from epi_reads import contrast

MID = (LO+HI)/2
CUTS = [2*LO-HI, LO, MID, HI, 2*HI-LO]
REGIONS = ("exterior","left","first","second","right")


def load(person, chrom=False):
    suffix, field = ("_chr19","chr19_sha256") if chrom else ("","counts_sha256")
    path = WORK/(person+suffix+".npy")
    check(sha(path)==rows(OUT/(person+"_qc.tsv"))[0][field],person)
    return np.load(path,mmap_mode="r")


def region(cm):
    return np.searchsorted(CUTS,cm,side="right") % 5


def markers(p):
    idx = np.flatnonzero(p.chrom==C)
    grid = np.isin(idx,p.take)
    tv = p.tv[idx]
    x,y = [counts.stats.profile(load(k)[idx],np.zeros(len(idx),bool)) for k in IDS]
    mismatch = (x.a*y.b+x.b*y.a)/np.maximum(1,x.depth*y.depth)
    opposite = abs(x.g-y.g)==2
    covered = (x.depth>0)&(y.depth>0)
    confident = (x.g>=0)&(y.g>=0)
    high = x.high & y.high
    cells = grid.astype(int)*2+tv
    for s in (x,y):
        cells = cells*6+np.searchsorted([1,2,5,9,14],s.depth)
    loc = region(p.cm[idx])
    for name,area in (("core",(loc==2)|(loc==3)),("first",loc==2),("second",loc==3)):
        for arm,keep,value in (("difference",covered,mismatch),("opposite",confident,opposite),
                               ("depth10",high,opposite)):
            for label,subset in (("grid",grid),("grid_tv",grid&tv),("extra",~grid),("extra_tv",~grid&tv)):
                focal = np.flatnonzero(keep & subset & area)
                ctrl = np.flatnonzero(keep & subset & (loc==0))
                yield dict(region=name,arm=arm,markers=label,
                           both_homozygous=int(((x.g[focal]!=1)&(y.g[focal]!=1)&confident[focal]).sum()),
                           **contrast(focal,ctrl,cells,value))


def exterior(p,full):
    pin, = [r for r in rows(OUT/"inputs.tsv") if r["file"]==full.name]
    counts.verify(full,pin)
    x,y = [load(k,True) for k in IDS]
    removed = np.zeros(len(x),bool)
    with full.open() as f:
        for line in f:
            _,c,_,bp,_,_ = line.split()
            if c==str(C):
                removed[int(bp)-1]=True
    fixed = p.take[p.chrom[p.take]==C]
    check(removed[p.bp[p.chrom==C]-1].all(),"Incomplete exclusion")
    totals = np.zeros((3,5,5))
    for start in range(0,len(x),500000):
        a,b = x[start:start+500000],y[start:start+500000]
        keep = np.flatnonzero(a.any(axis=1)&b.any(axis=1)&~removed[start:start+len(a)])
        if not len(keep):
            continue
        cm = np.interp(start+keep+1,p.bp[fixed],p.cm[fixed])
        loc = region(cm)
        a,b = a[keep].astype(float),b[keep].astype(float)
        u,v = a.sum(1),b.sum(1)
        r,s = a[:,0]+a[:,2],b[:,0]+b[:,2]
        diff = 1-(a*b).sum(1)/(u*v)
        tv = (r*(v-s)+s*(u-r))/(u*v)
        for j,(data,d,purine) in enumerate(((a,u,r),(b,v,s)),1):
            ok = d>=2
            denom = np.maximum(1,d*(d-1))
            within = 1-(data*(data-1)).sum(1)/denom
            within_tv = 2*purine*(d-purine)/denom
            for k,arr in enumerate((np.ones_like(u),diff,tv,within,within_tv)):
                totals[j,:,k] += np.bincount(loc[ok],weights=arr[ok],minlength=5)
                if j==1 and k<3:
                    totals[0,:,k] += np.bincount(loc,weights=arr,minlength=5)
    for group,values in zip(("both","I13870_depth2","I14820_depth2"),totals,strict=True):
        for name,v in [*zip(REGIONS,values),("core",values[2]+values[3])]:
            entry = dict(group=group,region=name,excluded=int(removed.sum()),sites=int(v[0]))
            for k,key in enumerate(("between","between_tv","within","within_tv"),1):
                measured = k<=2 or group!="both"
                entry[key] = round(v[k],9) if measured else "NA"
                entry[key+"_per_million"] = round(1e6*v[k]/v[0],2) if measured and v[0] else "NA"
            yield entry


if __name__=="__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("full_snp",type=Path)
    ap.add_argument("--out",type=Path,default=OUT)
    args = ap.parse_args()
    p = counts.mapping()
    save(args.out/"markers.tsv",markers(p))
    save(args.out/"off_panel.tsv",exterior(p,args.full_snp))
