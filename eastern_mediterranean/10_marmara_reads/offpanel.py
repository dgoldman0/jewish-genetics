"""Test the preselected intervals against other covered nonpanel bases on chromosome 18."""
import argparse
from collections import defaultdict
from pathlib import Path

import numpy as np

from differences import ARM, LEADS, SLICES, rates, totals, compare, controls
from extract import BASES, full_panel
from fetch import PEOPLE, OUT, SOURCE, WORK
from materials import REGIONS, check, inputs, rows, save, verify
from molecules import summarize
from decisions import outcomes
import moving

CONFLICT_COLS = ("arm","bp","cm","distance","woman","infant","depth_woman","depth_infant","tv")
BOUNDS = {**REGIONS,**SLICES}


def load(person):
    path = WORK/(person+"_18.npz")
    qc, = rows(OUT/(person+"_qc.tsv"))
    verify(path,qc)
    with np.load(path) as z:
        pos,bases = z["pos"]+1,z["bases"]
    check(np.all(np.diff(pos)>0) and bases.shape==(int(qc["covered"]),3,4) and
          list(bases.sum((0,2))) == [int(qc[k]) for k in ("primary","strict","separate")],person)
    return pos,bases


def joint(map_file,snp):
    pins = inputs()
    verify(map_file,pins["map.npz"])
    panel = full_panel(snp,pins)
    coords = np.flatnonzero(panel)+1
    with np.load(map_file) as m:
        grid = m["take"]
        ix = grid[m["chrom"][grid]==18]
        bp,cm = m["bp"][ix],m["cm"][ix]
    check(np.all(np.diff(bp)>0) and np.all(np.diff(cm)>=0) and panel[bp-1].all(),"Discovery map")
    px,a = load(PEOPLE[0])
    py,b = load(PEOPLE[1])
    common,i,j = np.intersect1d(px,py,assume_unique=True,return_indices=True)
    inside = (common>=bp[0])&(common<=bp[-1])
    keep = inside & (panel[common-1]==0)
    x = common[keep]
    g = np.interp(x,bp,cm)
    k = np.searchsorted(coords,x)
    dist = np.minimum(coords[k]-x,x-coords[k-1])
    check((dist>0).all() and (np.diff(g)>=0).all(),"Panel exclusion")
    audit = dict(panel=len(coords),grid=len(ix),min_bp=bp[0],max_bp=bp[-1],
                 min_cm=float(cm[0]),max_cm=float(cm[-1]),joint=len(common),
                 outside=int((~inside).sum()),excluded=int((inside & ~keep).sum()),retained=len(x))
    return audit,x,g,dist,a[i[keep]],b[j[keep]]


def subset(arm,pos,cm,distance,x,y):
    col = {"primary":0,"strict":1,"far30":0,"separate":2}[arm]
    a,b = x[:,col],y[:,col]
    mask = a.any(1)&b.any(1)
    if arm=="far30":
        mask &= distance>30
    return pos[mask],cm[mask],distance[mask],a[mask],b[mask]


def identify(a,b):
    n,m = a.sum(1),b.sum(1)
    low = np.minimum(n,m)
    x,y = a.argmax(1),b.argmax(1)
    opp = (low>=6)&(n==a.max(1))&(m==b.max(1))&(x!=y)
    tv = opp & (x%2!=y%2)
    return n,m,low,x,y,opp,tv


def unanimous(arm,bp,cm,dist,a,b,scope,out):
    n,m,low,x,y,opp,tv = identify(a,b)
    for j in np.flatnonzero(opp):
        out["conflicts"].append(dict(arm=arm,bp=bp[j],cm="%.9f"%cm[j],distance=dist[j],
                                     woman=BASES[x[j]],infant=BASES[y[j]],
                                     depth_woman=n[j],depth_infant=m[j],tv=int(tv[j])))
    return {label:{k:(bp[idx][low[idx]>=k],bp[idx][opp[idx] & (low[idx]>=k)],
                      bp[idx][tv[idx] & (low[idx]>=k)]) for k in (6,10)} for label,idx in scope.items()}


def concordance(sets):
    for arm in ARM:
        for label,tests in sets[arm].items():
            for k,(eligible,opp,tv) in tests.items():
                paired,other,other_tv = sets["strict" if arm=="primary" else "primary"][label][k]
                both = np.intersect1d(eligible,paired,assume_unique=True)
                overlap = np.intersect1d(opp,other,assume_unique=True)
                # A retained primary unanimous base must have the same identity in each subset.
                retained = np.intersect1d(opp if arm=="primary" else other,both,assume_unique=True)
                check(np.array_equal(overlap,retained),(arm,label,k))
                yield dict(arm=arm,region=label,depth=k,eligible=len(eligible),conflicts=len(opp),
                           tv=len(tv),joint_eligible=len(both),joint_conflicts=len(overlap),
                           joint_tv=len(np.intersect1d(tv,other_tv,assume_unique=True)))


def evaluate(arm,data,limits,out):
    bp,cm,dist,a,b = subset(arm,*data)
    exterior = (cm<38.5)|(cm>=70.)
    def span(lo,hi):
        return slice(*np.searchsorted(cm,[lo,hi]))
    scope = {name:span(*bounds) for name,bounds in BOUNDS.items()}
    sets = unanimous(arm,bp,cm,dist,a,b,{**scope,"exterior":exterior},out)
    v = rates(a,b,dist)
    bg = totals(v,exterior)
    tables = {key:totals(v,ix) for key,ix in scope.items()}
    check(np.allclose(tables["full"],sum(tables[k] for k in SLICES)) and
          np.allclose(tables["first"],tables["best"]+tables["shoulder"]),"Slice sums")
    out["coverage"].append(dict(arm=arm,joint=len(bp),exterior=int(exterior.sum()),
                                flanks=int((~exterior).sum()-tables["full"][:,0].sum()),
                                full=int(tables["full"][:,0].sum())))
    for name,(lo,hi) in BOUNDS.items():
        f = tables[name]
        meta = dict(arm=arm,region=name,lo=lo,hi=hi)
        out["between"].extend(compare(f,bg,meta,both=False))
        out["excess"].extend(compare(f,bg,meta))
        if name not in LEADS:
            continue
        for block,(s,t) in SLICES.items():
            if s>=lo and t<=hi:
                out["leaveout"].extend(compare(f-tables[block],bg,dict(**meta,omit=block)))
        for start,end in controls(lo,hi,limits):
            sample = totals(v,span(start,end))
            out["controls"].extend(compare(sample,bg-sample,dict(arm=arm,region=name,lo=start,hi=end)))
    for name in (*REGIONS,"exterior"):
        mat = bg if name=="exterior" else tables[name]
        for i in np.flatnonzero(mat[:,0]):
            r = dict(arm=arm,region=name,woman_bin=i//24,infant_bin=(i//4)%6,distance_bin=i%4,
                     sites=int(mat[i,0]))
            for j,k in enumerate(("between","between_tv","woman","woman_tv","infant","infant_tv")):
                r[k] = "%.12f"%mat[i,1+j] if j<2 or (r["woman_bin"] and r["infant_bin"]) else "NA"
            out["strata"].append(r)
    out["moving"].extend(moving.scan(arm,limits,v,span,bg))
    print(arm,out["coverage"][-1],flush=True)
    return sets


def main(map_file,snp,dest):
    audit,*data = joint(map_file,snp)
    out = defaultdict(list)
    out["map_audit"].append(audit)
    out["molecules"].extend(summarize(rows(SOURCE/"conflicts.tsv")))
    print(audit,flush=True)
    limits = (audit["min_cm"],audit["max_cm"])
    sets = {arm:evaluate(arm,data,limits,out) for arm in ARM}
    out["opposing"].extend(concordance(sets))
    out["outcomes"].extend(outcomes(out["excess"],out["leaveout"],out["controls"]))
    out["origins"].extend(moving.summarize(out["moving"],out["controls"],out["excess"]))
    save(dest/"conflicts.tsv",out.pop("conflicts",[]),CONFLICT_COLS)
    for k,vals in out.items():
        save(dest/(k+".tsv"),vals)


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("map",type=Path)
    p.add_argument("snp",type=Path)
    p.add_argument("--out",type=Path,required=True)
    args = p.parse_args()
    main(args.map,args.snp,args.out)
