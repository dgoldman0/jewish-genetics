"""Run the existing Study 23 read likelihood at fixed positions, with adjacent controls."""
from functools import lru_cache
import json
import time

import numpy as np

from common import (CACHE, CAT, TESTS, WINDOWS, REGIONS, REQUIRED, panels, reads,
                    align, sha, emit)
from intervals import intervals


@lru_cache(None)
def archive(who):
    path = CACHE / (who+".npz")
    meta = json.loads(path.with_suffix(".json").read_text())
    if sha(path) != meta["counts"]["sha256"] or meta["build"] != "GRCh37":
        raise ValueError(f"Archive mismatch for {who}")
    with np.load(path,allow_pickle=False) as f:
        return dict(f)


def get(who,key):
    return {k[len(key)+1:]:v for k,v in archive(who).items() if k.startswith(key+"_")}


def counts(x,who,trim):
    return x["t7" if trim=="strict" or who==CAT else "t2"].astype(np.int32)


def identity():
    d = panels.load_2m_all()
    rows = []
    for who,keys in REQUIRED.items():
        for key in keys:
            ch = REGIONS[key][0]
            x = get(who,key)
            bp = x["pos"]
            g,same,swap = align(d,ch,bp,x["ref"],x["alt"])
            outside = x["is_tv"] & (g[who]<2)
            for c,lo,hi in WINDOWS.values():
                if c==ch:
                    outside &= (bp<lo) | (bp>hi)
            for trim in ["standard","strict"]:
                r,a = counts(x,who,trim)
                m = outside & (((r>=3)&(a==0)) | ((a>=3)&(r==0)))
                n = int(m.sum())
                matches = int(((a[m]>0)==g[who][m]).sum())
                rows.append(dict(person=who, region=key, trim=trim, same=same, swapped=swap,
                                 tv_called=int(outside.sum()), pure_dp3=n, matches=matches,
                                 concordance=round(matches/n,7) if n else "NA",
                                 passes=int(n>=100 and matches*100>=99*n)))
    emit("identity",rows)
    for row in rows:
        if row["trim"]=="standard":
            print(row["person"],row["region"],row["pure_dp3"],row["concordance"])
    return {(r["person"],r["region"],r["trim"]):r["passes"] for r in rows}


def control_intervals(label,key):
    ch,lo,hi = WINDOWS[label]
    width = hi-lo+1
    for i in range(12):
        if label=="2p":
            start = hi+2000001+i*width
        else:
            start = lo-2000000-(i+1)*width
        end = start+width-1
        if start<REGIONS[key][1] or end>REGIONS[key][2]:
            raise ValueError("Window outside grid")
        if any(c==ch and end>=a and start<=b for c,a,b in WINDOWS.values()):
            raise ValueError("Target overlap")
        yield start,end


def tags(x,ra,rb,m):
    af = x["af_all"]
    maf = np.minimum(af,1-af)
    rare = m & (maf>=.01-1e-10) & (maf<=.05+1e-10)
    def has_minor(k):
        return np.where(af<.5,k[1],k[0])>0
    joint = rare & (ra.sum(axis=0)>0) & (rb.sum(axis=0)>0)
    both = joint & has_minor(ra) & has_minor(rb)
    either = joint & (has_minor(ra)|has_minor(rb))
    unopposed = both & ((ra==0).any(axis=0)) & ((rb==0).any(axis=0))
    return dict(grid_rare=int(rare.sum()), callable_rare=int(joint.sum()),
                minor_either=int(either.sum()), minor_both=int(both.sum()),
                both_without_major=int(unopposed.sum()))


def score(ra,rb,af,m,sims):
    r = reads.read_level_llr_and_mc(*ra[:,m],*rb[:,m],af[m],eps=.002,n_mc=sims,seed=2301)
    def fmt(v):
        return round(float(v),9) if np.isfinite(v) else "NA"
    return {k:fmt(v) if k!="n_sites" else v for k,v in r.items()}


def main():
    start = time.monotonic()
    qc = identity()
    results,controls,rare = [],[],[]
    for label,pairs in TESTS.items():
        ch,lo,hi = WINDOWS[label]
        key = "1" if ch==1 else label[:2]
        for a,b in pairs:
            x,y = get(a,key),get(b,key)
            for attr in ("pos","ref","alt","af_eur","af_all","is_tv","in_panel"):
                if not np.array_equal(x[attr],y[attr]):
                    raise ValueError("Grid disagreement")
            bp = x["pos"]
            for trim in ("standard","strict"):
                ra,rb = counts(x,a,trim),counts(y,b,trim)
                for marker in ("all","tv"):
                    ids = dict(window=label, a=a, b=b, trim=trim, markers=marker)
                    keep = ~x["in_panel"]
                    if marker=="tv":
                        keep &= x["is_tv"]
                    for side,(left,right,_,_) in intervals(label).items():
                        if left<REGIONS[key][1] or right>REGIONS[key][2]:
                            raise ValueError("Flank outside grid")
                        m = keep & (bp>=left) & (bp<=right)
                        rare.append(dict(**ids,part=side,**tags(x,ra,rb,m)))
                    for ref in ("eur","all"):
                        af = x["af_"+ref]
                        ident = dict(**ids,ref=ref)
                        target = score(ra,rb,af,keep & (bp>=lo) & (bp<=hi),4096)
                        valid = []
                        for left,right in control_intervals(label,key):
                            ctrl = score(ra,rb,af,keep & (bp>=left) & (bp<=right),1)
                            controls.append(dict(**ident,start=left,end=right,n=ctrl["n_sites"],
                                                 llr=ctrl["llr"],mm=ctrl["rand_mm"]))
                            if ctrl["n_sites"]:
                                valid.append(ctrl)
                        rank,med = "NA","NA"
                        if valid and target["n_sites"]:
                            rank = 1+sum(c["llr"]>=target["llr"] for c in valid)
                            med = round(float(np.median([c["rand_mm"] for c in valid])),9)
                        results.append(dict(**ident,**target,rank=rank,n_controls=len(valid),
                                            median_mismatch=med,identity_ok=qc[a,key,trim]*qc[b,key,trim]))
            print(label,a,b,round(time.monotonic()-start,1),"s",results[-8])
    emit("read_tests",results)
    emit("read_controls",controls)
    emit("sequence_tags",rare)


if __name__ == "__main__":
    main()
