"""Place the same 5.25 cM comparison anywhere on a quarter-centimorgan grid."""
import numpy as np

from core import C,START,END,MID,WIDTH,NAMES,check,save,rounded,percentile
from signals import lower_scores

SPAN = MID-START


def starts(z,p,ctrl):
    by_start = {}
    for ch,ii in enumerate(p.block,1):
        cm = p.cm[ii]
        lo = np.arange(np.ceil(cm[0]*4),np.floor((cm[-1]-SPAN)*4)+1)/4
        hi = lo+SPAN
        a,b = np.searchsorted(cm,[lo,hi])
        invalid = np.r_[0,np.cumsum(~p.regular[ii])]
        valid = (b>a)&(invalid[b]==invalid[a])
        if ch==C:
            valid &= (lo>=END+WIDTH)|(hi<=START-WIDTH)
        sites = (z.ch==ch)&(z.first|z.second)
        pos = z.cm[sites]
        loc = np.searchsorted(pos,np.column_stack([lo[valid],hi[valid]]))
        values,_ = lower_scores(z.s[sites],z.first[sites],loc)
        for x,y in zip(lo[valid],values,strict=True):
            by_start[ch,float(x)] = rounded(y)
    maxima = []
    for w in ctrl[1:]:
        # Some quarter-grid starts fall entirely in map gaps. Use only starts with markers.
        candidates = [(by_start[w["chrom"],x],x) for x in (w["start"]+j/4 for j in range(22))
                      if (w["chrom"],x) in by_start]
        check(len(candidates)>0,"Empty control block")
        value,start = max(candidates,key=lambda r:r[0])
        maxima.append(dict(reference=ctrl[0]["reference"],chrom=w["chrom"],block=w["start"],
                           matched=w["matched"],available=len(candidates),start=start,score=value))
    return by_start,maxima,ctrl[0]["first"]


def compare(sweeps,dest):
    save(dest/"moving.tsv",[r for k in NAMES for r in sweeps[k][1]])
    places = list(sweeps["mixed"][0])
    check(places==list(sweeps["regional"][0]),"Common eligible starts")
    rows = []
    for name in NAMES:
        scores,windows,fixed = sweeps[name]
        values = np.array([r["score"] for r in windows])
        match = np.array([r["score"] for r in windows if r["matched"]])
        rows.append(dict(reference=name,score=fixed,blocks=len(values),at_least=int((values>=fixed).sum()),
                         matched=len(match),matched_at_least=int((match>=fixed).sum()),p95=percentile(match),
                         starts=len(places),starts_at_least=sum(v>=fixed for v in scores.values())))
    regions = []
    full = []
    for c,x in places:
        delta = min(sweeps[k][0][c,x]-sweeps[k][2] for k in NAMES)
        if delta>=0:
            if regions and regions[-1][0]==c and regions[-1][2]>x:
                regions[-1][2] = x+SPAN
            else:
                regions.append([c,x,x+SPAN])
        full.append(dict(chrom=c,start=x,end=x+SPAN,**{k:sweeps[k][0][c,x] for k in NAMES},
                         margin=rounded(delta)))
    out = []
    for r in sorted(full,key=lambda v:-v["margin"]):
        if all(s["chrom"]!=r["chrom"] or abs(s["start"]-r["start"])>=SPAN for s in out):
            out.append(r)
        if len(out)==5:
            break
    save(dest/"strongest.tsv",out)
    for r in rows:
        r["joint_starts"] = sum(v["margin"]>=0 for v in full)
        r["joint_regions"] = len(regions)
        print("Sliding",r,flush=True)
    save(dest/"sliding.tsv",rows)
