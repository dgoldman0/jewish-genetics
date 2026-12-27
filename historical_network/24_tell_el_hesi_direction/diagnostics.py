"""Supplementary control boundaries, sequence flanks and depth-dependent concordance."""
import sys

import numpy as np

from common import (TESTS, WINDOWS, REQUIRED, REGIONS, TMP, OUT, align, emit, panels)
from intervals import intervals, genetic_map
from compare_copies import section, assignment, CONTROL_IDS
from analyze_reads import counts, get, score
from roster import rows


def boundaries():
    files = TMP/"eur.txt",TMP/"all.txt"
    for path,names in zip(files,panels.load_kg_panel()):
        path.write_text("\n".join(names)+"\n")
    d = panels.load_2m_all()
    pos,cm = genetic_map(4)
    lo,hi = 11285331,17224345
    core = (lo,hi,*np.interp([lo,hi],pos,cm))
    data = []
    for name in ["positive","opposite","original_overlap"]:
        label = "positive" if name=="original_overlap" else name
        span = core if name=="original_overlap" else intervals(label)["core"]
        people = CONTROL_IDS[label]
        meta,grid,raw,freqs,_,_,gt,gp = section(d,label,"core",span,people,files)
        ok = np.logical_and.reduce([gp[p]>=.99 for p in people])
        dosage = np.column_stack([gt[p].sum(axis=1) for p in people])
        conflict = ok & (np.ptp(dosage,axis=1)==2)
        summary = dict(control=name,start=meta["start"],end=meta["end"],
                       high_gp=int(ok.sum()),conflicts=int(conflict.sum()),
                       high_tv=int((ok&grid["tv"]).sum()),conflicts_tv=int((conflict&grid["tv"]).sum()))
        data.extend(assignment(summary,people,grid,raw,freqs,span))
    emit("control_bounds",data)
    print([(r["control"],r["high_gp"],r["conflicts"],r["difference"]) for r in data])


def depth():
    d = panels.load_2m_all()
    # Use one raw profile per person, including controls with and without imputation.
    people = [s["sample"] for s in rows(OUT/"samples.tsv")]
    data = []
    for who,keys in REQUIRED.items():
        for key in keys:
            ch = REGIONS[key][0]
            x = get(who,key)
            bp = x["pos"]
            draws,_,_ = align(d,ch,bp,x["ref"],x["alt"])
            keep = x["is_tv"].copy()
            for c,lo,hi in WINDOWS.values():
                if c==ch:
                    keep &= (bp<lo)|(bp>hi)
            for trim in ("standard","strict"):
                r,a = counts(x,who,trim)
                for dp in range(1,6):
                    m = keep & (((r>=dp)&(a==0)) | ((a>=dp)&(r==0)))
                    def rate(p):
                        ix = m & (draws[p]<2)
                        n = int(ix.sum())
                        k = int(((a[ix]>0)==draws[p][ix]).sum())
                        return k/n if n else -1,n,k
                    frac,n,k = rate(who)
                    # Each candidate can have different coverage among these same read sites.
                    rivals = [(s,p,num) for p in people if p!=who
                              for s,num,_ in (rate(p),) if num>=100]
                    runner,person,nrunner = max(rivals,default=(-1,"NA",0))
                    data.append(dict(person=who,region=key,trim=trim,min_depth=dp,n=n,matches=k,
                                     concordance=round(frac,6) if n else "NA",
                                     rank=1+sum(s>frac for s,_,_ in rivals) if n>=100 else "NA",
                                     n_other=len(rivals),best_other=person,n_best=nrunner,
                                     other_conc=round(runner,6) if nrunner else "NA"))
    emit("depth",data)


def nearby():
    data = []
    for label,pairs in TESTS.items():
        key = "1" if label.startswith("1") else label[:2]
        spans = {s:t[:2] for s,t in intervals(label).items() if s!="core"}
        if label=="1q":
            spans["Syria_overlap"] = (243686913,245022553)
        for a,b in pairs:
            x,y = get(a,key),get(b,key)
            for part,(lo,hi) in spans.items():
                base = ~x["in_panel"] & (x["pos"]>=lo) & (x["pos"]<=hi)
                for trim in ("standard","strict"):
                    ra,rb = counts(x,a,trim),counts(y,b,trim)
                    for markers in ("all","tv"):
                        m = base if markers=="all" else base & x["is_tv"]
                        for ref in ("eur","all"):
                            result = score(ra,rb,x["af_"+ref],m,4096)
                            data.append(dict(window=label,a=a,b=b,part=part,start=lo,end=hi,
                                             trim=trim,markers=markers,ref=ref,**result))
            print(label,a,b)
    emit("read_boundaries",data)


if __name__ == "__main__":
    if sys.argv[1:] in ([],["panel"]):
        boundaries()
    if sys.argv[1:] in ([],["sequence"]):
        depth()
        nearby()
