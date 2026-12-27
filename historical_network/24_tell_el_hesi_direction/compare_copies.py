"""Fixed-window checks using Genetic Kinship on raw draws and separate imputed counts."""
import itertools
from functools import lru_cache
import time

import h5py
import numpy as np

from common import (OUT, TMP, DISCOVERY, SID_DIR, WINDOWS, TESTS, ERF, panels, align, emit)
from intervals import CONTROLS, intervals, genetic_map
from roster import rows
from genetic_kinship import copies

CONTROL_IDS = {"positive":("SB676.SG","ROQ2","I14903.AG"),
               "opposite":("I14903.AG",ERF,"SB676.SG")}


@lru_cache(None)
def panel(ch):
    """The direction of each allele must agree across all imputed files."""
    bp,cm = genetic_map(ch)
    records = {}
    sources = {}
    for folder in (panels.H5_35_DIR, panels.S52_H5_DIR, SID_DIR):
        filename = folder / f"ch{ch}.h5"
        with h5py.File(filename) as h:
            for var in ("POS","MAP","REF","ALT"):
                arr = h["variants/"+var][:]
                if not np.array_equal(records.setdefault(var,arr),arr):
                    raise ValueError(f"Map or allele mismatch on {ch}, {var}")
            for j,who in enumerate(h["samples"].asstr()[:]):
                if who in sources:
                    raise ValueError("Ambiguous sample")
                sources[who] = filename,j
    ref,alt = [records[k].astype("S1").view(np.uint8) for k in ("REF","ALT")]
    return bp,cm,ref,alt,sources


def frequency(ref,alt,pos,ac):
    ones,zeros = np.zeros((2,len(pos)),dtype=np.int32)
    same = swap = 0
    for i,p in enumerate(pos):
        if p not in ac:
            continue
        r,a,x,y = ac[p]
        if (ord(r),ord(a)) == (ref[i],alt[i]):
            ones[i],zeros[i] = x,y
            same += 1
        elif (ord(r),ord(a)) == (alt[i],ref[i]):
            ones[i],zeros[i] = y,x
            swap += 1
    return (ones,zeros),same,swap


def section(d, label, part, span, people, files):
    lo,hi,lcm,hcm = span
    ch = (CONTROLS if label in CONTROLS else WINDOWS)[label][0]
    bp,cm,ref,alt,source = panel(ch)
    idx = slice(np.searchsorted(bp,lo),np.searchsorted(bp,hi,side="right"))
    bp,cm,ref,alt = (v[idx] for v in (bp,cm,ref,alt))
    if not len(bp) or cm.min()<lcm-1e-8 or cm.max()>hcm+1e-8:
        raise ValueError("Map boundary error")
    tv = np.isin(ref,[65,71]) != np.isin(alt,[65,71])
    raw,same,swap = align(d,ch,bp,ref,alt)
    if not set(people).issubset(raw):
        raise ValueError(set(people)-set(raw))
    meta = dict(window=label,part=part,chrom=ch,start=lo,end=hi,start_cm=round(lcm,7),
                end_cm=round(hcm,7),n_grid=len(bp),raw_same=same,raw_swap=swap)
    ac = panels.query_1000g_ac_and_eur_gt(ch,lo,hi,*files,[],[],[],[])[:2]
    freqs = {}
    for pop,p in zip(("eur","all"),ac):
        freqs[pop],meta[pop+"_same"],meta[pop+"_swap"] = frequency(ref,alt,bp,p)
        if meta[pop+"_same"]+meta[pop+"_swap"] < .8*len(bp):
            raise ValueError("Incomplete allele frequency query")
    ones,zeros = freqs["all"]
    total = ones+zeros
    rare = (total>=14) & (np.minimum(ones,zeros)*100>=total) & (np.minimum(ones,zeros)*20<=total)
    minor = (ones<zeros).astype(np.uint8)
    gt,gp = {},{}
    for who in people:
        path,j = source[who]
        with h5py.File(path) as h:
            gt[who] = h["calldata/GT"][idx,j,:].astype(np.int8)
            gp[who] = h["calldata/GP"][idx,j,:].astype(float).max(axis=1)
        if not np.all(np.isin(gt[who],[0,1])):
            raise ValueError("Invalid imputed genotype")
    data = dict(chrom=np.full(len(bp),ch),bp=bp,cm=cm,tv=tv)
    return meta,data,raw,freqs,rare,minor,gt,gp


def assignment(ids, persons, data, raw, freqs, span):
    ch = int(data["chrom"][0])
    calls = np.column_stack([raw[w] for w in persons])
    view = "pair" if len(persons)==2 else "triple"
    for ref,(ones,zeros) in freqs.items():
        d = dict(data,ones=ones,zeros=zeros,calls=calls)
        # Physical endpoints already sliced. Include the right boundary in the toolkit view.
        chk = copies.compare(d,[(ch,span[2],np.nextafter(span[3],np.inf))])["checks"][0]
        for marker in ("ts","tv"):
            allrows = [r for r in chk if r["comparison"]==view and r["markers"]==marker]
            x,*rest = allrows
            assert [r["omit"] for r in allrows]==list(range(5))
            yield dict(**ids,ref=ref,markers=marker,n=x["observed"],gap_cm=x["gap_cm"],
                       shared=x["shared"],alternative=x["alternative"],
                       shared_log_ratio=x["shared_log_ratio"],other_log_ratio=x["alternative_log_ratio"],
                       difference=x["difference"],min_n=min(r["observed"] for r in rest),
                       **{"drop"+str(r["omit"]):r["difference"] for r in rest})


def count_tags(ids,persons,tv,raw,rare,minor,gt,gp):
    """Raw carrier counts. Minimize simple mismatch counts for the separate phase diagnostic."""
    calls = np.column_stack([raw[w] for w in persons])
    observe = (calls<2).all(axis=1)
    present = (calls==minor[:,None]).all(axis=1)
    hi = np.logical_and.reduce([gp[w]>=.99 for w in persons])
    opts = list(itertools.product([0,1],repeat=len(persons)))
    def values(opt):
        return np.column_stack([gt[w][:,i] for w,i in zip(persons,opt)])
    mismatch = [int((hi & (np.ptp(values(opt),axis=1)>0)).sum()) for opt in opts]
    best = [opt for opt,v in zip(opts,mismatch) if v==min(mismatch)]
    unique = len(best)==1 and hi.any()
    compat = (values(best[0])==minor[:,None]).all(axis=1) & hi & present & rare
    return dict(**ids,observed=int(observe.sum()),joint_tv=int((observe&tv).sum()),
                rare_n=int((observe&rare).sum()),rare_shared=int((rare&present).sum()),
                rare_tv_n=int((observe&rare&tv).sum()),rare_tv_shared=int((rare&present&tv).sum()),
                high_gp=int(hi.sum()),mismatch=",".join(map(str,mismatch)),
                best="".join(map(str,best[0])) if unique else "tie",min_mm=min(mismatch),
                compatible=int(compat.sum()) if unique else "NA",
                compatible_tv=int((compat&tv).sum()) if unique else "NA")


def main():
    start = time.monotonic()
    if DISCOVERY.resolve() not in __import__("pathlib").Path(copies.__file__).resolve().parents:
        raise ValueError("Unexpected toolkit path")
    eur,world = panels.load_kg_panel()
    assert len(eur)==503 and len(world)==2504
    files = TMP/"eur.txt",TMP/"all.txt"
    for path,names in zip(files,(eur,world)):
        path.write_text("\n".join(names)+"\n")
    d = panels.load_2m_all()
    roster = [s["sample"] for s in rows(OUT/"samples.tsv")]
    checks,tags,grid = [],[],[]
    for label in [*CONTROLS,*TESTS]:
        if label in CONTROLS:
            groups = [CONTROL_IDS[label]]
        else:
            groups = [(a,b,c) for a,b in TESTS[label] for c in ["-",*roster] if c not in (a,b)]
        people = sorted({p for g in groups for p in g if p!="-"})
        for part,span in intervals(label).items():
            meta,data,raw,freqs,rare,minor,gt,gp = section(d,label,part,span,people,files)
            grid.append(meta)
            for a,b,c in groups:
                ids = dict(window=label,a=a,b=b,third=c,part=part)
                people_in_test = (a,b) if c=="-" else (a,b,c)
                checks.extend(assignment(ids,people_in_test,data,raw,freqs,span))
                tags.append(count_tags(ids,people_in_test,data["tv"],raw,rare,minor,gt,gp))
            print(label,part,len(groups),meta["n_grid"],"sites",round(time.monotonic()-start,1),"s")
    emit("grid",grid)
    emit("copy_checks",checks)
    emit("panel_tags",tags)


if __name__ == "__main__":
    main()
