"""Apply the post-replay control and marker checks without changing the primary fits."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from prepare import IDS, PRIOR, WORK, OUT, C, LO, HI, check, rows, save, sha
from model import base_grid, counts, engine, frequencies, grid, observation, prepare_panel, record
from fixed import load
from pedigree import features, vector, distances, tail
from pedigree_checks import matched_controls


def conflicts(dest):
    p = counts.mapping()
    idx = np.flatnonzero((p.chrom==C) & (p.cm>=LO) & (p.cm<HI))
    on = np.isin(idx,p.take)
    mats = [load(k)[idx] for k in IDS]
    x,y = [counts.stats.profile(m,np.zeros(len(idx),bool)) for m in mats]
    inside = [r for r in rows(OUT/"tracts.tsv") if r["arm"]=="S35031" and int(r["chrom"])==C]
    hits = []
    for i in np.flatnonzero((x.g>=0)&(y.g>=0)&(abs(x.g-y.g)==2)):
        j = idx[i]
        r = dict(chrom=C,bp37=p.bp[j],cm=round(float(p.cm[j]),8),markers="grid" if on[i] else "extra",
                 transversion=int(p.tv[j]),first=chr(p.first[j]),second=chr(p.second[j]),
                 in_S35031=int(any(float(v["start"])<=p.cm[j]<float(v["end"]) for v in inside)))
        for name,values in zip(("S33811","S35031","S14839"),[*mats[0][i],*mats[1][i]],strict=True):
            for label,n in zip(("first","second","other"),values,strict=True):
                r[name+"_"+label] = int(n)
        hits.append(r)
    for v in rows(OUT/"markers.tsv"):
        if v["region"]=="core" and v["arm"]=="opposite":
            m = v["markers"].split("_")[0]
            n = sum(h["markers"]==m and (not v["markers"].endswith("_tv") or h["transversion"]) for h in hits)
            check(n==float(v["observed"]),v)
    save(dest/"conflicts.tsv",hits)


def calibrate(old,dest,workers):
    labels = {"Erfurt_first":"parent","Erfurt_second":"parent","Hesi_sisters":"siblings",
              "Hvar":"degree2or3","Hvar_second_degree":"degree2or3"}
    p,_ = base_grid()
    g = grid(p)
    with TemporaryDirectory(dir=WORK) as tmp:
        lib = engine(tmp)
        _,_,local,bg,proxy = prepare_panel(old,lib,p,g,workers,Path(tmp))
        check(sha(Path(tmp)/"single.tsv")==sha(OUT/"single.tsv"),"Original comparisons")
        family = {r["id"]:r["family"] for r in rows(PRIOR/"families.tsv")}
        ref = [r["id"] for r in rows(PRIOR/"references.tsv") if r["pool"]=="mixed"]
        one = counts.archive_calls(old)[1]
        mask = (((p.chrom==6)&(p.bp>=25000000)&(p.bp<=35000000)) |
                ((p.chrom==8)&(p.bp>=7000000)&(p.bp<=13000000)))
        def call(k):
            if k not in data:
                data[k] = one(k)
                data[k][mask] = 2
            return data[k]
        data = {}
        for name in ref:
            call(name)
        targets = []
        for r in local:
            if r["group"] not in labels:
                continue
            a,b = r["id1"],r["id2"]
            keep = [k for k in ref if family[k] not in {family[a],family[b]}]
            obs = observation(lib,p,g,frequencies(data,keep),call(a),call(b))
            summary = record(lib,g,obs)[2]
            check(all(r[k]==v for k,v in summary.items()),r["group"])
            targets.append((dict(r,group=labels[r["group"]]),obs))
        check(len(targets)==5,"Registered controls")
        tables = {"controls":rows(OUT/"controls.tsv")}
        with ThreadPoolExecutor(max_workers=workers) as pool:
            matched_controls(pool,lib,g,targets,bg,proxy,tables,(features,vector,distances,tail))
        save(dest/"matched.tsv",tables["matched"])


if __name__=="__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("historical",type=Path)
    ap.add_argument("--workers",type=int,default=4,choices=range(1,5))
    ap.add_argument("--out",type=Path,default=OUT)
    args = ap.parse_args()
    conflicts(args.out)
    calibrate(args.historical,args.out,args.workers)
