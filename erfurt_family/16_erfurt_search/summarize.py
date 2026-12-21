"""Collect a verified replay and build compact summaries, with overlapping modes separate."""
from collections import Counter
from pathlib import Path
import shutil
from statistics import mean
from stage import HERE, OUT, SON, GRAVE, FAMILY, MODES, read, require, save, sha

PARTS = {
    "primary": "alignment background context contrasts control_grid direct_tests draws entries entry_tests genome "
               "historical historical_tests opportunities passes polarity prior simulations",
    "diagnostics": "boundary_pairs boundary_votes captures common_background common_control_grid common_draws "
                   "common_span modern_qc score_check sensitivity unimputed",
    "overlaps": "bray linked strings"
}


def table(k):
    return read(OUT/(k+".tsv"))


def inventory():
    for path in sorted(OUT.glob("*.tsv")):
        if path.name!="files.tsv":
            yield dict(file=path.name,rows=str(len(read(path))),bytes=str(path.stat().st_size),sha256=sha(path))


def collection(trials,copy=False):
    for trial,part in zip(trials,PARTS,strict=True):
        folder = Path(trial)
        for key in set(PARTS[part].split())|{"historical","polarity","alignment"}:
            f = folder/(key+".tsv")
            d = OUT/f.name
            if copy and not d.exists():
                shutil.copyfile(f,d)
            require(sha(f)==sha(d),f)


def breadth():
    genome,opportunities,passes = map(table,("genome","opportunities","passes"))
    for mode in MODES:
        def take(data,side):
            return [r for r in data if r["mode"]==mode and r["role"]=="search" and
                    (side=="either" or r["side"]==side)]
        for side in ("father","mother","either"):
            g,w,h = [take(data,side) for data in (genome,opportunities,passes)]
            exposure = {(r["id"],r["window"]) for r in h}
            loci = 0
            last = {}
            for r in sorted(h,key=lambda a:int(a["start_cm"])):
                k = r["id"],r["chrom"]
                if int(r["start_cm"])>=last.get(k,-1):
                    loci += 1
                last[k]=int(r["end_cm"])
            require(len(w)==len(g) and sum(int(r["passing"]) for r in w)==len(h),"opportunities")
            denom = {r["id"]:int(r["evaluable"]) for r in w}
            require(all(denom[r["id"]]==int(r["evaluable"]) for r in w), "same sites")
            yield dict(mode=mode,side=side,people=len(denom),genome_review=sum(int(r["review"]) for r in g),
                       windows=sum(denom.values()),passing=len(exposure),merged_spans=loci,
                       with_pass=len({r["id"] for r in h}),window_review=sum(int(r["review"]) for r in h),
                       exchange_mean=f'{mean(int(r["windows"]) for r in table("draws") if r["mode"]==mode and int(r["draw"])):.2f}'
                       if side=="either" else "NA")


def recovery():
    for mode in MODES:
        for side in ("father","mother"):
            rows = [r for r in table("simulations") if r["mode"]==mode and r["side"]==side]
            require(len(rows)==8,"implant subset")
            yield dict(mode=mode,side=side,**{k:sum(int(r[k]) for r in rows) for k in list(rows[0])[3:]})


def screen():
    contrasts = {(r["id"],r["source"]):r for r in table("contrasts") if r["mode"]=="imputed"}
    records = table("historical_tests")
    for name in ("search","prior","family","control"):
        def group(r):
            if r["source"].startswith("old_"):
                return "prior"
            if r["id"] in FAMILY:
                return "family"
            return "control" if r["id"]==GRAVE else "search"
        rows = [r for r in records if group(r)==name]
        for side in ("father","mother","unresolved"):
            sub = [r for r in rows if r["concordant"]==side]
            both = [r for r in sub if int(r["both"])]
            n = 0
            if side!="unresolved":
                for r in both:
                    t = contrasts[r["id"],r["source"]]
                    n += (int(t["both_conflict"])+int(t["raw_m" if side=="father" else "raw_f"])==0)
            yield dict(source=name,concordant=side,windows=len(sub),both_checks=len(both),
                       people_both=len({r["id"] for r in both}),both_without_conflicts=n if side!="unresolved" else "NA")


def intersections():
    rows = table("linked")
    for marker in ("all","tv"):
        sub = [r for r in rows if r["markers"]==marker]
        for side in ("f","m"):
            for name,parts in (("historical",["historical"]),("modern",["modern"]),
                               ("both",["historical","modern"]),("joint_sites_only",["joint"])):
                keep = [r for r in sub if all(int(r[p+"_against_"+side])==0 and
                                              int(r[p+"_allow_"+side+"_only"])>0 for p in parts)]
                coords = lambda group: len({(r["chrom"],r["start_cm"]) for r in group})
                yield dict(markers=marker,side=side,test=name,opportunities=len(sub),
                           coordinates=coords(sub),compatible=len(keep),distinct_coordinates=coords(keep))


SUMMARIES = dict(breadth=breadth,recovery=recovery,screen=screen,intersections=intersections)
if __name__=="__main__":
    import sys
    collection(sys.argv[1:],copy=True)
    for name,summary in SUMMARIES.items():
        save(OUT/(name+".tsv"),summary())
    save(OUT/"files.tsv",inventory())
