"""Fixed sample roles and shared inputs for the four comparisons."""
from functools import lru_cache
from pathlib import Path

from prepare import ALL, CODES, NEW, PRIOR, OUT, WORK, rows, check, sha

BABY, GRAVE7 = (i+".AG" for i in NEW)
MAN, WOMAN, YOUNG = CODES
CASES = {
    "grave5": (MAN,BABY,19,55.,77.),
    "erfurt_young": (BABY,YOUNG,19,55.,77.),
    "zeytinliada": (WOMAN,BABY,19,55.,77.),
    "grave7": (GRAVE7,BABY,15,40.,58.),
}


def panel(case):
    from itertools import combinations, product
    a,b,c,_,_ = CASES[case]
    family = {r["id"]:r["family"] for r in rows(PRIOR/"families.tsv")}
    region = {r["id"]:r["region"] for r in rows(PRIOR/"history.tsv")}
    refs = [r for r in rows(PRIOR/"east_short_references.tsv") if r["region"]=="Anatolia"]
    def eligible(which,exclude):
        banned = {family[k] for k in exclude}
        ids = [r["id"] for r in refs if r["kind"]==which and family[r["id"]] not in banned]
        check(len({family[k] for k in ids})==len(ids),"Reference families")
        return ids
    four = [BABY,MAN,YOUNG,WOMAN if c==19 else GRAVE7]
    check(len({family[k] for k in four})==4,case)
    active = {"mixed":eligible("mixed",(a,b)),"regional":eligible("regional",(a,b)),
              "four":eligible("mixed",four)}
    mixed = active["mixed"]
    west,anatolia = ([k for k in mixed if region[k]==place] for place in ("West","Anatolia"))
    check(len(west)+len(anatolia)==len(mixed),case)
    pairs = combinations(anatolia,2) if case=="zeytinliada" else product(west,anatolia)
    controls = [(r["id1"],r["id2"],r["control"]) for r in rows(PRIOR/"east_controls.tsv")]
    controls.append(("I33810.TW","I33886.TW","Hvar_second_degree"))
    return active,family,list(pairs),controls


def loader(previous,chrom):
    import numpy as np
    @lru_cache(None)
    def read(person,whole=False):
        suffix,field = (f"_chr{chrom}",f"chr{chrom}_sha256") if whole else ("","counts_sha256")
        if person in ALL:
            q = PRIOR/("prev_"+person+"_qc.tsv")
            root = Path(previous)/"work"
        else:
            check(person in NEW,person)
            q = OUT/(person+"_qc.tsv")
            root = WORK
        path = root/(person+suffix+".npy")
        qc, = rows(q)
        check(qc["person"]==person and sha(path)==qc[field],path.name)
        return np.load(path,mmap_mode="r")
    return read
