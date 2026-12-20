"""Compute the published summaries and apply the original direction rules."""
from collections import Counter
import csv
import itertools
from pathlib import Path

OUT=Path(__file__).resolve().parent/"outputs"


def read(name):
    with (OUT/(name+".tsv")).open(newline="",encoding="utf8") as f:
        return list(csv.DictReader(f,delimiter="\t"))


def rowsum(rows,keys):
    return {k:str(sum(int(r[k]) for r in rows)) for k in keys.split()}


def classification(rows):
    primary=[r for r in rows if r["gp"]=="0.99" and r["check"] in ("all","tv")]
    if len(rows)!=40 or len(primary)!=4:
        raise ValueError("Missing direction check")
    adequate=all(int(r["n"])>=(30 if r["check"]=="all" else 6) for r in primary)
    def evaluate(r):
        if r["difference"]=="NA":
            return "sparse"
        v=float(r["difference"])
        return "mother" if v>0 else ("father" if v<0 else "tie")
    hits=Counter(map(evaluate,primary))
    direction="sparse" if not adequate else ("mother" if hits["mother"]==4 else (
        "father" if hits["father"]==4 else "mixed"))
    # The design requires whole-interval transversions at 0.99 and all markers
    # in both threshold repeats. Also show the two extra TV comparisons per mode.
    base=[r for r in rows if r["gp"]=="0.99" or r["check"]!="tv"]
    all_counts=Counter(map(evaluate,rows))
    stable=direction in ("mother","father") and all(evaluate(r)==direction for r in base)
    return dict(sample=rows[0]["sample"],primary=direction,stable=direction if stable else "unresolved",
                checks=str(len(base)),all_with_extra_tv=str(len(rows)),maternal=str(all_counts["mother"]),
                paternal=str(all_counts["father"]),ties=str(all_counts["tie"]),sparse=str(all_counts["sparse"]))


def summaries():
    transmissions=read("transmissions")
    families,controls,decisions=[],[],[]
    for family,cut,group in itertools.product("AB",("0.95","0.99","0.999"),("all","tv")):
        rows=[r for r in transmissions if (r["family"],r["gp"],r["sites"])==(family,cut,group)]
        families.append(dict(family=family,gp=cut,sites=group,
                        **rowsum(rows,"before usable conflict ambiguous equal distinct resolved distinct_both_observed")))
    tests=read("rotations")
    for p in dict.fromkeys(r["sample"] for r in tests):
        decisions.append(classification([r for r in tests if r["sample"]==p]))
    sim=read("implants")
    for mode,subset,state in itertools.product(("imputed","direct"),("all","tv"),("mother","father","background")):
        rows=[r for r in sim if (r["mode"],r["sites"],r["truth"])==(mode,subset,state)]
        controls.append(dict(mode=mode,sites=subset,truth=state,**rowsum(rows,"trials maternal paternal ties sparse")))
    return {"families":families,"decisions":decisions,"controls":controls}


if __name__=="__main__":
    for name,rs in summaries().items():
        with (OUT/(name+".tsv")).open("x",newline="",encoding="utf8") as f:
            writer=csv.DictWriter(f,fieldnames=list(rs[0]),delimiter="\t",lineterminator="\n")
            writer.writeheader()
            writer.writerows(rs)
