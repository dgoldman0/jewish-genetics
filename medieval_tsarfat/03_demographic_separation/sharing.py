"""Reconstruct pair and individual summaries from the archived segment calls."""
from collections import defaultdict
from itertools import combinations, product
from math import fsum
from statistics import mean, median

from records import CORE, IBD, OUT, ROH, WEST, read, samples, write


def selections():
    yield from samples()
    sites = {r["id"]: int(r["sites_1240k"]) for r in read(OUT/"roster.tsv")}
    yield "coverage", tuple(k for k in WEST if sites[k] >= 300000), tuple(k for k in CORE if sites[k] >= 300000)


def lengths_by_pair():
    lengths = defaultdict(list)
    for r in read(IBD/"ancibd_segments.tsv"):
        if r["ibd_type"] == "IBD1":
            lengths[frozenset((r["iid1"],r["iid2"]))].append((int(r["ch"]), float(r["length_cm"])))
    known = set()
    for r in read(IBD/"ancibd_pair_summary.tsv"):
        key = frozenset((r["iid1"],r["iid2"]))
        assert key not in known
        known.add(key)
        for limit in (8,12,16,20):
            values = [v for _,v in lengths[key] if v >= limit]
            assert len(values) == int(r[f"n_ibd1_ge{limit}"])
            assert abs(sum(values)-float(r[f"sum_ibd1_ge{limit}"])) < .00501
    assert len(known) == 496 and set(lengths) == known
    return lengths


def make_sharing():
    pairs = lengths_by_pair()
    spectrum, runs, groups = [], [], []
    roh = defaultdict(list)
    for r in read(ROH/"haproh_segments.tsv"):
        roh[r["genetic_id"]].append(float(r["length_cm"]))
    assert {i for i in CORE if max(roh[i],default=0) >= 20} == {"I14736.AG","I14739.AG","I14741.AG.TW"}
    for name,w,e in selections():
        assert not set(w).intersection(e)
        assert len(set(k.split(".")[0] for k in w+e)) == len(w)+len(e)
        groups.append(dict(sample=name, west=",".join(w), core=",".join(e)))
        for label,people in (("W",w),("E",e)):
            for lo,hi in ((4,8),(8,20),(4,20)):
                cm = [sum(x for x in roh[k] if lo <= x < hi) for k in people]
                runs.append(dict(sample=name, group=label, min_cm=lo, below_cm=hi, people=len(people),
                                 segments=sum(lo<=x<hi for k in people for x in roh[k]),
                                 mean_cm=mean(cm), median_cm=median(cm)))
        for label,combos in (("WW",combinations(w,2)), ("EE",combinations(e,2)), ("WE",product(w,e))):
            cells = [pairs[frozenset(k)] for k in combos]
            assert cells
            for omit in range(23 if name=="primary" else 1):
                values = [x for cell in cells for c,x in cell if c != omit]
                row = dict(sample=name, omit_chr=omit, group=label, pairs=len(cells))
                for threshold in (8,12,16,20):
                    keep = [v for v in values if v >= threshold]
                    row[f"n{threshold}"] = len(keep)
                    row[f"cm{threshold}"] = fsum(keep)/len(cells)
                spectrum.append(row)
    write("selections", groups)
    write("sharing", spectrum)
    write("runs", runs)


def check_tracts():
    by_chr = read(OUT/"mismatch_chromosomes.tsv")
    by_pair = read(OUT/"mismatches.tsv")
    results = []
    for group,mode in product(("EE","WE"),("all","tv")):
        def selected(r):
            return r["group"] == group and (mode == "all" or int(r["transversion"]) == 1)
        def summarize(name,omit,rows):
            data = [r for r in rows if selected(r)]
            out = dict(group=group, mode=mode, sample=name, omit_chr=omit)
            for flag, tag in (("0","outside"),("1","inside")):
                part = [r for r in data if r["inside"] == flag]
                n = sum(int(r["sites"]) for r in part)
                assert n
                out[tag+"_sites"] = n
                out[tag+"_observed"] = sum(int(r["mismatches"]) for r in part)/n
                out[tag+"_other"] = fsum(float(r["expected"]) for r in part)/n
                out[tag+"_contrast"] = out[tag+"_observed"]-out[tag+"_other"]
            out["difference"] = out["inside_contrast"]-out["outside_contrast"]
            results.append(out)
        summarize("primary", 0, by_pair)
        for c in range(1,23):
            summarize("primary", c, [r for r in by_chr if int(r["chrom"]) != c])
        # The comparator at each site stays fixed. Only focal pairs are removed.
        for name,w,e in selections():
            if name.startswith("swap") or name == "primary":
                continue
            summarize(name, 0, [r for r in by_pair if r["partner"] in e and r["focal"] in w+e])
    write("mismatch_checks", results)


if __name__ == "__main__":
    entries = {r["source"]:r for f in ("inputs","map_inputs") for r in read(OUT/(f+".tsv"))}
    write("inputs", entries.values())
    make_sharing()
    check_tracts()
    print("Checked all 496 pair records and summarized the selected comparisons.")
