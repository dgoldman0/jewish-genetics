"""Check compact records offline, with optional source and match regeneration."""
import argparse
from collections import Counter
from pathlib import Path
from tempfile import TemporaryDirectory

from cohort import ARMS, ids, key, roster, spans, references, windows, overlap
from context import (FOUR, CHR18, GROUPS, assign, matches, blocks, focus, calls, counts,
                     eligibility, measurement)
from prepare import (OUT, HISTORY, PREVIOUS, REPO, check, rows, save, sha, stage, manifest)
from quality import EXCLUDE
from sources import documents
from summarize import tables


def same(tmp, name, records):
    save(tmp/name, records)
    check((tmp/name).read_bytes() == (OUT/name).read_bytes(), name)


def inputs(tmp, args):
    pins = rows(OUT/"inputs.tsv")
    check(len({(r["file"],r["source"]) for r in pins}) == len(pins), "Duplicate input")
    for r in pins:
        if r["source"] == "jewish-genetics":
            f = REPO/r["file"]
            check(f.stat().st_size == int(r["size_bytes"]) and sha(f) == r["sha256"], f)
    if args.method:
        stage(args.method.resolve(), tmp/"stage")
        manifest(tmp/"stage", tmp/"inputs.tsv")
        check(sha(tmp/"inputs.tsv") == sha(OUT/"inputs.tsv"), "Git inputs")
    if args.sources:
        same(tmp, "people.tsv", documents(*args.sources))
    for name, expected in (("direct/replay", ["pairs","draws"]), ("replay", ["short","windows"]),
                           ("context_replay", ["comparison","focus"]), ("restricted_replay", ["restricted"]),
                           ("cedit_replay", ["cedit","cedit_windows"])):
        file = OUT/(name+".tsv")
        audit = rows(file)
        check([r["file"] for r in audit if r["file"] != "western_subset"] == [k+".tsv" for k in expected], file)
        for r in audit:
            check(r["forward"] == r["reverse"], name)
            if r["file"] != "western_subset":
                check(sha(file.parent/r["file"]) == r["forward"], r["file"])


def direct(pairs, controls):
    data = rows(OUT/"direct/pairs.tsv")
    trials = rows(OUT/"direct/draws.tsv")
    check(len(data) == 395 and {key(*ids(r)) for r in data} == {key(*k) for k in [*pairs,*controls]}, "Direct scope")
    check(len(trials) == 200 and {ids(r) for r in trials} == set(controls), "Marker trials")
    prior = {ids(r):r for r in rows(HISTORY/"wide/pairs.tsv")}
    for r in data:
        pair = ids(r)
        if pair in controls:
            check(dict(r,study="panel") == prior[pair] and r["evidence"] == "stable", pair)
            for arm in ("priority","density"):
                t = [u for u in trials if ids(u)==pair and u["arm"]==arm]
                window = spans(r[arm+"_window"])
                check([int(z["draw"]) for z in t] == list(range(1,21)), pair)
                check(abs(overlap(window,spans(r["baseline"]))-12) < 1e-7 and
                      sum(overlap(window,spans(z["intervals"])) >= 12-1e-7 for z in t)
                      == int(r[arm+"_votes"]) == 20, pair)
        else:
            check(r["trigger"] == r["joint"] == "0" and r["baseline"] == "none", pair)
    check(Counter(r["evidence"] for r in data) == {"asymmetric":373,"genome":17,"stable":5}, "Dispositions")


def scan(file, tasks, family, excluded=()):
    data = rows(OUT/file)
    check([(*ids(r),r["arm"]) for r in data] == [(*k,g) for k in tasks for g in ARMS], file)
    pools = {k:{family[i] for i in group if i not in excluded} for k,group in references(PREVIOUS).items()}
    for r in data:
        pair = ids(r)
        pool = pools["mixed" if r["arm"]=="tv" else r["arm"]]
        check(len(pool-{family[i] for i in pair}) == int(r["refs"]), pair)
        s = spans(r["intervals"])
        lens = [y-x for c,x,y in s]
        check(int(r["sites"]) >= int(r["bins"]) > 0 and all(x >= 8 for x in lens), pair)
        check(s == sorted(s) and all(1 <= c <= 22 for c,_,_ in s), pair)
        check(sum(lens) == float(r["total8"]) and max(lens,default=0.) == float(r["longest"]) and
              sum(v for v in lens if v>=12) == float(r["total12"]) and
              sum(v>=12 for v in lens) == int(r["n12"]), pair)
    return data


def diagnostic(file, targets, observed):
    data = rows(OUT/file)
    check(len(data) == len(targets)*4 and {(*ids(r),r["arm"]) for r in data}
          == {(*k,g) for k in targets for g in ARMS}, file)
    for r in data:
        k = ids(r)
        c, x, y = targets[k]
        check((int(r["chrom"]),float(r["start"]),float(r["end"])) == (c,x,y), k)
        check(int(r["first_sites"])+int(r["second_sites"]) == int(r["total_sites"]) and
              abs(float(r["first_loglr"])+float(r["second_loglr"])-float(r["total_loglr"])) < 2e-6, k)
        check(0 <= int(r["empty_bins"]) < 2*(y-x), k)
        if "intervals" in r and (*k,r["arm"]) in observed:
            check(spans(r["intervals"]) == observed[*k,r["arm"]], k)
    return data


def audit(tmp, args):
    inputs(tmp, args)
    pairs, controls, links, family, meta = roster(HISTORY, PREVIOUS)
    direct(pairs, controls)
    family["I4529.AG"] = family["I4529.SG"]
    check({r["id"] for r in rows(OUT/"people.tsv")} == set(links)|{"I4529.AG"}, "Source register")
    same(tmp, "references.tsv", (dict(pool=k,id=i,region=meta[i]["region"],family=family[i])
                                 for k,v in references(PREVIOUS).items() for i in v))
    orig = scan("short.tsv", [*pairs,*controls], family)
    capture = scan("cedit.tsv", [(b,x) for b,a in pairs if a=="I4529.SG"
                                  for x in ("I4529.SG","I4529.AG")], family)
    check([r for r in capture if r["id2"]=="I4529.SG"] == [r for r in orig if r["id2"]=="I4529.SG"],
          "Cedit replay")
    check(not any(spans(r["intervals"]) for r in capture if r["id2"]=="I4529.AG" and r["arm"]=="mixed"),
          "Capture primary")
    qc = rows(OUT/"cedit_quality.tsv")
    check(len(qc) == 3 and all(.45 <= float(r["gc"]) < .55 for r in qc), "Composition")
    ok = [k for k in [*pairs,*controls] if EXCLUDE.isdisjoint(k)]
    other = scan("restricted.tsv", ok, family, EXCLUDE)
    seen, alt = calls(orig), calls(other)
    retained = [r for r in rows(PREVIOUS/"intervals.tsv") if r["east"] in links]
    check(len(retained) == 74, "All primary western intervals at the selected people")
    for r in retained:
        interval = [(int(r["chrom"]),float(r["start"]),float(r["end"]))]
        check(not any(overlap(interval,seen[*pair,g]) for pair in pairs if r["east"] in pair
                      for g in ARMS), "Overlap outside retained western positions")
    check(len({k for k in ok if seen[*k,"mixed"] and alt[*k,"mixed"] and k not in controls}) == 11,
          "Restricted calls")
    for k in ok:
        check(measurement([seen[*k,g] for g in ARMS])[2] == measurement([alt[*k,g] for g in ARMS])[2], k)
    required = {key(e,w) for e in links for w,_ in links[e]} | {key(*k) for k in controls}
    old = [r for name in ("short","short_checks") for r in rows(PREVIOUS/(name+".tsv")) if key(*ids(r)) in required]
    save(tmp/"old.tsv",old)
    check(len(old)==177 and sha(tmp/"old.tsv")==rows(OUT/"replay.tsv")[0]["forward"], "Original calls")
    fixed = diagnostic("windows.tsv", windows(pairs,links), seen)
    check(all(float(r["total_loglr"])<0 for r in fixed), "Chromosome 10")
    focus_rows = diagnostic("focus.tsv", focus(pairs,orig), seen)
    diagonal = [ids(r) for r in focus_rows if r["arm"]=="mixed" and overlap([CHR18], spans(r["intervals"]))]
    x,y,a,b = FOUR
    check(diagonal == [(x,y),(x,a),(y,b)], "Chromosome 18 pattern")
    hvar, = [r for r in rows(HISTORY/"wide/pairs.tsv") if ids(r)==(x,y)]
    check(abs(overlap([CHR18],spans(hvar["baseline"]))-17.78)<1e-7, "Earlier Hvar segment")
    diagnostic("cedit_windows.tsv", {("I2525.AG",i):(3,172.5,183.) for i in ("I4529.SG","I4529.AG")}, seen)
    exchange = {r["selected"]:r["comparison"] for r in rows(OUT/"matches.tsv")}
    check(set(exchange)==set(links) and len({family[i] for i in exchange.values()})==49 and
          {family[i] for i in links}.isdisjoint(family[i] for i in exchange.values()), "Comparison families")
    check(all((meta[i]["region"], meta[i]["assay"]) == (meta[j]["region"], meta[j]["assay"])
              for i,j in exchange.items()), "Region and assay")
    same(tmp, "matches.tsv", matches(exchange, family, meta))
    groups = blocks(pairs,exchange)
    extra = [k for g in GROUPS[1:] for k in groups[g]]
    eligibility(HISTORY,extra)
    combined = calls(orig+scan("comparison.tsv",extra,family))
    for name, group in groups.items():
        totals = [sum(v) for v in zip(*(measurement([combined[*k,g] for g in ARMS]) for k in group))]
        check(totals == [int(r[name]) for r in rows(OUT/"context.tsv")], name)
    if args.exchanges:
        check(assign(links, family, meta)==exchange, "Assignment")
        same(tmp, "context.tsv", counts(pairs, family, groups, combined))
    summary = tables()
    for name, table in summary.items():
        same(tmp, name+".tsv", table)
    check(len(summary["western"])==859 and len(summary["shared"])==9 and
          len({r["west"] for r in summary["shared"]})==5, "Positions")
    check(Counter((r["previous_late"],r["background"]) for r in summary["pairs"]) ==
          {(1,1):1,(1,0):23,(0,1):2,(0,0):364}, "Past comparison sets")
    check(all(r["balkan_chrom"]!=r["anatolian_chrom"] and r["any_arm"]==0
              for r in summary["shared"]), "Common western people")
    check([list(r.values())[1:] for r in summary["summary"]] ==
          [[390,29,13,14,1,10,14,4,3,1,0,0,0], [370,27,13,14,1,8,13,4,3,1,0,0,0]], "Totals")
    print("Verified 390 pairs, 859 comparisons with western positions, 5 controls and 1,170 matched pairs.")
    print("Checked 39 Cedit repeats, the 370-pair sensitivity analysis and all replay digests.")
    print("Regenerated", ", ".join(k for k,v in vars(args).items() if v) or "compact results only")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--method", type=Path)
    ap.add_argument("--exchanges", action="store_true")
    ap.add_argument("--sources", type=Path, nargs=4, metavar=("ANNO","ARC","BALKANS","EXTRA"))
    with TemporaryDirectory() as directory:
        audit(Path(directory), ap.parse_args())
