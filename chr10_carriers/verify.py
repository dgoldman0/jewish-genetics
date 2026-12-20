"""Audit the compact study from the repository without access to the large genotype files."""
import argparse
from collections import Counter
from pathlib import Path
from statistics import median

import numpy as np

from matching import fingerprint, membership, neighbors
from registry import (EARLIER, EXTRA, H5_SHA, KNOWN, META, REV, ROOT, SNP, SURVEY,
                      TRIO, check, master, read, roster, sha)
from summarize import summaries

REPO = ROOT.parent


def files(out):
    digests = (ROOT / "CHECKSUMS.sha256").read_text().splitlines()
    names = set()
    for line in digests:
        digest, name = line.split()
        path = out / Path(name).name
        check(sha(path) == digest, path.name)
        names.add(path.name)
    check(len(names) == 15 and names == {p.name for p in out.glob("*.tsv")}, "result set")
    manifest = {r["input_id"]: r for r in read(out / "inputs.tsv")}
    check(len(manifest) == 29, "input set")
    for name in META + EXTRA:
        src = REPO / name
        check(manifest[name]["sha256"] == sha(src) and manifest[name]["revision"] == REV
              and int(manifest[name]["size_bytes"]) == src.stat().st_size, name)
    originals = {r["file"]: r for r in read(REPO / SURVEY / "inputs.tsv")}
    originals.update({r["input_id"]: r for r in read(REPO / SURVEY / "panels.tsv")})
    for name in ("all.npz", SNP, SNP[:-3]+"ind", "poland.xlsx"):
        check(manifest[name]["sha256"] == originals[name]["sha256"], name)
    check(manifest["ch10.h5"]["sha256"] == H5_SHA, "diploid file")


def partitions(x):
    for total, parts in (("all", ["ts", "tv"]), ("all", ["left", "right"]),
                         ("left", ["left_ts", "left_tv"]), ("right", ["right_ts", "right_tv"]),
                         ("all", ["q1", "q2", "q3", "q4"])):
        check(int(x["n_"+total]) == sum(int(x["n_"+k]) for k in parts), "marker partition")
        check(abs(float(x["ll_"+total])-sum(float(x["ll_"+k]) for k in parts)) < 5e-9, "score partition")
    check(int(x["agreements"]) <= int(x["n_all"]), "single observations")


def decisions(x):
    partitions(x)
    covered = int(x["n_all"]) >= 200 and int(x["n_tv"]) >= 40 and min(
        int(x["n_q"+q]) for q in "1234") >= 20
    ok = covered and int(x["peers"]) >= 30 and x["issues"] == "ok"
    ts = float(x["ll_ts"]) > 0 and float(x["s_ts"]) > float(x["top_ts"])
    whole = ts and all(float(x["ll_"+k]) > 0 for k in ("all", "left", "right", "tv"))
    for k, val in (("coverage", covered), ("eligible", ok), ("discovery", ok and ts),
                   ("whole", ok and whole)):
        check(str(int(val)) == x[k], k+" "+x["master_id"])
    for k in ("left", "right"):
        yes = (ok and float(x["ll_"+k+"_tv"]) > 0 and float(x["ll_"+k+"_ts"]) > 0 and
               float(x["s_"+k+"_ts"]) > float(x["top_"+k+"_ts"]))
        check(int(yes) == int(x[k+"_only_test"]), k)
    return whole


def full_screen(rows, people):
    check([x["master_id"] for x in rows] == [p["master_id"] for p in people], "survey order")
    roots = membership(REPO, len(rows))
    pools = neighbors(people, roots, np.array([int(x["n_all"]) for x in rows]),
                      np.array([x["coverage"] == "1" for x in rows]))
    eligible = np.array([x["eligible"] == "1" and x["group"] != "carrier" for x in rows])
    values = {k: np.array([float(r["s_"+k]) for r in rows]) for k in ("ts", "tv", "all")}
    sparse = set()
    for i, (x, p, peers) in enumerate(zip(rows, people, pools, strict=True)):
        key = p["master_id"]
        check(all(x[k] == p[k] for k in ("genetic_id", "group", "representative", "technology",
                                        "date_check", "issues")), key)
        signal = decisions(x)
        if signal and x["coverage"] == "0" and p["issues"] == "ok":
            sparse.add(key)
        check(len(peers) == int(x["peers"]) and fingerprint(people, peers) == x["peer_sha256"], key)
        check(len({people[j]["family"] for j in peers} | {p["family"]}) == 1+len(peers), "family")
        check(eligible[peers].all() and all(people[j]["technology"] == p["technology"] for j in peers),
              "control selection")
        for k in ("ts", "left_ts", "right_ts"):
            check(float(x["top_"+k]) == max(float(rows[j]["s_"+k]) for j in peers), "control rank")
        if x["eligible"] == "1":
            for k, array in values.items():
                rank = 1 + int((array[eligible] >= array[i]).sum()) - int(eligible[i])
                check(rank == int(x["rank_"+k]) and
                      int(x["peer_rank_"+k]) == 1+(array[peers] >= array[i]).sum(), "rank "+key)
    check(sparse == {"I12030", "PCA0210", "VEN021"}, "coverage diagnostic")
    sub = [r for r in rows if r["group"] == "additional"]
    check(len(sub) == 1995 and len({r["representative"] for r in sub}) == 1987, "additional")
    check(Counter(r["issues"] for r in sub) == {"ok": 1960, "alias": 8, "file": 6, "damage": 21},
          "identity and quality")
    check(sum(eligible) == 1693 and sum(r["eligible"] == "1" for r in sub) == 1649, "assessable")
    check(sum(r["discovery"] == "1" for r in sub) == 3 and sum(r["status"] == "partial" for r in sub) == 6
          and not any(r["whole"] == "1" for r in rows if r["group"] != "carrier"), "decisions")


def reconstruction(table):
    prior = {r["genetic_id"]: r for r in read(REPO / EARLIER)}
    audit = table("diploid")
    check(len(audit) == 32 and len({master(r["target"]) for r in audit}) == 31, "earlier samples")
    for row in audit:
        previous = prior[row["target"]]
        check((row["n"], row["incompatible"]) == (previous["n_gp99_pinned"], previous["n_incomp_hstar"])
              and int(row["concordant"])/int(row["homozygous"]) > .997, "diploid replay")
    templates = table("templates")
    check([int(r["fixed"]) for r in templates] == [3598, 3591, 3717, 3740, 2987], "reconstruction")
    check(all(r["measured"] == "1" and r["joint"] == r["recurring"] == "0"
              for r in table("prior_pairs")) and len(table("prior_pairs")) == 3, "pair evidence")
    for r, name, tmp in zip(table("withheld"), TRIO, templates[:3], strict=True):
        check(r["target"] == name and set(r["trainers"].split(",")) == set(TRIO)-{name}
              and r["trainers"] == tmp["trainers"] and r["master_id"] == master(name), "holdout")
        check(decisions(r) and r["rank_all"] == r["rank_ts"] == r["peer_rank_tv"] == "1"
              and r["incompatible"] == "0", "recognition")
        if name == "I14738.AG":
            check(r["genetic_id"] == "I14738.SG", "assay")
    check([int(x["projected"]) for x in table("extra_templates")] == [293, 289, 301, 297],
          "additional positions")


def secondary(table, out):
    for name, result in summaries(out, REPO).items():
        check(table(name) == [{k: str(v) for k, v in r.items()} for r in result], name)
    insert = table("insertions")
    check(len(insert) == 1987 and sum(int(x["eligible"]) for x in insert) == 1649
          and sum(int(x["recoveries"]) for x in insert) == 32319, "inserted copies")
    for r in insert:
        check(0 <= int(r["recoveries"]) <= int(r["transition_passes"]) <= 20*int(r["eligible"]),
              "simulation order")
    check([int(r["recovered"]) for r in table("recovery") if r["test"] == "withheld"]
          == [247, 281, 299, 300], "thinning")
    ref = table("reference")
    check(len(ref) == 100 and sum(int(r["whole"]) > 0 for r in ref) == 48 and
          median(int(r["either"]) for r in ref) == 9 and sum(int(r["either"]) >= 6 for r in ref) == 91
          and sum(int(r["low_signal"]) >= 3 for r in ref) == 90, "reference series")
    review = table("review")
    check({x["person"] for x in review} == KNOWN | {r["master_id"] for r in table("context")},
          "review coverage")
    check(Counter(r["group"] for r in review) == dict(withheld=3, left=4, right=2, near=3,
                                                       transition=3, alias=1, sparse=3), "review groups")
    check(all(float(r["extra_ll"]) < 0 for r in review if r["group"] == "transition") and
          all(float(r["extra_tv_ll"]) < 0 for r in review if r["group"] in ("left", "right")),
          "secondary marker directions")


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("directory", type=Path, nargs="?", default=ROOT / "outputs")
    out = ap.parse_args().directory

    def table(name):
        return read(out / (name + ".tsv"))

    files(out)
    reconstruction(table)
    full_screen(table("screen"), roster(REPO))
    secondary(table, out)
    print("Verified 15 tables, 32 diploid comparisons, three held-out ranks, 2,042 survey records,")
    print("1,649 eligible additional people, no whole match, six half leads and 100 reference searches.")


if __name__ == "__main__":
    main()
