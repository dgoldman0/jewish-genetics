"""Trace the original observations and pin the public inputs for the chromosome 3 audit."""
from pathlib import Path
import csv
import hashlib

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
OUT = HERE / "outputs"
A, B = "I14741.AG.TW", "QED-7.SG"
SPANS = {"core": (61, 69), "W0147": (57, 69), "W0148": (61, 73)}
ARMS = ("mixed", "tv", "regional", "extra_mixed", "extra_regional")
RUNS = 8192
BASE = "c6c98e61573c994ef32a46864ffa9e2212659e7d"
PLAN = "7b803ca4fb0a085818876c2068c8a9c86e71aec8"
REUSE = "4dc016f0d116cc95c914fa2d829d96bd4abb2b47"
OLD = "eastern_mediterranean/04_erfurt_connections/"
START = "modern_placement/08_single_seed/outputs/"
QUALITY = "modern_placement/04_backward/"
SURVEY = "diaspora_survey/outputs/"
EAST = "eastern_mediterranean/"
SNP = "v66.p1_2M_compatibility.aadr.patch.PUB.snp"
SOURCES = {
    START: ["review.tsv", "anchor_paths.tsv", "entries.tsv", "inputs.tsv"],
    QUALITY: ["history.py", "prepare.py", "extend.py", "outputs/quality.tsv"],
    SURVEY: ["inputs.tsv", "people.tsv", "status.tsv", "alignment.tsv"],
    OLD: ["short.py", "diagnostics.py", "outputs/inputs.tsv", "outputs/short.tsv",
          "outputs/short_checks.tsv", "outputs/short_references.tsv", "outputs/families.tsv",
          "outputs/backward.tsv", "outputs/direct/pairs.tsv", "outputs/intervals.tsv"],
    "medieval_jewish_kinship/outputs/": ["stage2_jewish_vs_historical_hits.tsv"],
    EAST + "07_erfurt_zeytinliada/outputs/": ["burials.tsv", "inputs.tsv"],
    EAST + "14_independent_search/outputs/": ["first.tsv", "lebanon.tsv", "inputs.tsv"],
}


def check(ok, detail):
    if not ok:
        raise ValueError(detail)


def rows(path):
    with (ROOT / path).open(encoding="utf-8", newline="") as fp:
        return list(csv.DictReader(fp, delimiter="\t"))


def write(path, data):
    path.parent.mkdir(parents=True, exist_ok=True)
    data = list(data)
    with path.open("w", encoding="utf-8", newline="") as fp:
        stream = csv.DictWriter(fp, fieldnames=list(data[0]), delimiter="\t", lineterminator="\n")
        stream.writeheader()
        stream.writerows(data)


def digest(p):
    with p.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def manifest():
    for prefix, files in SOURCES.items():
        for name in files:
            path = ROOT / prefix / name
            yield dict(scope="repo", source="jewish-genetics", version=BASE,
                       file=prefix+name, size_bytes=path.stat().st_size, sha256=digest(path))
    for name, version in (("DESIGN.md", PLAN), ("REUSE.md", REUSE)):
        plan = HERE / name
        yield dict(scope="repo", source="jewish-genetics", version=version, file=plan.relative_to(ROOT),
                   size_bytes=plan.stat().st_size, sha256=digest(plan))
    for r in rows(OLD + "outputs/inputs.tsv"):
        name = Path(r["file"]).name
        if name in ("pedigree.cpp", "pedigree_model.py", "panel.npz", "pilot.snp"):
            yield dict(scope="method" if name.startswith("pedigree") else "wide",
                       source=r["source"], version=r["revision"], file=name,
                       size_bytes=r["size_bytes"], sha256=r["sha256"])
    s, = (r for r in rows(SURVEY+"inputs.tsv") if r["file"] == SNP)
    yield dict(scope="archive", source=s["accession"], version=s["revision"], file=SNP,
               size_bytes=s["size_bytes"], sha256=s["sha256"])
    r, = rows(SURVEY+"alignment.tsv")
    yield dict(scope="survey", source="AADR v66.p1 GRCh37 and PRJEB107193", version=BASE,
               file="all.npz", size_bytes=634995648, sha256=r["matrix_sha256"])
    for name, size, sha in [
            ("both_arrays.npy", 2047624, "c39100003c4d47845871647faabb59decec1f6748157613de1ddbcc5b548374b"),
            ("map.npz", 14886742, "d1f2ca470e1fa02c2813e785143777dceb531a6e9acb7f7edfebd36ead4eb2a0")]:
        yield dict(scope="prepared", source="08_single_seed public grids, AADR v66.p1 GRCh37",
                   version=BASE, file=name, size_bytes=size, sha256=sha)


def pair(table, keys=("recent", "earlier")):
    return [r for r in rows(table) if {r[k] for k in keys} == {A, B}]


def trace():
    queue = pair(START + "review.tsv")
    prior = pair(OLD + "outputs/backward.tsv")
    paths = pair(START + "anchor_paths.tsv")
    starts = {r["seed"]: r for r in rows(START+"entries.tsv") if r["id"] == A}
    people = {r["id"]: r for r in rows(QUALITY + "outputs/quality.tsv") if r["exclude"] == "none"}
    by = ("period", "country", "assay", "coverage")
    peers = sorted(i for i, r in people.items() if all(r[k] == people[A][k] for k in by))
    check(peers == [A, "I14852.AG.TW"], peers)
    check(len(queue) == len(prior) == 2 and len({r["region"] for r in queue}) == 1, queue)
    check(len(paths) == 4 and {r["seed"] for r in paths} == set(sum(
        [r["seeds"].split(",") for r in queue], [])), "Modern starts")
    observed = set()
    for q in queue:
        key = q["window"]
        old, = [r for r in prior if r["window"] == key]
        check(q["chrom"] == "3" and (int(q["start_cm"]), int(q["end_cm"])) == SPANS[key], key)
        check(q["review"] == "pending" and q["status"] == "few_peers", q)
        check(all(old[k] == q[k] for k in ("chrom", "starts", "n", "tv", "start_cm", "end_cm")), old)
        check(all(float(old[k]) == 0 for k in ("read_follow_up", "direct_joint", "primary_cm",
                                                "tv_cm", "alternative_cm", "any_primary_elsewhere")), old)
        seeds = q["seeds"].split(",")
        for s in seeds:
            p, = [x for x in paths if x["seed"] == s]
            check(all(p[k] == q[k] for k in ("n", "tv", "z", "ztv", "usable", "as_strong"))
                  and starts[s]["window"] == key and p["tail"] == "NA", s)
        ids = {starts[s][k] for s in seeds for k in ("a", "b")}
        observed.update(ids)
        yield dict(window=key, start_cm=q["start_cm"], end_cm=q["end_cm"],
                   modern_pairs=len(seeds), modern_people=len(ids), historical_pool=",".join(peers),
                   other_usable=int(q["usable"])-1, other_as_strong=int(q["as_strong"])-1,
                   original=q["n"], transversions=q["tv"], z=q["z"], z_tv=q["ztv"],
                   read_follow_up=old["read_follow_up"], decision=q["review"])
    check(len(observed) == 6, "Distinct modern participants")
    direct, = pair(OLD+"outputs/direct/pairs.tsv", ("id1", "id2"))
    check(direct["trigger"] == direct["joint"] == "0" and direct["evidence"] == "asymmetric", direct)
    other, = [r for r in rows(OLD+"outputs/intervals.tsv")
              if r["west"] == "I14740.SG" and r["east"] == B]
    check(other["chrom"] == "19" and other["cm"] == "15.0"
          and other["tv_cm"] == other["alternative_cm"] == "0.0", other)
    early, = [r for r in rows("medieval_jewish_kinship/outputs/stage2_jewish_vs_historical_hits.tsv")
              if r["jewish_id"] == "ROQ3" and r["hist_id"] == B]
    check(early["trigger"] == "ZALL4_ZTV2", early)
    roster = rows(SURVEY+"people.tsv")
    lookup = [r["genetic_id"] for r in roster]
    i, j = sorted((lookup.index(A), lookup.index(B)))
    status = rows(SURVEY+"status.tsv")[i]
    check(status["a"] == roster[i]["master_id"] and status["later"][j-i-1] == "s", "Survey status")
    check(all(roster[k]["release"] == "Pass" and roster[k]["build"] == "GRCh37"
              and roster[k]["damage"] == "0" for k in (i, j)), "Quality")
    er, = [r for r in rows(EAST+"07_erfurt_zeytinliada/outputs/burials.tsv") if r["id"] == A]
    le, = [r for r in rows(EAST+"14_independent_search/outputs/lebanon.tsv") if r["id"] == B]
    check(er["assay"] == "1240k,Twist1.4M" and er["radiocarbon"] == "1285-1389 calCE"
          and er["mt"] == "[0.973,0.989]" and er["damage"] == "0.064", er)
    check(le["paper_cal_ce"] == "237-389" and le["mt_contamination_pct"] == "0-2"
          and people[B]["assay"] == "Shotgun" and people[B]["review"] == "mt_unknown,damage_unknown", le)
    check({r["start"] for r in rows(EAST+"14_independent_search/outputs/first.tsv")
           if r["original"] == "1" and r["other"] == B} == {"VEN015.AG", "I14844.AG"}, "First choices")


if __name__ == "__main__":
    write(OUT / "inputs.tsv", manifest())
    write(OUT / "proposals.tsv", trace())
