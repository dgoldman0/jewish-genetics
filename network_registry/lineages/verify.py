"""Rebuild the registry offline and check the public sources and optional merge replay."""
import argparse
from collections import Counter
from pathlib import Path
import subprocess

from build import BOY, MOTHER, GIRL, MAN, WOMAN, EXTRACT, INPUTS, TABLES, make
from sources import (current, original, ROOT, BASE, OUT, FAMILY, AADR, TARREGA, digest, extract, keyed, objects,
                     read, require)

BUNDLE = "4d671735c3ad993b6e50766eb6b0652e628f5d9c395d71383c3e9adf9f263813"


def check_files():
    rebuilt = make()
    for name, data in rebuilt.items():
        require((OUT / name).read_bytes() == data, name)
    files = set(rebuilt) | {"annotations.tsv", "preview.jsonl", "preview_counts.tsv"}
    sums = "".join(f"{digest((OUT/name).read_bytes())}  {name}\n" for name in sorted(files))
    require(digest(sums.encode()) == BUNDLE, "Registry digest")
    require(len(set(TABLES.values())) == len(TABLES), "Duplicate destinations")
    require(all("work/" not in r["path"] and r["path"].endswith(".tsv") and
                (ROOT/current(r["path"])).parent == OUT for r in read(OUT/"sources.tsv")), "Handoff paths")


def check_observations():
    archive = keyed(read(OUT/"annotations.tsv"), "genetic_id")
    calls = objects((OUT/"lineages.jsonl").read_bytes())[1:]
    index = keyed(calls, "person", "system")
    require(len(keyed(calls,"source_sha256","id")) == len(index) == 578, "Observation keys")
    require({w for w,s in index if s == "mt"} == archive.keys() and
            {w for w,s in index if s == "Y"} == {w for w,r in archive.items() if r["sex"] == "M"},
            "Sex or membership")
    require({w for w,r in archive.items() if r["input_id"] != AADR} == TARREGA, "Sources")
    require(sum(r["sex"] == "U" and r["y"] != "n/a (sex unknown)" for r in archive.values()) == 16,
            "Unknown sex")
    for (w,s), c in index.items():
        r = archive[w]
        flagged = (r["warnings"] not in ("..","NA") or (s == "Y" and r["y_manual"] != ".."))
        v = r[s.lower()]
        require(bool(c["flags"]) == flagged and c["id"] == w+"/"+s and
                c["branch"] == (None if v in ("..","n/a (<2x)") else v) and
                c["support"] == ("reported" if c["branch"] else "uncertain"), w)
    require([index[w,"Y"]["branch"] for w in (BOY, MAN)] == ["R-FGC14608","R-Y19847"]
            and all(index[w,"Y"]["flags"] for w in (BOY, MAN)), "Y flags")
    require(all(index[w,"mt"]["branch"] == "U1b1" for w in (BOY,MOTHER,GIRL)) and
            sum(bool(index[w,"mt"]["flags"]) for w in (BOY,MOTHER,GIRL)) == 2, "Maternal family")
    require(index["ROQ4","Y"]["branch"] == "G-PH1944*(xG-Y286694,G-Y107250)", "Downstream exclusions")
    for b in read(OUT/"bindings.tsv"):
        data = (OUT/b["lineages"]).read_bytes()
        header, *rows = objects(data)
        require(rows == calls and header == dict(kind="lineages", schema=1, release=b["release"]) and
                digest(data) == b["lineage_sha256"] and
                digest((FAMILY/b["family"]).read_bytes()) == b["family_sha256"], "Evidence binding")


def check_contacts():
    rows = read(OUT/"connections.tsv")
    require(Counter(r["evidence"] for r in rows) == dict(recorded=42, parent_child=4, lead=3,
            screen_segment=8, time_review=1, measured_only=65), "Contact types")
    require([sum(int(r[k]) for r in rows) for k in ("main_contact","exploratory_contact",
            "main_segments","exploratory_segments")] == [118,122,139,144], "Original measurements")
    require(sum(int(r["replicated"]) for r in rows if r["genome"] == "1") == 18 and
            sum(int(r["genome"]) for r in rows) == 20, "Screen results")
    matching = [r for r in rows if "label_only" in (r["mt"],r["Y"])]
    require(len(matching) == 12 and sum(r["family"] != "none" for r in matching) == 9,
            "Label matches among contacts")
    pairs = keyed(rows,"a","b")
    for a,b in ((MOTHER,BOY),(MOTHER,GIRL)):
        require(pairs[a,b]["parent"] == MOTHER, "Maternal direction")
    require(pairs[BOY,GIRL]["family"] == "1.0d siblings", "Siblings")
    require(pairs["I13869.AG","I14904.AG"]["parent"] == "I14904.AG", "Paternal direction")
    require(pairs[WOMAN,"I14741.AG.TW"]["mt"] == "label_only", "Grave 45 comparison")
    reviews = read(OUT/"erfurt_reviews.tsv")
    require([(r["check"],r["audit"]) for r in reviews] ==
            [("pass","pass")]*3 + [("fail","pass"),("fail","fail")], "Interval checks")
    for r in reviews:
        pair = tuple(sorted((r["a"],r["b"])))
        require((pair in pairs) == (r["status"] == "measured"), "Review became a contact")
    overlap = read(OUT/"erfurt_overlap.tsv")
    require(all(r["continuous"] == "0" for r in overlap) and
            [r["opposed"] for r in overlap] == ["26","7","17","6"], "Overlap")


def check_preview():
    header,*sources = objects((OUT/"preview.jsonl").read_bytes())
    mapped = keyed(sources,"network")
    require(set(mapped) == {"jewish","pacific","lake_sevan","mediterranean","middle_east"} and
            all(r["target_release"] == header["release"] for r in sources), "Five sources")
    ids = {r["id"] for r in read(FAMILY/"people.tsv")}
    jewish = mapped["jewish"]
    require(jewish["people"] == {w:w for w in ids} and jewish["source_release"] ==
            read(OUT/"bindings.tsv")[0]["release"], "Jewish mapping")
    owners = Counter(w for r in sources for w in r["people"].values())
    require(len(owners) == 763 and {w for w,n in owners.items() if n>1} ==
            {"I21116.AG","I26709.AG","I26753.AG","QED-7.SG","VEN015.AG"}, "Shared people")
    rows = keyed(read(OUT/"preview_counts.tsv"),"panel")
    require([int(rows["combined"][k]) for k in ("any_reported","any_unflagged","held_pairs",
            "distinct_records","exports")] == [719,606,1,1158,1165], "Combined inventory")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sources", action="store_true", help="check pinned Jewish Git inputs")
    parser.add_argument("--annotation", type=Path)
    parser.add_argument("--supplement", type=Path)
    args = parser.parse_args()
    require(bool(args.annotation) == bool(args.supplement), "Supply both public sources")
    if args.annotation:
        require(digest(extract(args.annotation,args.supplement)) == EXTRACT, "Public source extract")
        print("Reproduced the archive and publication extract.")
    if args.sources:
        for p in INPUTS:
            ref = BASE + ":" + original(p.relative_to(ROOT))
            require(subprocess.check_output(["git","-C",ROOT,"show",ref]) == p.read_bytes(), ref)
        print("Verified",len(INPUTS),"pinned study inputs.")
    check_files()
    check_observations()
    check_contacts()
    check_preview()
    print("Verified 379 profiles, 578 lineage records, 118 main and 122 exploratory contacts, "
          "the Erfurt reviews and the five-source mapping.")
