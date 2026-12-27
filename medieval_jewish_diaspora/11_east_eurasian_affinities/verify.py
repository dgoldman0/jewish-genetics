"""Audit the frozen study tables using the standard library and optional release metadata."""
import argparse
from collections import Counter
from pathlib import Path
from tempfile import TemporaryDirectory

from common import (BUNDLE, OUT, PREVIOUS, REGISTRY, ROSTER, SCRIPT, SOURCES,
                    WINDOWS, digest, earlier, read, require)
from frames import comparisons, date_checks, metadata_ok
from prepare import prepare
from review_dates import review

METADATA = ("roster", "flow", "groups", "sources")
TABLES = {*METADATA, "windows", "inputs", "guarded", "low_coverage",
          "availability", "contrasts", "date_checks", "date_review"}


def verify_sources(tables):
    checks = read(OUT / "checksums.tsv")
    require(len(checks) == len(TABLES) and {r["file"] for r in checks} ==
            {name + ".tsv" for name in TABLES}, "Checksum inventory")
    for item in checks:
        p = tables / item["file"]
        require(digest(p) == item["sha256"] and p.stat().st_size == int(item["bytes"]), p.name)
    for name, pin in (("roster", ROSTER), ("sources", SOURCES), ("windows", WINDOWS)):
        require(digest(tables / (name + ".tsv")) == pin, name)
    sources = read(tables / "sources.tsv")
    inputs = read(tables / "inputs.tsv")
    require(inputs[:len(sources)] == sources, "Metadata provenance")
    by_name = {r["file"]: r for r in inputs}
    require(len(by_name) == len(inputs) == 21, "Source count")
    for name, pin in {**REGISTRY, **BUNDLE}.items():
        require(by_name[name]["sha256"] == pin, name)
    for r in sources:
        if r["file"] not in REGISTRY:
            require(digest(PREVIOUS.parent / r["file"]) == r["sha256"], r["file"])
    require(digest(PREVIOUS / "run_af_audit.py") == SCRIPT, "Study 08 code")
    for name, ref in earlier().items():
        if name in {"erfurt_norwich_50_aut.npz", "roquetes_11_called.npz"}:
            require(name not in by_name, "Medieval genomes entered discovery")
            continue
        r = by_name[name]
        require((r["sha256"], r["bytes"], r["source"]) ==
                (ref["sha256"], ref["size_bytes"], ref["accession"]), name)


def verify_windows(tables):
    windows = read(tables / "windows.tsv")
    calls = read(tables / "availability.tsv")
    exported = read(PREVIOUS / "outputs/top_eas_loci_gh272.tsv")
    require(len(windows) == len(calls) == len({w["window"] for w in windows}) == 78, "Window count")
    require(len(exported) == 60, "Study 08 export")
    for i, (w, row) in enumerate(zip(windows, calls), 1):
        require(w["rank"] == row["rank"] == str(i) and w["window"] == row["window"] and
                w["chrom"] == row["chrom"] and w["gh_n_ge10"] == row["carriers"], f"Rank {i}")
        if i <= 60:
            old = exported[i - 1]
            require(all(w[k] == old[k] for k in list(old)[:12]), f"Modern summary {i}")
        require(int(w["gh_n_ge10"]) >= 2 or float(w["gh_max_llr"]) >= 18, f"Selection {i}")
        require(0 <= int(row["common_modern_tv"]) <= int(w["reserve_tv"]) <= int(w["reserve"])
                and int(row["common_modern_tv"]) <= int(row["common_modern"]) <= int(w["reserve"]),
                f"Reserved markers {i}")
    require(Counter(w["gh_n_ge10"] for w in windows) ==
            {"1": 34, "2": 36, "3": 6, "4": 1, "5": 1}, "Recurrence")
    require([sum(int(w[k]) for w in windows) for k in ("reserve", "reserve_tv")] == [13955, 2433],
            "Reserved marker totals")
    eligible = {r["rank"]: r for r in calls if int(r["common_modern_tv"]) >= 10}
    require(len(eligible) == 42 and len({r["chrom"] for r in eligible.values()}) == 19
            and all(int(r["carriers"]) >= 2 for r in eligible.values()), "Modern coverage")
    return eligible


def verify_roster(tables):
    rows = read(tables / "roster.tsv")
    ids = {r["genetic_id"] for r in rows}
    require(len(rows) == len(ids) == len({r["master_id"] for r in rows}) == 4948, "People")
    require(len({r["panel"] for r in rows}) == 16, "Panels")
    require(sum(int(r["people"]) for r in read(tables / "flow.tsv")) == 13955, "Eligibility flow")
    require(Counter(r["role"] for r in rows) == {"primary": 514, "comparison": 1241, "context": 3193},
            "Group roles")
    require(sum(int(r["aadr_dup"]) for r in rows) == 17, "AADR/C14 duplicate flags")
    require(sum(int(r["aadr_kin"]) for r in rows) == 80, "AADR <=2.5d kin pruning")
    require(all(int(r["date_span"]) >= 0 for r in rows), "Parsed date spans")
    require(all((r["subregion"] in {"Mongolia_East", "Mongolia_West"}) == (r["region"] == "Mongolia")
                for r in rows), "Mongolia geographic split")
    groups = read(tables / "groups.tsv")
    require(len(groups) == 18 and Counter(r["region"] for r in rows) ==
            {r["region"]: int(r["people"]) for r in groups}, "Regional inventory")
    guards = read(tables / "guarded.tsv")
    restricted = {r["genetic_id"] for r in guards}
    require(len(restricted) == len(guards) == 970 and restricted <= ids, "Transversion guards")
    sparse_rows = read(tables / "low_coverage.tsv")
    sparse = {r["genetic_id"] for r in sparse_rows}
    require(len(sparse) == len(sparse_rows) == 253 and sparse <= ids
            and all(0 <= int(r["called_autosomal"]) < 50_000 for r in sparse_rows), "Autosomal call floor")
    for r in rows:
        r["guard"] = str(int(r["genetic_id"] in restricted))
        r["low_cov"] = str(int(r["genetic_id"] in sparse))
    return rows


def verify_comparisons(tables, rows, eligible):
    contrasts = read(tables / "contrasts.tsv")
    counts, sens_counts, bin_counts = Counter(), Counter(), Counter()
    require(len(contrasts) == 384, "Comparison count")
    frames = list(comparisons(rows))
    dates = read(tables / "date_checks.tsv")
    require(len(dates) == 16, "Shared 500-year periods")
    for r, (design, x, y) in zip(contrasts + dates, frames + list(date_checks(rows, frames)), strict=True):
        require(all(r[k] == str(v) for k, v in design.items()), f"Comparison membership {design}")
        if r["kind"] != "date_check" and r["earliest"]:
            require(int(r["people_a"]) > 0 and int(r["people_b"]) > 0, "Empty side with non-empty overlap")
            require(float(r["earliest"]) <= float(r["latest"]), "Reversed retained overlap")
        if r["kind"] == "date_check":
            require(all(int(rows[i]["date_span"]) <= 500 for i in x + y), "Date span > 500 yr in narrow bin")
        ranks = [] if r["ranks"] == "none" else r["ranks"].split(",")
        require(ranks == sorted(set(ranks), key=int) and set(ranks) <= eligible.keys(), "Ranks")
        require(not ranks or metadata_ok(design), "Insufficient people or sites")
        if r["markers"] == "all":
            require(all(int(eligible[k]["common_modern"]) >= 50 for k in ranks), "All markers")
        n_chr = len({eligible[k]["chrom"] for k in ranks})
        require(int(r["windows"]) == len(ranks) and int(r["chromosomes"]) == n_chr, "Coverage")
        passed = len(ranks) >= 10 and n_chr >= 8
        require(r["status"] == ("sufficient_coverage" if passed else "insufficient_coverage"),
                "Status")
        if passed and r["kind"] in {"primary", "replication"}:
            counts[r["assay"], r["markers"]] += 1
        elif passed and r["kind"] == "sensitivity":
            sens_counts[r["assay"], r["markers"]] += 1
        elif passed and r["kind"] == "date_check":
            bin_counts[r["parent_kind"]] += 1
    require(counts == {("capture", "transversions"): 4, ("capture", "all"): 1}, "Primary feasibility")
    require(sens_counts == {("capture", "transversions"): 4, ("capture", "all"): 3}, "Sensitivity feasibility")
    require(bin_counts == {"primary": 2, "sensitivity": 5}, "Narrow bin feasibility")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--release", type=Path, help="Also reproduce selection from catalog metadata")
    parser.add_argument("--tables", type=Path, default=OUT, help="Check a fresh build against the pins")
    args = parser.parse_args()
    verify_sources(args.tables)
    eligible = verify_windows(args.tables)
    verify_comparisons(args.tables, verify_roster(args.tables), eligible)
    dates = read(args.tables / "date_review.tsv")
    require(len(dates) == len({r["genetic_id"] for r in dates}) == 199
            and len({r["doi"] for r in dates}) == 9, "Date review sources")
    require(sum(int(r["warning"]) for r in dates) == 49, "Date warnings")
    require(all(r["genetic_id"] not in {"IAG001.AG", "KUM001.AG", "FJ4779.AG", "XC1715.AG", "XJS4345.AG"}
                for r in dates), "Excluded duplicates or kin entered date review")
    target = [r for r in dates if "Baikal/Mongolia/-3000" in r["shared_bins"]]
    require(len(target) == 13 and all(r["direct_c14"] == "yes" and int(r["date_span"]) <= 500 for r in target)
            and Counter(r["region"] for r in target) == {"Baikal": 8, "Mongolia": 5}
            and Counter(r["region"] for r in target if r["warning"] == "1") == {"Baikal": 6},
            "Baikal and Mongolia dates")
    if args.release:
        with TemporaryDirectory() as directory:
            out = Path(directory)
            prepare(args.release, args.tables / "windows.tsv", out)
            review(args.release, args.tables, out)
            for name in (*METADATA, "date_review"):
                path = out / (name + ".tsv")
                require(digest(path) == digest(args.tables / path.name), path.name)
    print("Verified 12 tables, 78 windows, 4,948 people, 384 comparisons and 16 narrow date checks.")
    print("Four of 24 primary and 4 Mongolia_East sensitivity comparisons meet coverage. No affinity scores tested.")


if __name__ == "__main__":
    main()
