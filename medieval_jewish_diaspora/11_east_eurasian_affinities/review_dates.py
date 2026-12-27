"""Extract public date evidence for the people entering any qualifying main comparison."""
import argparse
from collections import defaultdict
from pathlib import Path

from common import REGISTRY, ROSTER, digest, read, require, write
from frames import comparisons, date_checks


def review(release, tables, out):
    metadata = "context/merged/historical_profiles.tsv"
    require(digest(release / metadata) == REGISTRY[metadata], "Changed historical profiles")
    require(digest(tables / "roster.tsv") == ROSTER, "Changed study roster")
    source = {r["genetic_id"]: r for r in read(release / metadata)}
    rows = read(tables / "roster.tsv")
    restricted = {r["genetic_id"] for r in read(tables / "guarded.tsv")}
    sparse = {r["genetic_id"] for r in read(tables / "low_coverage.tsv")}
    for r in rows:
        r["guard"] = str(int(r["genetic_id"] in restricted))
        r["low_cov"] = str(int(r["genetic_id"] in sparse))
    frames = list(comparisons(rows))
    main, narrow = defaultdict(list), defaultdict(list)
    for record, (cell, x, y) in zip(read(tables / "contrasts.tsv"), frames, strict=True):
        if (cell["kind"] in {"primary", "sensitivity"} and cell["assay"] == "capture"
                and cell["markers"] == "transversions" and record["status"] == "sufficient_coverage"):
            for i in x + y:
                main[i].append("/".join(cell[k] for k in ("a", "b", "era")))
    for record, (cell, x, y) in zip(read(tables / "date_checks.tsv"), date_checks(rows, frames), strict=True):
        if record["status"] == "sufficient_coverage":
            for i in x + y:
                narrow[i].append(f"{cell['a']}/{cell['b']}/{cell['bin_start_ce']}")
    result = []
    for i in sorted(main):
        row = rows[i]
        ref = source[row["genetic_id"]]
        require(row["override"] == "0" and row["master_id"] == ref["master_id"]
                and float(row["mean_ce"]) == float(ref["mean_ce"]), "Reconcile revised burial date")
        require(ref["doi"] and ref["date_raw"] and ref["date_method"], "Missing source metadata")
        result.append(dict(genetic_id=row["genetic_id"], region=row["region"],
                           subregion=row["subregion"], aadr_group=ref["aadr_group"],
                           site=row["site"], main_comparisons=",".join(main[i]),
                           shared_bins=",".join(narrow[i]) or "none",
                           mean_ce=row["mean_ce"], date_span=row["date_span"],
                           direct_c14=row["direct_c14"],
                           warning=int("WARNING" in ref["date_method"].upper()),
                           date_raw=ref["date_raw"], date_method=ref["date_method"],
                           publication=ref["publication"], doi=ref["doi"]))
    write(out / "date_review.tsv", result)
    print(f"Selected {len(result)} unique records for date review, "
          f"including {sum(r['warning'] for r in result)} archive warnings.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("release", "tables", "out"):
        parser.add_argument("--" + name, type=Path, required=True)
    args = parser.parse_args()
    review(args.release, args.tables, args.out)
