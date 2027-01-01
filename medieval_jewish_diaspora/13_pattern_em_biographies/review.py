"""Recount the archived Study 13 rows. Optionally audit the public panel roles.

The row review uses only exported counts and frequencies. The metadata check
does not open a genotype matrix, fit a model or rescore any individual.
"""
import argparse
from collections import Counter
import csv
from decimal import Decimal
import gzip
from hashlib import sha256
import io
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parent
OUT = ROOT / "outputs"
REVIEW = ROOT / "review/biographies.tsv"
STORE = "91f503e7c065c42034514d6a3eda50969a461399954da146eb641d9b5f7dca41"
BUNDLE = "8baa81f0ea69c0d42334b4ea3313f770f698499d59fae51043329f8eec9d2c33"
BEFORE = "PreRoman_lt_100BCE"
TOTALS = {  # exported, with qualifying people
    "AFRO_MAGHREB": (23, 7),
    "SSA_WCS_SPEC": (14, 9),
    "SSA_NON_MAGHREB_BROAD": (15, 10),
    "LEVANT_BA_IA_SPEC": (1, 1),
}


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def checked(path, digest):
    require(sha256(path.read_bytes()).hexdigest() == digest, f"Input changed: {path.name}")
    return path


def rows(path, digest):
    with checked(path, digest).open(encoding="utf8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def eligibility(people, frequency):
    """people is mj43_p50, the count already at or above 0.50, not a frequency."""
    require(0 <= people <= 43, "Impossible primary count")
    require(frequency.is_finite() and 0 <= frequency <= 1, "Invalid fitted frequency")
    if people:
        return "primary"
    if frequency >= Decimal("0.015"):
        return "frequency_only"
    return "outside_export_rule"


def biographies():
    source = rows(OUT / "exp2a_jewish_pattern_biographies.tsv",
                  "a807fc0cd6ff653fab3f2a9e4415f5a8e76d2926c9630fb31aeb94c8150dfff7")
    result = io.StringIO()
    writer = csv.writer(result, delimiter="\t", lineterminator="\n")
    writer.writerow(("corridor", "hap_id", "mj43_p50", "mj43_pi_em", "eligibility",
                     "eur_arrival_horizon", "earliest_eur_id", "earliest_eur_ce"))
    keys, qualifying = set(), set()
    for r in source:
        key = r["corridor"], r["hap_id"]
        require(key not in keys and key[0] in TOTALS, f"Unexpected or repeated row {key}")
        keys.add(key)
        track = eligibility(int(r["mj43_p50"]), Decimal(r["mj43_pi_em"]))
        require(track != "outside_export_rule", f"Unexpected export {key}")
        if track == "primary":
            qualifying.add(key)
            require(r["eur_arrival_horizon"] == BEFORE and float(r["earliest_eur_ce"]) < -100,
                    f"Check comparison time for {key}")
        writer.writerow((*key, r["mj43_p50"], r["mj43_pi_em"], track,
                         r["eur_arrival_horizon"], r["earliest_eur_id"], r["earliest_eur_ce"]))
    for group, expected in TOTALS.items():
        counts = tuple(sum(c == group for c, _ in group_rows) for group_rows in (keys, qualifying))
        require(counts == expected, f"Row totals differ for {group}")
    distinct = tuple(len({label for _, label in subset}) for subset in (keys, qualifying))
    require(distinct == (39, 18), "Distinct label counts changed")
    return result.getvalue().encode("utf8")


def profiles():
    return rows(OUT / "exp1a_individual_em_profile.tsv",
                "5d1aa1a1acabcc9d9b552ac8eae19547cd3ce1ce8066d28e93db85f6693fee0c")


def verify_review():
    require(biographies() == REVIEW.read_bytes(), "Carrier review differs from archived inputs")
    primary = [r for r in profiles() if r["tier"] == "primary"]
    counts = Counter((r["site"], r["assay"]) for r in primary)
    require(counts == {("Erfurt", "AG"): 21, ("Erfurt", "TW"): 4, ("Erfurt", "SG"): 3,
                       ("Norwich", "SG"): 4, ("Tarrega", "TW_WGS"): 11}, "Assay groups differ")
    runs = rows(ROOT / "review/PRJEB107193.tsv",
                "f3a8717b10c7b333dd5a73ff91e2ced40ba462333b6a1c73a78f0e0f833c4447")
    for r in primary:
        if r["site"] == "Tarrega":
            expected = ["WGS"] if r["master_id"] == "ROQ15" else ["Targeted-Capture", "WGS"]
            actual = sorted(x["library_strategy"] for x in runs if x["sample_alias"] == r["master_id"])
            require(expected == actual, f"Review ENA strategies for {r['master_id']}")
    capture = [r for r in primary if r["assay"] in {"AG", "TW"}]
    groups = {"Medieval_Jewish_All43": primary, "Erfurt_AG_TW_25": capture,
              "Medieval_Jewish_AG_TW_36": [r for r in primary if r["assay"] != "SG"]}
    markers = rows(OUT / "exp1b_allrare_control.tsv",
                   "4a5ff9f3f7be6dae21a8673c1311093e790cf505c65c9b8956d6ea5279d07532")
    recovery = rows(OUT / "exp1a_em_vs_binary_recovery.tsv",
                    "4f644880974f6e161b5ee577a0e15d43ea81e604bb7aafc3940ba552ad0888cf")
    for cohort, expected in {
        "Medieval_Jewish_All43": (245, 39716, 10, 3, 9),
        "Erfurt_AG_TW_25": (149, 23456, 6, 2, 5),
        "Medieval_Jewish_AG_TW_36": (197, 29746, 8, 2, 7),
        "Med_NW_EUR_Null": (330, 260459, 30, 12, 28),
    }.items():
        a, b = [next(r for r in data if r["corridor"] == "AFRO_MAGHREB" and r["cohort"] == cohort)
                for data in (markers, recovery)]
        actual = (Decimal(a["minor_hits"]), int(a["total_calls"]), int(b["p50_hits"]),
                  int(b["binary_hits"]), int(b["n_ind_any_p50"]))
        require(actual == expected and int(a["n_allrare_tvs"]) == 1741, f"Check {cohort}")
        if cohort in groups:
            group = groups[cohort]
            individual = [r["allrare_AFRO_MAGHREB_hits_calls"].split("/") for r in group]
            totals = tuple(sum(Decimal(pair[i]) for pair in individual) for i in (0, 1))
            hits = [int(r["AFRO_MAGHREB_p50"]) for r in group]
            require(totals == actual[:2] and sum(hits) == actual[2]
                    and sum(h > 0 for h in hits) == actual[4], f"Individual totals differ for {cohort}")
    print("Carrier review: 27/53 rows, 18/39 distinct labels, 7/23 AFRO_MAGHREB."
          " All qualifying rows have European comparisons before 100 BCE.")


def verify_roles(bundle, store):
    checked(ROOT / "run_pattern_em_biographies.py",
            "6e35fd713e24fbe14a304d8c9a1c71b8936aa9875d9b3bccde401a472e35ce01")
    manifest = json.loads(checked(store / "manifest.json", STORE).read_bytes())
    pins = manifest["metadata"]["local_population"]
    require(pins["merge_manifest.tsv"] == BUNDLE, "Catalog and panel binding differ")
    checked(bundle / "merge_manifest.tsv", BUNDLE)
    panel = rows(bundle / "panel.tsv", pins["panel.tsv"])
    entry = next(x for x in manifest["files"] if x["file"] == "person_registry.jsonl.gz")
    with gzip.open(checked(store / entry["file"], entry["sha256"]), "rt", encoding="utf8") as f:
        registry = {r["person_id"]: r for r in map(json.loads, f)}

    def roles(group):
        return Counter(registry[x]["split_role"] if x in registry else "absent" for x in group)

    def families(group):
        return {registry[x]["family_unit"] for x in group if x in registry}

    require(len(registry) == entry["rows"] and
            roles(registry) == manifest["census"]["people_by_role"], "Registry census differs")
    # Original runner lines 1582–1589, 1618–1622, 1658–1659 and 1703–1704.
    targets = profiles()
    primary = {r["master_id"] for r in targets if r["tier"] == "primary"}
    excluded = {r["master_id"] for r in targets} | {"SB606", "SB671"}
    nw = [r["master_id"] for r in panel if r["master_id"] not in excluded
          and "medieval_nw_europe" in {p.strip() for p in r["owning_panel"].split(",")}]
    require(len(primary) == 43 and len(excluded) == 50 and len(set(nw[:500])) == 500,
            "Unexpected panel membership")
    calibration, comparison = nw[:250], nw[250:500]
    require(roles(calibration) == dict(catalog=150, reference=44, fit=32, absent=24),
            "Calibration roles differ")
    require(roles(comparison) == dict(catalog=177, reference=46, fit=20, absent=7),
            "Comparison roles differ")
    require(families(comparison).isdisjoint(families(excluded | set(calibration))),
            "Shared registered family unit")
    ref = {x for x, r in registry.items() if r["split_role"] == "reference"}
    require(len(ref) == 2069 and ref & primary == ref & excluded == {"I14739", "I14846"},
            "Full marker reference changed")
    extra = {x for x in primary if x.startswith("ROQ")} - {r["master_id"] for r in panel}
    require(extra == {"ROQ1", "ROQ10", "ROQ11", "ROQ15"}, "Tàrrega supplement differs")
    print("Calibration", dict(sorted(roles(calibration).items())))
    print("Comparison", dict(sorted(roles(comparison).items())))
    print("No shared registered family units between comparison and calibration or exclusions.")
    print("Marker reference", len(ref), "after exclusions", len(ref - excluded),
          "primary overlap", sorted(ref & primary))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--emit", action="store_true", help="Write the recount to stdout only")
    parser.add_argument("--bundle", type=Path)
    parser.add_argument("--store", type=Path)
    args = parser.parse_args()
    if bool(args.bundle) != bool(args.store) or (args.emit and args.store):
        parser.error("Use --emit alone, or pass both --bundle and --store")
    if args.emit:
        sys.stdout.buffer.write(biographies())
    else:
        verify_review()
        if args.store:
            verify_roles(args.bundle, args.store)


if __name__ == "__main__":
    main()
