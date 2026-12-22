#!/usr/bin/env python3
"""Audit the saved Converso records without loading genotypes or rerunning a scan."""
import csv
import hashlib
import math
import re
from collections import Counter
from pathlib import Path

HERE = Path(__file__).resolve().parent
OUT = HERE / "outputs"
RETIRED = HERE / "retired"
KINSHIP = HERE.parent / "medieval_jewish_kinship/outputs/stage4g_top_med_sephardic_segments.tsv"
DIASPORA = HERE.parent / "medieval_tsarfat/02_diaspora_ibd_and_european_source/outputs/diaspora_ibd_top_tracts.tsv"
LATIN = {"CLM", "MXL", "PEL", "PUR"}
CONTROLS = {"CEU", "GBR", "FIN", "ACB", "ASW", "CHB", "YRI"}


def check(ok, message):
    if not ok:
        raise ValueError(message)


def rows(path):
    with (OUT / path).open(encoding="utf-8", newline="") as source:
        result = list(csv.DictReader(source, delimiter="\t"))
    check(result and all(None not in r and None not in r.values() for r in result),
          f"Empty or malformed table {path}")
    return result


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def verify_files():
    records = rows("records.tsv")
    paths = {HERE / r["path"] for r in records}
    expected = {p for p in OUT.glob("*.tsv") if p.name != "records.tsv"}
    expected.update(p for p in RETIRED.glob("*/*") if p.suffix in {".tex", ".pdf", ".png", ".tsv"})
    check(paths == expected and len(paths) == len(records), "Record inventory changed")
    for r in records:
        p = HERE / r["path"]
        check(p.stat().st_size == int(r["bytes"]) and digest(p) == r["sha256"], f"Changed record {p}")
        if RETIRED in p.parents:
            check(r["sha256"] == r["source_sha256"], f"Archive differs from source {p}")
    check(len(list((RETIRED / "paper").glob("converso_ibd_paper.*"))) == 2
          and len(list((RETIRED / "figures").glob("fig*"))) == 4
          and not (HERE / "paper").exists() and not (HERE / "figures").exists(),
          "Unexpected active or missing archived paper or figures")

    inputs = {r["dataset_id"]: r for r in rows("inputs.tsv")}
    check(len(inputs) == 14 and all(int(r["bytes"]) > 0 and re.fullmatch("[a-f0-9]{64}", r["sha256"])
                                    for r in inputs.values()), "Invalid input metadata")
    for source in (KINSHIP, DIASPORA):
        check(digest(source) == inputs[source.name]["sha256"], f"Changed comparison table {source}")
    panel, = rows("loci_summary.tsv")
    check(panel["release"] == inputs["jewish.jsonl"]["sha256"] and panel["build"] == "GRCh37"
          and int(panel["pairs"]) == len(rows("loci_intervals.tsv")) == 139
          and panel["triples"] == "1", "Panel identity or interval counts changed")

    excluded = ("child_" + "wgs", "child_" + "arr", "mom_" + "arr", "personal_" + "wgs",
                "dna-" + "analysis", "dna-" + "phase", "/home/", "/media/")
    for p in paths | set(HERE.glob("*.py")) | set(HERE.glob("*.md")) | set(HERE.glob("*/*.md")) | {
            RETIRED / "synthesize_and_figures.py"}:
        if p.suffix in {".py", ".md", ".tsv", ".tex"} and p.name != "verify.py":
            text = p.read_text(encoding="utf-8").lower()
            check(not any(t in text for t in excluded), f"Check public data boundary in {p}")
    print(f"Checked {len(records)} saved files, the two comparison tables and the network panel identifier.")


def people(data):
    return {r["sample_id"] for r in data}


def flagged(data):
    return [r for r in data if r["is_jew_specific"] == "1"]


def span(data):
    return max(int(r["start_bp"]) for r in data), min(int(r["end_bp"]) for r in data)


def verify_screens(ancient, modern):
    pilot = rows("pilot_tarrega.tsv")
    check(len(pilot) == 18 and all(float(p["mismatch_ratio"]) < 1 for p in pilot)
          and sum(float(p["tv_ratio"]) < 1 for p in pilot) == 17, "Pilot mismatch ratios")
    repeats = [r for r in ancient for p in pilot
               if all(r[k] == p[k] for k in ("chrom", "med_id", "sample_id"))
               and int(r["start_bp"]) < float(p["end_mb"]) * 1e6
               and int(r["end_bp"]) > float(p["start_mb"]) * 1e6]
    check(len(repeats) == 6 and not flagged(repeats), "Pilot matches in final calls")
    check(len(ancient) == 88 and len(modern) == 177 and len(flagged(modern)) == 43, "Pair totals")
    check(all((r["is_jew_specific"] == "1") == (int(r["jew_carriers_113"]) >= 2)
              for r in modern), "Contribution of rarity filters")
    check(sum(float(r["length_cm"]) >= 8 for r in modern) == 77
          and sum(int(r["pass8"]) for r in modern) == 23, "Long-pair score flag")
    groups = rows("module1_1000g_pop_summary.tsv")
    for pops, expected in [(LATIN, (347, 56, 7, 99, 30, 23)), ({"IBS"}, (107, 13, 0, 19, 5, 3)),
                           ({"TSI"}, (107, 0, 0, 3, 2, 0)), (CONTROLS, (657, 9, 3, 10, 0, 0))]:
        count = sum(int(r["n_samples"]) for r in groups if r["pop"] in pops)
        a = [r for r in ancient if r["pop"] in pops]
        m = [r for r in modern if r["pop"] in pops]
        restricted = [r for r in flagged(m) if any(int(r[k]) for k in ("n_tar_fams", "n_mod_sephJ", "n_mod_nafrJ"))]
        check((count, *(len(people(g)) for g in (a, flagged(a), m, flagged(m), restricted))) == expected,
              f"Participant counts for {sorted(pops)}")
    two_modern = {r["sample_id"] for r in flagged(modern) if r["pop"] in LATIN and
                  sum(int(r[k]) for k in ("n_mod_sephJ", "n_mod_nafrJ", "n_mod_itJ", "n_mod_aj")) >= 2}
    check(len(two_modern) == 9, "Support from two modern references")
    long_calls = [r for r in flagged(modern) if r["pop"] in LATIN and float(r["length_cm"]) >= 7]
    dense = people(r for r in long_calls if int(r["n_snps_seg"]) >= 448)
    check((len(people(long_calls)), len(dense), len(two_modern & dense)) == (15, 9, 2),
          "Length and density of scored pairs")
    regions = rows("module2_1000g_modern_distinct_loci.tsv")
    tags = Counter(r["branch_tag"] for r in regions if r["pop"] in LATIN and r["locus_jew_specific"] == "1")
    check(tags == {"Pan_Jewish_Seph_and_AJ": 16, "Sephardic_Maghrebi_Only": 8, "Ashkenazi_Erfurt_Only": 8},
          "Reference groups in collapsed modern calls")
    for site, n, mean in [("Tarrega", 7, 0.101), ("Erfurt", 24, 0.032)]:
        total = sum(float(r["length_cm"]) for r in ancient if r["pop"] in LATIN and r["med_stratum"].startswith(site))
        check(round(total / (347 * n), 3) == mean, f"Mean length per target and {site} reference")
    fisher = sum(math.comb(347, i) * math.comb(107, 26 - i) for i in range(23, 27)) / math.comb(454, 26)
    check(round(fisher, 6) == 0.100348, "Unscaled comparison with Spain")
    print("Checked pilot overlap, medieval and modern counts, reference dependence and the unscaled comparison.")


def verify_arrays_and_catalog(ancient):
    gse = rows("module4_gse21248_sample_summary.tsv")
    check(len(people(gse)) == 600 and sum(int(r["n_polarized"]) for r in rows("module4_gse21248_qc.tsv"))
          == 216679, "Array participants or marker count")
    for role, expected in [("GSE_Target", (99, 12, 10, 11)), ("1KG_Control", (500, 6, 4, 5))]:
        cohort = [r for r in gse if r["role"] == role and r["sample_id"] != "GSM531197"]
        counts = [sum(int(r[k]) > 0 for r in cohort)
                  for k in ("mod_jew_spec", "mod_seph_nafr_spec", "any_seph_combined")]
        check((len(cohort), *counts) == expected, f"Array endpoints for {role}")
    profiles = rows(RETIRED / "outputs/multi_locus_candidates_and_benchmarks.tsv")
    outlier, = [r for r in profiles if r["sample_id"] == "GSM531197"]
    check(int(outlier["n_distinct_jew_loci"]) == 22 and len(set(outlier["chroms"].split(","))) == 16
          and sum(len(set(r["chroms"].split(","))) == 2 for r in profiles) == 7, "Profile counts")

    catalog = rows(RETIRED / "outputs/jewish_specific_loci_catalog.tsv")
    sources = {"Mod1_1000G_Medieval": ancient, "Mod2_1000G_Modern": rows("module2_1000g_modern_distinct_loci.tsv"),
               "Mod4_GSE21248_Modern": rows("module4_gse21248_modern_distinct_loci.tsv"),
               "Mod4_GSE21248_Medieval": rows("module4_gse21248_medieval_distinct_loci.tsv")}
    mismatches = 0
    for r in catalog:
        match, = [s for s in sources[r["module"]] if all(s[k] == r[k] for k in
                  ("sample_id", "chrom", "start_bp", "end_bp", "llr_dip"))]
        check(r["length_cm"] == match.get("locus_max_cm", match["length_cm"]), "Catalog maximum")
        mismatches += r["length_cm"] != match["length_cm"]
    check((len(catalog), mismatches) == (89, 27), "Catalog length discrepancies")
    print("Checked the array endpoints and reproduced 27 length discrepancies in 89 archived rows.")


def verify_archaeology():
    records = rows("module3_aadr_post1350_f4_and_ibd.tsv")
    ids = {r["genetic_id"] for r in records}
    panama = [r for r in records if r["group_id"] == "Panama_PreColonial"]
    check(len(ids) == len(records) == 234 and len(panama) == 8
          and sum(float(r["year_ce"]) < 1300 for r in panama) == 5, "Archaeological dates")
    check([max(float(r[k]) for r in records) for k in ("z_basq_erf_tv", "z_basq_tar_tv")] == [1.20, 1.59],
          "Transversion contrasts")
    check(sum(int(r["n_raw10cM_tv_wins"]) for r in records) == 9850
          and sum(int(r["n_raw10cM_tv_wins"]) for r in records if r["role"] == "England_EarlyModern_Ctrl")
          == 1286, "Window counts")
    labels = rows("medieval_lineage_labels.tsv")
    y = {r["branch"].split("(")[0].rstrip("*").strip() for r in labels if r["system"] == "Y"}
    mt = {r["branch"] for r in labels if r["system"] == "mt"} - {"H", "H1", "H2", "U5", "J1", "T2", "K1"}
    check(Counter(r["system"] for r in labels) == {"Y": 11, "mt": 26}
          and all(r["y_haplo"].split("(")[0].rstrip("*").strip() not in y and r["mt_haplo"] not in mt
                  for r in records), "Lineage label comparison")
    check(len(rows("y_projection_diagnostic.tsv")) == 11
          and len({r["parent"] for r in rows("lineage_tree_keys.tsv")}) == 4, "Tree lookup diagnostic")

    def between(r):
        return (r["id1"] in ids) != (r["id2"] in ids)

    summary, = rows("adaptive_summary.tsv")
    check([int(summary[k]) for k in ("possible", "scored", "unscored", "flags")] == [38781, 38304, 477, 14],
          "Adaptive Kinship totals")
    screen = rows("adaptive_screen.tsv")
    check(Counter(r["call"] for r in screen) == {"segment": 13, "genome": 1, "check_identity": 15}
          and not any(map(between, screen)), "Cross-set screening")
    routed = rows("adaptive_routed.tsv")
    cross = list(filter(between, routed))
    check(len(routed) == 474 and len(cross) == 69 and all(r[k] == "0" for r in cross
          for k in ("joint", "flag", "votes")), "Cross-set follow-up")
    triples = rows("post1300_jewish_loci_copies_verified.tsv")
    eligible = [r for r in triples if r["masked_region"] == "0"]
    positive = [r for r in eligible if min(float(r["ts_diff"]), float(r["tv_diff"])) > 0]
    check((len(triples), len(eligible), len(positive)) == (684, 516, 5)
          and not any(min(float(r["ts_min_omit_diff"]), float(r["tv_min_omit_diff"])) > 0 for r in positive),
          "Archaeological copy comparisons")
    print("Checked chronology, allele-sharing statistics, lineage labels, screening and quarter omissions.")


def verify_modern_triples():
    initial = rows("initial_copy_checks.tsv")
    check([(r["triples"], r["empty_score_pairs"]) for r in initial] == [("684", "684"), ("14930", "14930")]
          and initial[0]["summary_key_errors"] == "684", "Missing toolkit results")
    overlaps = rows("catalog_overlap_single_copy_audit.tsv")
    check(len(overlaps) == 50 and len(people(overlaps)) == 29
          and all(r["status"] == "COORDINATE_OVERLAP_ONLY" for r in overlaps), "Overlaps with panel pairs")
    preliminary = rows("dual_carrier_1000g_specific_1copy.tsv")
    check(len(preliminary) == 896 and len(people(r for r in preliminary if r["pop"] == "TSI")) == 80,
          "Preliminary triples")
    audit = rows("modern_1copy_forensic_raw_audit.tsv")
    keys = ("sample_id", "med_a", "med_b", "chrom", "core_bp")
    check(len(audit) == 11 and all(any(all(p[k] == r[k] for k in keys) for p in preliminary) for r in audit),
          "Audited triple identities")
    fields = ("raw_hyb_1v2", "raw_hyb_1vs", "raw_hyb_tv_1v2", "raw_hyb_tv_1vs")
    favorable = {r["sample_id"]: r["gk_raw_draws_both_pos"] for r in audit if min(float(r[k]) for k in fields) > 0}
    check(favorable == {"HG01174": "5/20", "HG01070": "10/20", "HG01566": "15/20",
                        "NA19746": "4/20", "HG01626": "0/20", "HG00181": "0/20"}, "Hybrid scores and draws")
    check(all(r["raw_rank_1218"] == "1" for r in audit if r["sample_id"] in favorable),
          "Observed-allele ranks")
    check(all(r["n_zero_4way"] == "0" for r in rows("modern_1copy_behar2013_carriers.tsv")),
          "Additional reference check")
    print("Checked the 50 overlaps and 11 rechecked modern triples, including the Finnish control.")


def verify_intersections(ancient, modern):
    overlaps = [(a, m) for a in flagged(ancient) for m in flagged(modern)
                if a["pop"] in LATIN and a["sample_id"] == m["sample_id"] and a["chrom"] == m["chrom"]
                and max(int(a["start_bp"]), int(m["start_bp"])) < min(int(a["end_bp"]), int(m["end_bp"]))]
    check(Counter(a["sample_id"] for a, m in overlaps) == {"HG01191": 2, "HG01979": 1, "HG01136": 1},
          "Cross-search overlaps")
    links = [r for r in ancient + modern if r["sample_id"] == "HG01191" and r["chrom"] == "2"]
    earlier = [r for r in rows(KINSHIP) if r["med_id"] == "ROQ2" and r["chrom"] == "2"
               and r["mod_id"] in {"Morocco_Jew_14", "ItalyJew7"}]
    core = span(links + earlier)
    check(len(links) == 3 and len(earlier) == 2 and core == (237577306, 240217116)
          and {r.get("seed_jew_id", r.get("med_id")) for r in links} == {"ROQ2", "Morocco_Jew_14", "ItalyJew7"},
          "Five chromosome 2 matches")
    check(any(r["med_id"] == "ROQ2" and r["mod_iid"] == "ItalyJew7" and r["ch"] == "2"
              and r["len_cm"] == "9.564" and span([r] + links) == core for r in rows(DIASPORA)),
          "Additional chromosome 2 comparison")
    a, m = next((a, m) for a, m in overlaps if a["sample_id"] == "HG01979")
    other, = rows("stage4g_chr3.tsv")
    lo, hi = span([a, m, other])
    check(lo < hi and a["med_id"] == other["med_id"] and m["seed_jew_id"] == other["mod_id"]
          and a["chrom"] == other["chrom"] == "3", "Chromosome 3 matches")
    print(f"Five chromosome 2 calls overlap at GRCh37 {core[0]:,}–{core[1]:,} bp.")


if __name__ == "__main__":
    verify_files()
    medieval_calls = rows("module1_1000g_medieval_segments.tsv")
    modern_calls = rows("module2_1000g_modern_jew_segments.tsv")
    verify_screens(medieval_calls, modern_calls)
    verify_arrays_and_catalog(medieval_calls)
    verify_archaeology()
    verify_modern_triples()
    verify_intersections(medieval_calls, modern_calls)
    print("Saved-record audit passed. No genotype inference or ancestry validation performed.")
