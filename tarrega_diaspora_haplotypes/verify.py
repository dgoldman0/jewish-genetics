#!/usr/bin/env python3
"""Audit saved Tàrrega records without scoring genotypes or certifying inheritance."""
import argparse
from collections import Counter
import csv
from hashlib import sha256
from pathlib import Path
import re
from textwrap import dedent

HERE = Path(__file__).resolve().parent
OUT = HERE / "outputs"
MANIFEST_SHA256 = "07c22caf7f52a342a85f4a65a42c76f020e9079e625c2b5c94624671840c6161"
PILOT_SHA256 = "67d6a96a9dbf6b02fe619530f4f0106389957ff96ad9a0fbc7b9ab0556c8c207"


def require(ok, detail):
    if not ok:
        raise ValueError(detail)


def rows(name):
    with (OUT / name).open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def archive():
    """Check the 8b82c7f snapshot. Only upstream metadata is available here."""
    require(sha256((OUT / "original_files.tsv").read_bytes()).hexdigest() == MANIFEST_SHA256,
            "Original file manifest changed")
    files = rows("original_files.tsv")
    require(len(files) == len({r["path"] for r in files}) == 19, "Incomplete snapshot")
    scripts = {}
    for r in files:
        data = (HERE / r["path"]).read_bytes()
        require((len(data), sha256(data).hexdigest()) == (int(r["bytes"]), r["sha256"]), r["path"])
        if r["path"].endswith(".py"):
            scripts[r["path"]] = data.decode("utf-8").splitlines()
    inputs = rows("inputs.tsv")
    require(len(inputs) == 16, "Upstream file count")
    for r in inputs:
        require(int(r["bytes"]) > 0 and re.fullmatch("[a-f0-9]{64}", r["sha256"]), r["dataset_id"])
        require(not any(p in r["public_provenance"] for p in ("/home/", "/media/")), r["dataset_id"])
    return scripts


def review_loci():
    summary = rows("loci_summary.tsv")
    loci = {r["locus_id"]: r for r in summary}
    review = rows("locus_review.tsv")
    require(len(loci) == len(summary) == len(review) == 6, "Expected six comparisons")
    require({r["locus_id"] for r in review} == set(loci), "Different comparisons in review")
    reasons = {
        "HG01174": "copy_and_reference_checks_failed",
        "HG01070": "copy_span_and_reference_checks_failed",
        "HG01311": "copy_test_unavailable_span_and_reference_checks_failed",
        "HG01191": "incomplete_copy_test",
        "HG01979": "window_changed_reference_check_failed",
        "HG01136": "window_changed_reference_check_failed",
    }
    for r in review:
        old = loci[r["locus_id"]]
        require(all(r[k] == old[k] for k in ("target_id", "primary_roq", "core_lo", "core_hi")), r)
        gates = ("G1_raw", "G2_copy", "G3_span", "G4_jew", "G5_rare")
        failed = [key[:2] for key in gates if old[key] == "0"]
        label = "FAIL_" + "_".join(failed) if failed else "PASS_ALL_5_GATES"
        require(label == old["verdict"] == r["original_verdict"], r)
        require(bool(failed) == (r["target_id"] != "HG01191"), r)
        require(r["current_status"] == "exploratory_only" and r["review_reason"] == reasons[r["target_id"]], r)

    # The inclusive run only exported three of four planned spaced contrasts and two of four TV contrasts.
    lead = loci["L1_chr2q37_HG01191"]
    for subset, saved in (("thin", {"opp_anc", "opp_mod", "sep_mod"}), ("tv", {"opp_anc", "opp_mod"})):
        prefix = f"joint_{subset}_1v_"
        require({k[len(prefix):] for k in lead if k.startswith(prefix)} == saved, prefix)
    require(sha256((OUT / "chr2_pilot_comparisons.tsv").read_bytes()).hexdigest() == PILOT_SHA256,
            "Pilot transcription changed")
    for r in rows("chr2_pilot_comparisons.tsv"):
        require(r["chrom"] == lead["chrom"] and r["start_bp_inclusive"] == lead["core_lo"]
                and r["end_bp_exclusive"] == lead["core_hi"], "Pilot endpoint convention changed")
    return loci


def observed_data(loci):
    maps = rows("loci_map_crosscheck.tsv")
    require(len(maps) == 6 and {r["locus_id"] for r in maps} == set(loci), "Map coverage")
    for r in maps:
        lengths = [float(r[k]) for k in ("cm_1000g_h5", "cm_b37_gmap", "cm_aadr_t1")]
        require(max(lengths) - min(lengths) < 0.02, r["locus_id"])

    libs = rows("loci_library_replication.tsv")
    for lid, old in loci.items():
        sub = [r for r in libs if r["locus_id"] == lid and r["roq_id"] == old["primary_roq"]]
        require(len(sub) == 3 and {r["library"] for r in sub} == {"merged", "wgs", "capture"}, lid)
        for r in sub:
            require(r["best_hap"] == old["best_hap"] and float(r["ratio_best"]) < float(r["ratio_other"]), r)
            require(float(r["llr_raw_best"]) > float(r["llr_raw_other"]) and float(r["llr_raw_tv_best"]) > 0, r)

    edges = [r for r in rows("loci_pairwise_edges.tsv") if r["chrom"] == "2"]
    require(all(r["sample_a"] == "HG01191_hap0" for r in edges), "Chromosome 2 pair identities")
    full = {r["sample_b"]: (int(r["min_diffs"]), int(r["n_snps"])) for r in edges}
    require(full["ItalyJew7"] == (0, 318) and full["Morocco_Jew_14"] == (1, 318), full)
    interior = {r["entity_id"]: (int(r["core_conflicts"]), int(r["core_n"]))
                for r in rows("loci_extended_carriers.tsv") if r["locus_id"] == "L1_chr2q37_interior"}
    for person, counts in {"ROQ2": (0, 1084), "ROQ4": (29, 1028), "I14739.AG": (20, 824),
                           "ItalyJew7": (0, 216), "Morocco_Jew_14": (0, 218)}.items():
        require(interior[person] == counts, person)


def modern_screens(loci):
    segments = rows("genomewide_phased_jewish_segments.tsv")
    totals = rows("genomewide_carrier_summary.tsv")
    strict = [r for r in segments if r["is_strict_rare_jew"] == "1"]
    require(len(totals) == 17 and len(segments) == 47 and len(strict) == 46, "Genome-wide counts")
    require(all(r["seed_opp"] == "1" for r in segments), "Initial pair conflict counts")
    for table, field in ((segments, "n_all_jew_ge5cm"), (strict, "n_strict_rare_jew")):
        counts = Counter(r["sample_id"] for r in table)
        for r in totals:
            require(int(r[field]) == counts[r["sample_id"]], r["sample_id"])
    gse = rows("gse21248_locus_screen.tsv")
    require(Counter(r["locus_id"] for r in gse) == {lid: 10 for lid in loci}, "GSE21248 top tens")
    require(min(int(r["opp_hom"]) for r in gse) == 20, "GSE21248 minimum conflicts")
    require(all(float(r["af_corr_clmpur"]) >= 0.98 for r in gse), "GSE21248 alignment")


def ancient_screen():
    ranked = rows("aadr_mediterranean_top20_per_locus.tsv")
    regional = rows("aadr_mediterranean_region_summary.tsv")
    require(len(ranked) == 100 and len(regional) == 40, "Ancient screen coverage")
    # A regional winner by all-site score can miss the transversion cutoff.
    hits = [r for r in ranked if float(r["llr_all"]) >= 20 and float(r["ratio_all"]) <= 0.65
            and r["llr_tv"] and float(r["llr_tv"]) > 0]
    fields = "locus_id region gid group_id year_ce rank n_all n_tv llr_all ratio_all llr_tv".split()
    require([{k: r[k] for k in fields} for r in hits] == rows("ancient_screen_flags.tsv"),
            "Ancient flags differ from ranked records")
    require(len(hits) == 6 and sum(int(r["year_ce"]) < 0 for r in hits) == 5, "Ancient flag count")
    counts = Counter((r["locus_id"], r["region"]) for r in hits)
    scored = Counter()
    for r in regional:
        key = (r["locus_id"], r["region"])
        require(counts[key] == int(r["n_strong_hits"]), key)
        scored[r["locus_id"]] += int(r["n_scored"])
    require(sum(int(r["n_strong_hits"]) for r in regional) == len(hits), "Unaccounted ancient flag")
    require(sorted(scored.values()) == [1974, 1998, 2177, 2208, 2270], "Ancient denominators")


def replay(scripts):
    """Run only the two hash-checked excerpts on synthetic markers. No genotype files or script entry points."""
    import numpy as np

    # Use the frozen implementation itself. The full modules require unrelated data libraries.
    scope = {"np": np}
    source = scripts["audit_genomewide_and_gse21248.py"]
    exec("\n".join(source[107:143]), scope)
    find = scope["find_hap_vs_dip_segments"]
    bp = np.arange(500) * 10_000
    cm = np.linspace(0, 6, 500)
    opp = np.zeros(500, dtype=bool)
    require(find(opp, bp, cm) == [], "Expected the archived search to miss the perfect block")
    opp[250] = True
    require(find(opp, bp, cm) == [(0, 499, 6.0, 1)], "Expected the archived one-conflict block")

    idx = np.arange(21)
    scope = dict(np=np, idx_ph=idx, opp_ph=idx == 10, w_pos=idx * 1000, w_cm=idx * 0.5, lo=0, hi=20_000)
    source = scripts["audit_four_loci.py"]
    exec(dedent("\n".join(source[731:741])), scope)
    require(scope["best_span"] == (5.0, 0, 10_000, 11), "Expected inclusion of the conflict at 10,000 bp")
    print("Reproduced both archived search errors on synthetic markers.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--replay", action="store_true", help="replay the two synthetic examples with NumPy")
    args = parser.parse_args()
    sources = archive()
    comparisons = review_loci()
    observed_data(comparisons)
    modern_screens(comparisons)
    ancient_screen()
    if args.replay:
        replay(sources)
    print("Record audit passed. 19 original files unchanged, six exploratory comparisons, six ancient flags.")
    print("The audit does not validate inherited segments, ancestry or dates.")
