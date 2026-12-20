"""Standalone verification suite for Study 14 (dual-carrier placement & diploid 1-copy checks)."""
import argparse
import csv
import hashlib
from pathlib import Path

from reassignment import BLOCKS_SHA256, DEFAULT_BLOCKS, PANEL_SHA256, compute, sha256_file

HERE = Path(__file__).resolve().parent
OUT = HERE / "outputs"


def read_tsv(path: Path):
    with path.open(encoding="utf8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def require(cond, msg):
    if not cond:
        raise AssertionError(msg)


def verify(panel_path: Path | None = None, blocks_path: Path = DEFAULT_BLOCKS):
    inputs = read_tsv(OUT / "inputs.tsv")
    by_key = {r["key"]: r for r in inputs}
    require(by_key["panel"]["sha256"] == PANEL_SHA256, "panel digest pin")
    require(by_key["blocks"]["sha256"] == BLOCKS_SHA256, "blocks digest pin")
    require(sha256_file(blocks_path) == BLOCKS_SHA256, "local blocks.tsv digest")

    trios = read_tsv(OUT / "trios.tsv")
    sensitivity = read_tsv(OUT / "sensitivity.tsv")
    undirected = read_tsv(OUT / "undirected.tsv")
    polarity = read_tsv(OUT / "polarity.tsv")
    diploid = read_tsv(OUT / "diploid.tsv")
    breakpoints = read_tsv(OUT / "breakpoints.tsv")
    carriers = read_tsv(OUT / "carriers.tsv")

    # Core structural invariants
    require(len(trios) == 16 and len(diploid) == 16, "expected 16 quartets")
    require(len(carriers) == 9 and len(polarity) == 8, "expected 9 loci across 8 chromosomes")
    require([r["seed"] for r in trios] == [r["seed"] for r in diploid], "trio/diploid seed alignment")

    sens = {r["scenario"]: r for r in sensitivity}
    require(sens["any_chrom_control"]["obs_trios"] == "51", "any-chrom control count")
    require(sens["full_4cm"]["obs_trios"] == "16" and sens["full_4cm"]["obs_loci"] == "9", "full 4cM count")
    require(sens["movable_4cm"]["obs_trios"] == "15" and sens["movable_4cm"]["obs_loci"] == "8", "movable 4cM count")
    require(sens["holdout_I14903_all"]["obs_loci"] == "3", "I14903 holdout all count")
    require(sens["holdout_I14903_movable"]["obs_loci"] == "2", "I14903 holdout movable count")

    und = {(r["scenario"], r["minimum_cm"]): r for r in undirected}
    require(und["full", "4"]["participants"] == "192", "full undirected 4cM participants")
    require(und["holdout_I14903", "4"]["participants"] == "129", "holdout undirected 4cM participants")

    # Polarity and diploid 1-copy invariants
    for r in polarity:
        hkey = f"h5_chr{r['chrom']}"
        require(hkey in by_key and by_key[hkey]["sha256"] == r["h5_sha256"], f"{hkey} digest match")
        require(by_key[hkey]["size_bytes"] == r["h5_bytes"], f"{hkey} size match")
    require(all(float(r["i14903_agreement"]) >= 0.99 for r in polarity), "allele polarity >= 0.99")
    carrier_order = [(int(r["chrom"]), float(r["cm_start"])) for r in carriers]
    require(carrier_order == sorted(carrier_order), "carriers.tsv genomic ordering")
    require(all(float(r["llr_1v2"]) > 0 and float(r["llr_1vs"]) > 0 for r in diploid), "all 16 favor 1-copy")
    require(all(int(r["ibs0_ab"]) == 0 for r in diploid), "all medieval segments have 0 IBS0")
    tv_pos_loci = {
        (r["chrom"], r["cm_start"], r["cm_end"])
        for r in diploid if float(r["tv_llr_1v2"]) > 0
    }
    require(len(tv_pos_loci) == 8, f"expected 8/9 loci positive on transversion LLR_1v2, got {len(tv_pos_loci)}")
    zero_c4_seeds = [r["seed"] for r in diploid if int(r["c4_conflicts"]) == 0]
    require(len(zero_c4_seeds) == 10 and len(breakpoints) == 6, "10 zero-conflict & 6 breakpoint rows")
    chr1 = next(r for r in carriers if r["chrom"] == "1")
    require(chr1["bray_zero_conflict"] == "2" and chr1["bray_total"] == "467", "chr1 Bray carrier count")

    if panel_path is not None:
        r_trios, r_sens, r_und = compute(panel_path, blocks_path)
        def norm(rows):
            return [{k: str(v) for k, v in row.items()} for row in rows]
        require(norm(r_trios) == trios, "replayed trios.tsv mismatch")
        require(norm(r_sens) == sensitivity, "replayed sensitivity.tsv mismatch")
        require(norm(r_und) == undirected, "replayed undirected.tsv mismatch")
        print("Replayed all 9,999 matched reassignments and reproduced trios, sensitivity, and undirected tables exactly.")

    print("Verified Study 14 outputs (16 quartets, 9 loci across 8 chromosomes, LOO sensitivity, diploid polarity and 1-copy checks).")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--panel", type=Path, help="Optional primary jewish panel.jsonl for full permutation replay")
    parser.add_argument("--blocks", type=Path, default=DEFAULT_BLOCKS, help="Study 11 blocks.tsv")
    args = parser.parse_args()
    verify(args.panel, args.blocks)
