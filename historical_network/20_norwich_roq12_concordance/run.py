#!/usr/bin/env python3
"""Run official genetic_network.concordance on the promoted Norwich+ROQ12 Jewish panels."""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
import csv
from hashlib import sha256
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
OUT = HERE / "outputs"

MAIN_PANEL = REPO / "network_registry/norwich_release/outputs/panels/panel.jsonl"
EXPL_PANEL = REPO / "network_registry/norwich_release/outputs/panels/exploratory.jsonl"
STUDY18_CAL = REPO / "historical_network/18_sb604_19panel_modern_snowball/outputs/stage2_dual_carrier_calibration.tsv"
STUDY18_DIP4 = REPO / "historical_network/18_sb604_19panel_modern_snowball/outputs/norwich3_direct_diploid_4way.tsv"

DRAWS = 9999
SEED = 1348
BIN_CM = "10"
FULL_MINIMA = ("4", "6", "7", "8", "10", "12")
HOLDOUT_MINIMA = ("4", "8", "12")
NORWICH_ROOTS = ("SB604.SG", "SB605.SG", "SB676.SG")

# Canonical Study 11 Erfurt/Tarrega reassignment blocks + 3 Norwich roots
BASE_BLOCKS = [
    ("00", ["I13862.AG", "I13866.AG", "I13868.AG", "I13869.AG", "I14850.AG", "I14853.AG", "I14904.AG"]),
    ("01", ["I14897.AG.TW"]),
    ("02", ["I14738.SG", "I14740.SG", "I14847.SG"]),
    ("03", ["I14852.AG.TW"]),
    ("04", ["I13864.AG", "I13865.AG", "I13867.AG", "I14736.AG", "I14851.AG", "I14903.AG"]),
    ("05", ["I13863.AG.TW", "I14741.AG.TW"]),
    ("06", ["ROQ13", "ROQ2", "ROQ3"]),
    ("07", ["ROQ4", "ROQ5", "ROQ7"]),
    ("08", ["I14898.AG"]),
    ("09", ["I14901.AG"]),
]
BLOCKS_11 = [*BASE_BLOCKS, ("10", list(NORWICH_ROOTS))]
BLOCKS_10 = [*BASE_BLOCKS, ("10", ["SB604.SG"]), ("11", ["SB605.SG"]), ("12", ["SB676.SG"])]


def file_sha256(path: Path) -> str:
    h = sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(4 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def write_tsv(path: Path, fieldnames: list[str], rows: list[dict]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def write_block_file(path: Path, spec: list[tuple[str, list[str]]]) -> None:
    rows = [dict(block=b, person=p) for b, people in spec for p in people]
    write_tsv(path, ["block", "person"], rows)


def site_of(person_id: str) -> str:
    if person_id.startswith("SB"):
        return "Norwich"
    if person_id.startswith("ROQ"):
        return "Tarrega"
    return "Erfurt"


def community_split(people: list[str]) -> str:
    return "+".join(sorted({site_of(p) for p in people}))


def compute_all(tool_dir: Path, out_dir: Path) -> dict[str, list[dict]]:
    sys.path.insert(0, str(tool_dir.resolve()))
    from genetic_network import __version__ as gn_version
    from genetic_network.concordance import calibrate_concordance, concordance
    from genetic_network.continuity import blocks_from
    from genetic_network.model import Panel
    import genetic_network.concordance as conc_mod

    out_dir.mkdir(parents=True, exist_ok=True)
    b11_path = out_dir / "blocks_11_perm_norwich3.tsv"
    b10_path = out_dir / "blocks_10_fixed_norwich3.tsv"
    write_block_file(b11_path, BLOCKS_11)
    write_block_file(b10_path, BLOCKS_10)

    b11 = blocks_from(b11_path)
    b10 = blocks_from(b10_path)

    # Load Study 18 4-way diploid lookup for Norwich quartets
    dip4_rows = read_tsv(STUDY18_DIP4)
    dip4_by_key: dict[tuple[str, str, tuple[str, str]], dict[str, str]] = {}
    for r in dip4_rows:
        pair = tuple(sorted((r["norwich"], r["linked_medieval"])))
        dip4_by_key[(r["tier"], r["seed"], pair)] = r

    # Load Study 18 standalone calibration for exact parity audit
    s18_cal = {}
    for r in read_tsv(STUDY18_CAL):
        if r["scope"] == "all_quartets":
            s18_cal[(r["panel"], r["blocks"], r["metric"])] = r

    panels = [
        ("main", "main_12cm", "norwich3_main_12cm_direct", MAIN_PANEL),
        ("exploratory", "exploratory_8cm", "norwich3_exploratory_8cm_direct", EXPL_PANEL),
    ]

    scenarios = [
        ("b11_all", "blocks_11", b11, FULL_MINIMA, False, (), True),
        ("b11_mov", "blocks_11", b11, FULL_MINIMA, True, (), True),
        ("b10_all", "blocks_10", b10, FULL_MINIMA, False, (), True),
        ("b10_mov", "blocks_10", b10, FULL_MINIMA, True, (), True),
        ("no_norwich", "blocks_11", b11, HOLDOUT_MINIMA, False, NORWICH_ROOTS, False),
        ("no_norwich_mov", "blocks_11", b11, HOLDOUT_MINIMA, True, NORWICH_ROOTS, False),
        ("no_I14903", "blocks_11", b11, HOLDOUT_MINIMA, False, ("I14903.AG",), False),
        ("no_I14903_mov", "blocks_11", b11, HOLDOUT_MINIMA, True, ("I14903.AG",), False),
        ("no_SB604", "blocks_11", b11, HOLDOUT_MINIMA, False, ("SB604.SG",), False),
        ("no_SB605", "blocks_11", b11, HOLDOUT_MINIMA, False, ("SB605.SG",), False),
        ("no_SB676", "blocks_11", b11, HOLDOUT_MINIMA, False, ("SB676.SG",), False),
    ]

    sensitivity_all: list[dict] = []
    loci_all: list[dict] = []
    split_summary: list[dict] = []
    norwich_dip_rows: list[dict] = []
    parity_rows: list[dict] = []
    trios_by_panel: dict[str, list[dict]] = {}

    norw_set = set(NORWICH_ROOTS)

    for pname, dip_tier, s18_panel, ppath in panels:
        panel = Panel.read(ppath)
        enum_res = concordance(panel, minimum="4", bin_cm=BIN_CM)

        # Build locus table with community split tags
        cat_counts: Counter[str] = Counter()
        cat_trios: Counter[str] = Counter()
        cat_loci_list: dict[str, list[str]] = defaultdict(list)
        for lr in enum_res["loci"][0]:
            people = lr["historical_people"].split(",")
            split = community_split(people)
            cat_counts[split] += 1
            cat_trios[split] += int(lr["trios"])
            cat_loci_list[split].append(lr["locus_bin"])
            loci_all.append(dict(panel=pname, community_split=split, **lr))

        for split in sorted(cat_counts):
            split_summary.append(dict(
                panel=pname,
                community_split=split,
                loci=cat_counts[split],
                trios=cat_trios[split],
                locus_bins=",".join(cat_loci_list[split]),
            ))

        # Run all matched-block calibrations
        b11_all_res = None
        for scen_name, blk_name, blks, minima, mov, excl, any_ctrl in scenarios:
            cal = calibrate_concordance(
                panel,
                blks,
                minima=minima,
                draws=DRAWS,
                seed=SEED,
                movable_only=mov,
                exclude=excl,
                any_chrom_control=any_ctrl,
                bin_cm=BIN_CM,
            )
            if scen_name == "b11_all":
                b11_all_res = cal
            for sr in cal["sensitivity"][0]:
                sensitivity_all.append(dict(
                    panel=pname,
                    scenario=scen_name,
                    block_design=blk_name,
                    **sr,
                ))
            if scen_name in ("b11_all", "b10_all"):
                row4 = next(r for r in cal["sensitivity"][0] if r["minimum_cm"] == "4")
                for metric, obs_k, exp_k, p_k in (
                    ("quartets", "obs_trios", "null_trios_mean", "trios_upper_tail"),
                    ("participants", "obs_participants", "null_participants_mean", "participants_upper_tail"),
                ):
                    ref = s18_cal[(s18_panel, blk_name, metric)]
                    tk_obs = int(row4[obs_k])
                    tk_exp = float(row4[exp_k])
                    tk_p = float(row4[p_k])
                    s18_obs = int(ref["observed"])
                    s18_exp = float(ref["expected"])
                    s18_p = float(ref["p_value"])
                    exact_match = int(
                        tk_obs == s18_obs
                        and abs(tk_exp - s18_exp) < 1e-9
                        and abs(tk_p - s18_p) < 1e-9
                    )
                    parity_rows.append(dict(
                        panel=pname,
                        blocks=blk_name,
                        metric=metric,
                        toolkit_observed=tk_obs,
                        study18_observed=s18_obs,
                        toolkit_expected=f"{tk_exp:.4f}",
                        study18_expected=f"{s18_exp:.4f}",
                        toolkit_p=f"{tk_p:.4f}",
                        study18_p=f"{s18_p:.4f}",
                        exact_match=exact_match,
                    ))

        # Annotate full witness table (with B11 block metadata) + Study 18 4-way diploid calls
        assert b11_all_res is not None
        enriched_trios: list[dict] = []
        for tr in b11_all_res["trios"][0]:
            oa, ob = tr["origin_a"], tr["origin_b"]
            pair = tuple(sorted((oa, ob)))
            involves_norwich = int(oa in norw_set or ob in norw_set)
            within_norwich = int(oa in norw_set and ob in norw_set)
            split = community_split([oa, ob])
            dip = None
            if involves_norwich:
                dip = (
                    dip4_by_key.get((dip_tier, tr["seed"], pair))
                    or dip4_by_key.get(("exploratory_8cm", tr["seed"], pair))
                    or dip4_by_key.get(("main_12cm", tr["seed"], pair))
                )
            row_out = dict(
                panel=pname,
                community_split=split,
                involves_norwich=involves_norwich,
                within_norwich=within_norwich,
                **tr,
                dip4_n99=dip["n99"] if dip else "",
                dip4_c4_all=dip["c4_all"] if dip else "",
                dip4_tv_n99=dip["tv_n99"] if dip else "",
                dip4_c4_tv=dip["c4_tv"] if dip else "",
                dip4_llr_1v2=dip["llr_1v2"] if dip else "",
                dip4_llr_1vs=dip["llr_1vs"] if dip else "",
                dip4_strong_4way=dip["strong_4way"] if dip else "",
            )
            enriched_trios.append(row_out)
            if involves_norwich:
                norwich_dip_rows.append(dict(
                    panel=pname,
                    community_split=split,
                    within_norwich=within_norwich,
                    seed=tr["seed"],
                    a=tr["a"],
                    b=tr["b"],
                    origin_a=oa,
                    origin_b=ob,
                    locus_bin=tr["locus_bin"],
                    overlap_cm=tr["overlap_cm"],
                    ref=tr["ref"],
                    dip4_matched=int(dip is not None),
                    dip4_n99=row_out["dip4_n99"],
                    dip4_c4_all=row_out["dip4_c4_all"],
                    dip4_tv_n99=row_out["dip4_tv_n99"],
                    dip4_c4_tv=row_out["dip4_c4_tv"],
                    dip4_llr_1v2=row_out["dip4_llr_1v2"],
                    dip4_llr_1vs=row_out["dip4_llr_1vs"],
                    dip4_strong_4way=row_out["dip4_strong_4way"],
                ))
        trios_by_panel[pname] = enriched_trios

    write_tsv(out_dir / "sensitivity.tsv", list(sensitivity_all[0].keys()), sensitivity_all)
    write_tsv(out_dir / "loci.tsv", list(loci_all[0].keys()), loci_all)
    write_tsv(out_dir / "locus_community_summary.tsv", list(split_summary[0].keys()), split_summary)
    write_tsv(out_dir / "trios_main.tsv", list(trios_by_panel["main"][0].keys()), trios_by_panel["main"])
    write_tsv(out_dir / "trios_exploratory.tsv", list(trios_by_panel["exploratory"][0].keys()), trios_by_panel["exploratory"])
    write_tsv(out_dir / "norwich_diploid_crosscheck.tsv", list(norwich_dip_rows[0].keys()), norwich_dip_rows)
    write_tsv(out_dir / "study18_parity.tsv", list(parity_rows[0].keys()), parity_rows)

    conc_src = Path(conc_mod.__file__).resolve()
    input_rows = [
        dict(
            input_id="norwich_release_panel.jsonl",
            public_source_accession="jewish-genetics network_registry/norwich_release main 12 cM panel (genetic-networks jewish.jsonl)",
            size_bytes=MAIN_PANEL.stat().st_size,
            sha256=file_sha256(MAIN_PANEL),
        ),
        dict(
            input_id="norwich_release_exploratory.jsonl",
            public_source_accession="jewish-genetics network_registry/norwich_release exploratory 8 cM panel (genetic-networks jewish-exploratory.jsonl)",
            size_bytes=EXPL_PANEL.stat().st_size,
            sha256=file_sha256(EXPL_PANEL),
        ),
        dict(
            input_id="study18_stage2_dual_carrier_calibration.tsv",
            public_source_accession="jewish-genetics Study 18 standalone dual-carrier parity baseline",
            size_bytes=STUDY18_CAL.stat().st_size,
            sha256=file_sha256(STUDY18_CAL),
        ),
        dict(
            input_id="study18_norwich3_direct_diploid_4way.tsv",
            public_source_accession="jewish-genetics Study 18 GP>=0.99 4-way diploid evaluation (PRJEB55223 + Bray BB)",
            size_bytes=STUDY18_DIP4.stat().st_size,
            sha256=file_sha256(STUDY18_DIP4),
        ),
        dict(
            input_id="genetic_network_concordance.py",
            public_source_accession=f"genetic-network-discovery {gn_version} genetic_network/concordance.py",
            size_bytes=conc_src.stat().st_size,
            sha256=file_sha256(conc_src),
        ),
        dict(
            input_id="blocks_11_perm_norwich3.tsv",
            public_source_accession="Study 11 10-block Erfurt/Tarrega + 1 permutable 3-Norwich block",
            size_bytes=b11_path.stat().st_size,
            sha256=file_sha256(b11_path),
        ),
        dict(
            input_id="blocks_10_fixed_norwich3.tsv",
            public_source_accession="Study 11 10-block Erfurt/Tarrega + 3 fixed Norwich singleton blocks",
            size_bytes=b10_path.stat().st_size,
            sha256=file_sha256(b10_path),
        ),
    ]
    write_tsv(out_dir / "inputs.tsv", ["input_id", "public_source_accession", "size_bytes", "sha256"], input_rows)

    return dict(
        sensitivity=sensitivity_all,
        loci=loci_all,
        split_summary=split_summary,
        trios_main=trios_by_panel["main"],
        trios_exploratory=trios_by_panel["exploratory"],
        norwich_dip=norwich_dip_rows,
        parity=parity_rows,
    )


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument(
        "--tool",
        type=Path,
        default=REPO.parent / "genetic-network-discovery",
        help="Path to genetic-network-discovery checkout",
    )
    ap.add_argument("--out", type=Path, default=OUT, help="Output directory (default: outputs/)")
    args = ap.parse_args(argv)
    res = compute_all(args.tool, args.out)
    parity_ok = sum(r["exact_match"] for r in res["parity"])
    print(
        f"Wrote Study 20 concordance outputs to {args.out}: "
        f"sensitivity={len(res['sensitivity'])} rows, loci={len(res['loci'])} rows, "
        f"trios_main={len(res['trios_main'])}, trios_exploratory={len(res['trios_exploratory'])}, "
        f"study18_parity={parity_ok}/{len(res['parity'])}"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
