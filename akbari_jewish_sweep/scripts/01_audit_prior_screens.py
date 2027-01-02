#!/usr/bin/env python3
"""
Audit prior Akbari 1240K kinship screens (read-only) for:
  (1) any leads touching the genetic-networks 'jewish' panel (376 source-panel rows,
      88 owned rows) or the 38 Erfurt/Tarrega/Norwich profiles in bundle 8baa81f0;
  (2) any internal or historical leads touching the 27 Wave-1 SE 2075/2026 BP assays;
  (3) sub-threshold tails (down to top-50 / z_all >= 3.5) inside the read-only
      geekom screen score arrays (first=joint, common=internal 705k, native=internal 1.14M)
      when --screen-work is provided.
"""
from __future__ import annotations

import argparse
import csv
from pathlib import Path
import numpy as np


ERFURT_MIDS = {
    "I13861", "I13862", "I13863", "I13864", "I13865", "I13866", "I13867", "I13868",
    "I13869", "I13870", "I14736", "I14737", "I14738", "I14739", "I14740", "I14741",
    "I14846", "I14847", "I14850", "I14851", "I14852", "I14853", "I14855", "I14897",
    "I14898", "I14901", "I14903", "I14904",
}


def write_tsv(path: Path, fieldnames: list[str], rows: list[dict]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fieldnames, delimiter="\t")
        w.writeheader()
        w.writerows(rows)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--screen-outputs", type=Path, required=True)
    ap.add_argument("--capture-tsv", type=Path, required=True)
    ap.add_argument("--bundle-panel-tsv", type=Path, required=True)
    ap.add_argument("--wave1-tsv", type=Path, required=True)
    ap.add_argument("--out-dir", type=Path, required=True)
    ap.add_argument("--screen-work", type=Path, default=None,
                    help="Optional read-only akbari_1240k/screen/work dir for sub-threshold tail inspection")
    args = ap.parse_args()

    # Load capture metadata
    cap_meta: dict[str, dict] = {}
    with args.capture_tsv.open("r", encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            cap_meta[r["genetic_id"]] = r
            cap_meta["akbari4:" + r["genetic_id"]] = r

    # Load Wave 1 IDs
    w1_gids: set[str] = set()
    w1_plain: set[str] = set()
    with args.wave1_tsv.open("r", encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            w1_plain.add(r["genetic_id"])
            w1_gids.add(r["genetic_id"])
            w1_gids.add("akbari4:" + r["genetic_id"])
    assert len(w1_plain) == 27, f"Expected 27 Wave-1 IDs, got {len(w1_plain)}"

    # Load shared bundle panel metadata
    all_ref: dict[str, dict] = {}
    jew_source: dict[str, dict] = {}
    jew_owned: dict[str, dict] = {}
    mj_bundle: dict[str, dict] = {}
    with args.bundle_panel_tsv.open("r", encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            gid = r["genetic_id"]
            all_ref[gid] = r
            spans = r["source_panels"].split(",") if r["source_panels"] else []
            if r["owning_panel"] == "jewish" or "jewish" in spans:
                jew_source[gid] = r
            if r["owning_panel"] == "jewish":
                jew_owned[gid] = r
            if r["master_id"] in ERFURT_MIDS or gid.startswith(("ROQ", "SB60", "SB67")):
                mj_bundle[gid] = r

    # Audit every prior screen TSV
    audit_rows: list[dict] = []
    jew_lead_rows: list[dict] = []
    w1_lead_rows: list[dict] = []

    for fname in [
        "joint_leads.tsv", "common_leads.tsv", "native_leads.tsv",
        "historical.tsv", "recovered.tsv", "validation.tsv",
    ]:
        fpath = args.screen_outputs / fname
        with fpath.open("r", encoding="utf-8") as f:
            rows = list(csv.DictReader(f, delimiter="\t"))

        n_jew_src = n_jew_own = n_mj = n_w1_int = n_w1_hist = 0
        for r in rows:
            a = r.get("a", r.get("capture", ""))
            b = r.get("b", r.get("reference", ""))
            pair = (a, b)
            in_jew_src = any(x in jew_source for x in pair)
            in_jew_own = any(x in jew_owned for x in pair)
            in_mj = any(x in mj_bundle for x in pair)
            in_w1 = any(x in w1_gids for x in pair)
            if in_jew_src:
                n_jew_src += 1
                j = a if a in jew_source else b
                other = b if j == a else a
                jm = jew_source[j]
                om = cap_meta.get(other, all_ref.get(other, {}))
                jew_lead_rows.append(dict(
                    source_file=fname,
                    jewish_panel_id=j,
                    owning_panel=jm["owning_panel"],
                    is_medieval_jewish=int(j in mj_bundle),
                    ref_country=jm["country"],
                    ref_site=jm["site"],
                    other_id=other,
                    other_region=om.get("region", om.get("country", "")),
                    other_mean_bp=om.get("mean_bp", ""),
                    other_sex=om.get("sex", ""),
                    ov_all=r.get("ov_all", ""),
                    r_all=r.get("r_all", ""),
                    z_all=r.get("z_all", ""),
                    r_tv=r.get("r_tv", ""),
                    z_tv=r.get("z_tv", ""),
                    conservative=r.get("conservative", ""),
                    numerical_pass=r.get("numerical_pass", ""),
                ))
            if in_jew_own:
                n_jew_own += 1
            if in_mj:
                n_mj += 1
            if in_w1:
                other = b if a in w1_gids else a
                is_hist = other in all_ref
                if is_hist:
                    n_w1_hist += 1
                else:
                    n_w1_int += 1
                om = all_ref.get(other, cap_meta.get(other, {}))
                w1_lead_rows.append(dict(
                    source_file=fname,
                    wave1_id=a if a in w1_gids else b,
                    other_id=other,
                    other_pool="historical" if is_hist else "akbari_capture",
                    other_region=om.get("country", om.get("region", "")),
                    other_site=om.get("site", ""),
                    other_mean_bp=om.get("mean_bp", ""),
                    ov_all=r.get("ov_all", ""),
                    r_all=r.get("r_all", ""),
                    z_all=r.get("z_all", ""),
                    z_tv=r.get("z_tv", ""),
                    numerical_pass=r.get("numerical_pass", ""),
                    longest_4way_cm=r.get("longest_4way_cm", ""),
                    gk_best_tv=r.get("gk_best_tv", ""),
                ))

        audit_rows.append(dict(
            source_file=fname,
            total_rows=len(rows),
            jewish_source_panel_376_hits=n_jew_src,
            jewish_owned_88_hits=n_jew_own,
            medieval_jewish_38_hits=n_mj,
            wave1_akbari_internal_hits=n_w1_int,
            wave1_historical_hits=n_w1_hist,
        ))

    write_tsv(
        args.out_dir / "prior_akbari_screen_audit.tsv",
        ["source_file", "total_rows", "jewish_source_panel_376_hits",
         "jewish_owned_88_hits", "medieval_jewish_38_hits",
         "wave1_akbari_internal_hits", "wave1_historical_hits"],
        audit_rows,
    )
    write_tsv(
        args.out_dir / "prior_akbari_jewish_panel_leads.tsv",
        ["source_file", "jewish_panel_id", "owning_panel", "is_medieval_jewish",
         "ref_country", "ref_site", "other_id", "other_region", "other_mean_bp",
         "other_sex", "ov_all", "r_all", "z_all", "r_tv", "z_tv", "conservative",
         "numerical_pass"],
        jew_lead_rows,
    )
    write_tsv(
        args.out_dir / "prior_akbari_wave1_leads.tsv",
        ["source_file", "wave1_id", "other_id", "other_pool", "other_region",
         "other_site", "other_mean_bp", "ov_all", "r_all", "z_all", "z_tv",
         "numerical_pass", "longest_4way_cm", "gk_best_tv"],
        w1_lead_rows,
    )

    # Optional read-only inspection of full score arrays in akbari_1240k/screen/work
    if args.screen_work is not None and args.screen_work.exists():
        tail_rows: list[dict] = []
        # 1. Wave1 x all 9,426 Akbari in common (705k) and native (1.14M)
        for mode in ("common", "native"):
            mdir = args.screen_work / mode
            emb = np.load(mdir / "embedding.npz", allow_pickle=True)
            gids = [str(x) for x in emb["genetic_id"]]
            r_all = emb["r_all"]
            z_all = np.load(mdir / "z_all.npy", mmap_mode="r")
            z_tv = np.load(mdir / "z_tv.npy", mmap_mode="r")
            r_tv = np.load(mdir / "r_tv.npy", mmap_mode="r")
            ov_all = np.load(mdir / "ov_all.npy", mmap_mode="r")
            ov_tv = np.load(mdir / "ov_tv.npy", mmap_mode="r")

            w1_idx = [i for i, g in enumerate(gids) if g in w1_gids]
            w1_set = set(w1_idx)
            # Scan all pairs involving Wave1 (both internal and external)
            cands = []
            for wi in w1_idx:
                za = np.asarray(z_all[wi])
                zt = np.asarray(z_tv[wi])
                oa = np.asarray(ov_all[wi])
                ot = np.asarray(ov_tv[wi])
                ra = np.asarray(r_all[wi])
                rt = np.asarray(r_tv[wi])
                ok = (oa >= 20000) & (ot >= 4000) & np.isfinite(za) & np.isfinite(zt)
                ok[wi] = False
                # Top hits with z_all >= 3.5 & z_tv >= 1.5
                hi = np.flatnonzero(ok & (za >= 3.5) & (zt >= 1.5))
                for j in hi.tolist():
                    if j in w1_set and j < wi:
                        continue
                    cands.append((
                        float(za[j]), float(zt[j]), float(ra[j]), float(rt[j]),
                        int(oa[j]), int(ot[j]), gids[wi], gids[j],
                        "wave1_internal" if j in w1_set else "wave1_vs_other_akbari",
                    ))
            cands.sort(key=lambda x: (-x[0], -x[1]))
            for rank, item in enumerate(cands[:60], 1):
                za_v, zt_v, ra_v, rt_v, oa_v, ot_v, ga, gb, pool = item
                cm = cap_meta.get(gb, {})
                tail_rows.append(dict(
                    screen=mode, pool=pool, rank=rank, a=ga, b=gb,
                    b_region=cm.get("region", ""), b_mean_bp=cm.get("mean_bp", ""),
                    b_sex=cm.get("sex", ""), b_unrelated=cm.get("unrelated_set", ""),
                    b_tv_guard=cm.get("tv_only_guard", ""),
                    ov_all=oa_v, ov_tv=ot_v,
                    r_all=f"{ra_v:.5f}", r_tv=f"{rt_v:.5f}",
                    z_all=f"{za_v:.3f}", z_tv=f"{zt_v:.3f}",
                ))
            print(f"[Prior tail {mode}] Wave1 pairs with z_all>=3.5 & z_tv>=1.5: {len(cands)} "
                  f"(external: {sum(1 for c in cands if c[8]=='wave1_vs_other_akbari')}, "
                  f"internal: {sum(1 for c in cands if c[8]=='wave1_internal')})", flush=True)

        # 2. 38 Medieval Jewish x 9,371 Akbari in first (joint historical-basis fit)
        fdir = args.screen_work / "first"
        emb = np.load(fdir / "embedding.npz", allow_pickle=True)
        gids = [str(x) for x in emb["genetic_id"]]
        r_all = emb["r_all"]
        z_all = np.load(fdir / "z_all.npy", mmap_mode="r")
        z_tv = np.load(fdir / "z_tv.npy", mmap_mode="r")
        r_tv = np.load(fdir / "r_tv.npy", mmap_mode="r")
        ov_all = np.load(fdir / "ov_all.npy", mmap_mode="r")
        ov_tv = np.load(fdir / "ov_tv.npy", mmap_mode="r")

        mj_idx = [i for i, g in enumerate(gids) if g in mj_bundle]
        ak_idx = np.array([i for i, g in enumerate(gids) if g.startswith("akbari4:")], dtype=np.int64)
        mj_cands = []
        for mi in mj_idx:
            za = np.asarray(z_all[mi, ak_idx])
            zt = np.asarray(z_tv[mi, ak_idx])
            oa = np.asarray(ov_all[mi, ak_idx])
            ot = np.asarray(ov_tv[mi, ak_idx])
            ra = np.asarray(r_all[mi, ak_idx])
            rt = np.asarray(r_tv[mi, ak_idx])
            ok = (oa >= 20000) & (ot >= 4000) & np.isfinite(za) & np.isfinite(zt)
            hi = np.flatnonzero(ok & (za >= 3.5) & (zt >= 1.5))
            for k in hi.tolist():
                aj = int(ak_idx[k])
                mj_cands.append((
                    float(za[k]), float(zt[k]), float(ra[k]), float(rt[k]),
                    int(oa[k]), int(ot[k]), gids[mi], gids[aj],
                    "mj_vs_akbari_joint",
                ))
        mj_cands.sort(key=lambda x: (-x[0], -x[1]))
        for rank, item in enumerate(mj_cands[:60], 1):
            za_v, zt_v, ra_v, rt_v, oa_v, ot_v, ga, gb, pool = item
            cm = cap_meta.get(gb, {})
            tail_rows.append(dict(
                screen="joint_historical_basis", pool=pool, rank=rank, a=ga, b=gb,
                b_region=cm.get("region", ""), b_mean_bp=cm.get("mean_bp", ""),
                b_sex=cm.get("sex", ""), b_unrelated=cm.get("unrelated_set", ""),
                b_tv_guard=cm.get("tv_only_guard", ""),
                ov_all=oa_v, ov_tv=ot_v,
                r_all=f"{ra_v:.5f}", r_tv=f"{rt_v:.5f}",
                z_all=f"{za_v:.3f}", z_tv=f"{zt_v:.3f}",
            ))
        print(f"[Prior tail joint] MJ({len(mj_idx)}) x Akbari({len(ak_idx)}) pairs with z_all>=3.5 & z_tv>=1.5: {len(mj_cands)}", flush=True)

        write_tsv(
            args.out_dir / "prior_screen_subthreshold_tail.tsv",
            ["screen", "pool", "rank", "a", "b", "b_region", "b_mean_bp", "b_sex",
             "b_unrelated", "b_tv_guard", "ov_all", "ov_tv", "r_all", "r_tv",
             "z_all", "z_tv"],
            tail_rows,
        )

    print("Wrote prior audit tables to", args.out_dir, flush=True)


if __name__ == "__main__":
    main()
