#!/usr/bin/env python3
"""
Medieval Jewish Kinship Discovery & Pedigree Validation — Stage 4d chr9 Trio Audit (on geekom):
Formalizes the chr9: 82.02-90.13 Mb (10.57 cM) single-copy haplotype audit across
I12991.AG (709-880 calCE, Blatne Slovakia), I14904.AG (Erfurt-EU father, 10.57 cM),
and I13869.AG (Erfurt-EU daughter, 8.92 cM truncated by paternal crossover at 88.7 Mb):
  - Exact 1 cM diploid GP>=0.99 IBS0 ladder (chr9: 75-97 cM)
  - 3-way single-copy Mendelian test + LD-thinned GP-Cotterman IBD1 LLRs
  - Imputation-free raw AADR 2M pairwise & 3-way checks (all + TV), plus KBS19.SG (900-1200 CE Hungary)
  - 56-genome imputed ancient carrier screen & polarity-aligned H_chr9* allele export for modern checks

Outputs:
  - outputs/stage4d_chr9_1cm_ladder.tsv
  - outputs/stage4d_chr9_trio_summary.tsv
  - outputs/stage4d_chr9_ancient_carriers.tsv
  - work/stage4d/h_chr9_pinned_codes.tsv  (compact intermediate for local modern-panel carrier check)
"""
from __future__ import annotations

import math
from pathlib import Path
import h5py
import numpy as np
import pandas as pd

HOME = Path.home()
HERE = Path(__file__).resolve().parent
OUT = HERE / "outputs"
WORK = HERE / "work" / "stage4d"
OUT.mkdir(parents=True, exist_ok=True)
WORK.mkdir(parents=True, exist_ok=True)

TE32_DIR = HOME / "jewish-genetics" / "tarrega_erfurt_kinship" / "03_diploid_imputation_ancibd" / "work" / "ancibd_h5"
S4B_DIR = HERE / "work" / "stage4b" / "imputed_npz"
S4D_DIR = WORK / "imputed_npz"
HIST_NPZ = HERE / "work" / "medieval_jewish_and_hist_2m.npz"
AADR_SNP = HOME / "jewish-genetics" / "shared_public" / "v66.p1_2M_compatibility.aadr.patch.PUB.snp"


def pair_ibs0(g1: np.ndarray, g2: np.ndarray, m: np.ndarray) -> tuple[int, int]:
    b = m & (g1.max(1) >= 0.99) & (g2.max(1) >= 0.99)
    o = b & (((g1[:, 0] >= 0.99) & (g2[:, 2] >= 0.99)) | ((g1[:, 2] >= 0.99) & (g2[:, 0] >= 0.99)))
    return int(o.sum()), int(b.sum())


def ibd1_llr(gu: np.ndarray, gv: np.ndarray, af: np.ndarray, cm: np.ndarray, mask: np.ndarray, eps: float = 0.005) -> tuple[int, float]:
    keep = mask & (af >= 0.05) & (af <= 0.95) & (gu.max(1) >= 0.90) & (gv.max(1) >= 0.90)
    idx = np.flatnonzero(keep)
    sel = [0]
    last = float(cm[idx[0]])
    for k in range(1, idx.size):
        if float(cm[idx[k]]) - last >= 0.05:
            sel.append(k)
            last = float(cm[idx[k]])
    idx = idx[np.array(sel)]
    p = np.clip(af[idx].astype(float), 0.05, 0.95)
    q = 1.0 - p
    u = gu[idx].astype(float)
    v = gv[idx].astype(float)
    g0 = np.stack([q * q, 2.0 * p * q, p * p], axis=1)
    l0 = np.maximum(np.sum(u * g0, 1) * np.sum(v * g0, 1), 1e-18)
    M1 = np.zeros((idx.size, 3, 3))
    M1[:, 0, 0] = q**3; M1[:, 0, 1] = q**2 * p; M1[:, 1, 0] = q**2 * p
    M1[:, 1, 1] = p * q; M1[:, 1, 2] = p**2 * q; M1[:, 2, 1] = p**2 * q; M1[:, 2, 2] = p**3
    M0 = g0[:, :, None] * g0[:, None, :]
    l1 = np.maximum(np.einsum("mi,mij,mj->m", u, (1.0 - eps) * M1 + eps * M0, v), 1e-18)
    return int(idx.size), float(np.sum(np.log(l1) - np.log(l0)))


def main() -> None:
    off = sum(h5py.File(str(TE32_DIR / f"ch{c}.h5"), "r")["variants/POS"].shape[0] for c in range(1, 9))
    with h5py.File(str(TE32_DIR / "ch9.h5"), "r") as sf:
        s32 = [x.decode() if isinstance(x, bytes) else str(x) for x in sf["samples"][:]]
        pos = sf["variants/POS"][:]
        vmap = sf["variants/MAP"][:]
        af = sf["variants/AF_ALL"][:]
        ref = sf["variants/REF"][:].astype(str)
        alt = sf["variants/ALT"][:].astype(str)
        gp32 = sf["calldata/GP"][:]
    cm = vmap.astype(np.float64) * 100.0
    if cm.max() > 1000.0:
        cm /= 100.0
    n9 = pos.size

    with np.load(str(S4D_DIR / "I12991.AG.npz")) as z:
        gp_12 = z["gp"][off : off + n9]
    i14 = s32.index("I14904.AG")
    i13 = s32.index("I13869.AG")
    gp_14 = gp32[:, i14, :]
    gp_13 = gp32[:, i13, :]

    # 1. 1 cM ladder across chr9: 75-97 cM
    ladder = []
    for c0 in range(75, 97):
        m = (cm >= c0) & (cm < c0 + 1)
        if not m.any():
            continue
        idx = np.flatnonzero(m)
        o1, n1 = pair_ibs0(gp_12, gp_14, m)
        o2, n2 = pair_ibs0(gp_12, gp_13, m)
        o3, n3 = pair_ibs0(gp_14, gp_13, m)
        ladder.append({
            "cm_start": c0, "cm_end": c0 + 1,
            "start_bp": int(pos[idx[0]]), "end_bp": int(pos[idx[-1]]),
            "i12991_i14904_opp": o1, "i12991_i14904_n": n1, "i12991_i14904_ibs0": round(o1 / max(1, n1), 5),
            "i12991_i13869_opp": o2, "i12991_i13869_n": n2, "i12991_i13869_ibs0": round(o2 / max(1, n2), 5),
            "i14904_i13869_opp": o3, "i14904_i13869_n": n3, "i14904_i13869_ibs0": round(o3 / max(1, n3), 5),
        })
    pd.DataFrame(ladder).to_csv(OUT / "stage4d_chr9_1cm_ladder.tsv", sep="\t", index=False)

    # 2. 3-way single-copy Mendelian test + LD-thinned LLRs + raw AADR checks + recombination clock
    ov = (pos >= 82_120_667) & (pos <= 88_700_000) & (af >= 0.05) & (af <= 0.95)
    c99 = ov & (gp_12.max(1) >= 0.99) & (gp_14.max(1) >= 0.99) & (gp_13.max(1) >= 0.99)
    gA = gp_12[c99].argmax(1); gB = gp_14[c99].argmax(1); gC = gp_13[c99].argmax(1)
    opp_any = int((((gA == 0) & (gB == 2)) | ((gA == 2) & (gB == 0)) | ((gA == 0) & (gC == 2)) | ((gA == 2) & (gC == 0)) | ((gB == 0) & (gC == 2)) | ((gB == 2) & (gC == 0))).sum())
    n_2h1h = sum(int((((gA == x) & (gB == x) & (gC == 1)) | ((gA == x) & (gC == x) & (gB == 1)) | ((gB == x) & (gC == x) & (gA == 1))).sum()) for x in (0, 2))
    n_3het = int(((gA == 1) & (gB == 1) & (gC == 1)).sum())
    n_ld14, llr14 = ibd1_llr(gp_12, gp_14, af, cm, (pos >= 82_015_733) & (pos <= 90_133_726))
    n_ld13, llr13 = ibd1_llr(gp_12, gp_13, af, cm, (pos >= 82_120_667) & (pos <= 88_700_000))

    # Genome-wide parent-offspring IBS0 check for I14904 x I13869
    po_n = po_i0 = 0
    for ch in range(1, 23):
        with h5py.File(str(TE32_DIR / f"ch{ch}.h5"), "r") as sf:
            a = sf["calldata/GP"][:, i14, :]
            b = sf["calldata/GP"][:, i13, :]
        both = (a.max(1) >= 0.99) & (b.max(1) >= 0.99)
        opp = ((a[:, 0] >= 0.99) & (b[:, 2] >= 0.99)) | ((a[:, 2] >= 0.99) & (b[:, 0] >= 0.99))
        po_n += int(both.sum()); po_i0 += int(opp.sum())

    # Raw AADR 2M checks (I12991, I14904, I13869, KBS19.SG)
    with np.load(str(HIST_NPZ), allow_pickle=True) as z:
        gids = [str(x) for x in z["genetic_id"]]
        packed = z["packed_mat"]
        a_chr = z["chrom"].astype(np.int16); a_bp = z["bp37"].astype(np.int32); a_tv = z["is_tv"].astype(bool)

    def unpack(gid: str) -> np.ndarray:
        idx = gids.index(gid); b = packed[idx]; buf = np.empty(b.size * 4, np.uint8)
        buf[0::4] = (b >> 6) & 3; buf[1::4] = (b >> 4) & 3; buf[2::4] = (b >> 2) & 3; buf[3::4] = b & 3
        return buf[: a_chr.size]

    r_map = {g: unpack(g) for g in ("I12991.AG", "I14904.AG", "I13869.AG", "KBS19.SG")}
    clean = ~(((a_chr == 6) & (a_bp >= 25_000_000) & (a_bp <= 35_000_000)) | ((a_chr == 8) & (a_bp >= 7_000_000) & (a_bp <= 13_000_000)))
    in_full = (a_chr == 9) & (a_bp >= 82_015_733) & (a_bp <= 90_133_726)
    in_ov = (a_chr == 9) & (a_bp >= 82_120_667) & (a_bp <= 88_700_000)

    def raw_pair(u: str, v: str, mreg: np.ndarray) -> dict:
        g1, g2 = r_map[u], r_map[v]
        val = clean & ((g1 == 0) | (g1 == 2)) & ((g2 == 0) | (g2 == 2))
        mm = g1 != g2
        out = {}
        for k, tm in (("all", np.ones_like(a_tv)), ("tv", a_tv)):
            mi = val & tm & mreg; mo = val & tm & (~mreg)
            ni = int(mi.sum()); pi = float(mm[mi].mean()); po = float(mm[mo].mean())
            out[f"n_{k}"] = ni; out[f"rat_{k}"] = round(pi / po, 4)
            out[f"z_{k}"] = round((po - pi) / math.sqrt(po * (1.0 - po) / ni), 2)
        return out

    # Recombination clock (midpoint 817 -> 1344 CE, delta_g = 19.0 gen, L = 10.568 cM)
    Gs = np.arange(0, 61, dtype=float)
    Ms = 2.0 * Gs + 19.0
    L_m = 0.105677
    w_exp = Ms * np.exp(-Ms * L_m); w_exp /= w_exp.sum()
    w_gam = (Ms**2) * np.exp(-Ms * L_m); w_gam /= w_gam.sum()
    q_exp = [int(Gs[np.searchsorted(np.cumsum(w_exp), q)]) for q in (0.025, 0.50, 0.975)]
    q_gam = [int(Gs[np.searchsorted(np.cumsum(w_gam), q)]) for q in (0.025, 0.50, 0.975)]

    srows = [
        {"metric": "parent_offspring_gw_ibs0", "value": f"{po_i0}/{po_n}", "detail": f"rate={po_i0/po_n:.5f} (I14904 father -> I13869 daughter)"},
        {"metric": "trio_3way_opp_hom_ov", "value": f"{opp_any}/{int(c99.sum())}", "detail": f"2hom1het={n_2h1h}, all3het={n_3het}, forbidden_cyclic={n_2h1h+n_3het} ({100*(n_2h1h+n_3het)/int(c99.sum()):.1f}%)"},
        {"metric": "ld_ibd1_llr_i12991_i14904", "value": f"{llr14:.2f}", "detail": f"n_ld={n_ld14} (chr9:82.02-90.13 Mb, 10.57 cM, 332.2 SNPs/cM)"},
        {"metric": "ld_ibd1_llr_i12991_i13869", "value": f"{llr13:.2f}", "detail": f"n_ld={n_ld13} (chr9:82.12-88.70 Mb, 8.92 cM, 326.0 SNPs/cM)"},
        {"metric": "clock_exp_G_before_I12991", "value": f"{q_exp[1]}", "detail": f"95% CI {q_exp[0]}-{q_exp[2]} gen => MRCA ~{817-28*q_exp[1]} CE (CI {817-28*q_exp[2]}-{817-28*q_exp[0]} CE)"},
        {"metric": "clock_gamma2_G_before_I12991", "value": f"{q_gam[1]}", "detail": f"95% CI {q_gam[0]}-{q_gam[2]} gen => MRCA ~{817-28*q_gam[1]} CE (CI {817-28*q_gam[2]}-{817-28*q_gam[0]} CE)"},
    ]
    for lbl, u, v, mreg in [
        ("raw_i12991_i14904", "I12991.AG", "I14904.AG", in_full),
        ("raw_i12991_i13869", "I12991.AG", "I13869.AG", in_ov),
        ("raw_kbs19_i14904", "KBS19.SG", "I14904.AG", in_full),
        ("raw_kbs19_i13869", "KBS19.SG", "I13869.AG", in_ov),
        ("raw_kbs19_i12991", "KBS19.SG", "I12991.AG", in_full),
    ]:
        rp = raw_pair(u, v, mreg)
        srows.append({"metric": lbl, "value": f"{rp['rat_all']}/{rp['rat_tv']}", "detail": f"ALL n={rp['n_all']} Z={rp['z_all']:+.2f}; TV n={rp['n_tv']} Z={rp['z_tv']:+.2f}"})
    pd.DataFrame(srows).to_csv(OUT / "stage4d_chr9_trio_summary.tsv", sep="\t", index=False)

    # 3. 56-genome ancient carrier screen on H_chr9* (82.12-88.70 Mb)
    ov_all = (pos >= 82_120_667) & (pos <= 88_700_000)
    pin0 = ov_all & (((gp_12[:, 0] >= 0.99) | (gp_14[:, 0] >= 0.99) | (gp_13[:, 0] >= 0.99)) & ~((gp_12[:, 2] >= 0.99) | (gp_14[:, 2] >= 0.99) | (gp_13[:, 2] >= 0.99)))
    pin2 = ov_all & (((gp_12[:, 2] >= 0.99) | (gp_14[:, 2] >= 0.99) | (gp_13[:, 2] >= 0.99)) & ~((gp_12[:, 0] >= 0.99) | (gp_14[:, 0] >= 0.99) | (gp_13[:, 0] >= 0.99)))

    crows = []
    def add_carrier(gid: str, panel: str, gmat: np.ndarray) -> None:
        nc = int(((pin0 | pin2) & (gmat.max(1) >= 0.99)).sum())
        inc = int(((pin0 & (gmat[:, 2] >= 0.99)) | (pin2 & (gmat[:, 0] >= 0.99))).sum())
        crows.append({"genetic_id": gid, "panel": panel, "n_pinned_called": nc, "n_incomp": inc, "incomp_rate": round(inc / max(1, nc), 5)})

    for j, sid in enumerate(s32):
        add_carrier(sid, "te32_medieval_jewish", gp32[:, j, :])
    for p in sorted(S4B_DIR.glob("*.npz")):
        with np.load(str(p)) as z:
            add_carrier(p.stem, "stage4b_roman_la_em", z["gp"][off : off + n9])
    for p in sorted(S4D_DIR.glob("*.npz")):
        with np.load(str(p)) as z:
            add_carrier(p.stem, "stage4d_queue_b", z["gp"][off : off + n9])
    pd.DataFrame(crows).sort_values("incomp_rate").to_csv(OUT / "stage4d_chr9_ancient_carriers.tsv", sep="\t", index=False)

    # 4. Export compact polarity-aligned H_chr9* (81.0-90.5 Mb) + I14904/I13869/I12991 GP>=0.99 calls for local modern check
    ov_pad = (pos >= 80_000_000) & (pos <= 95_000_000)
    bp_to_i = {int(pos[i]): i for i in np.flatnonzero(ov_pad)}
    a1, a2 = {}, {}
    with open(str(AADR_SNP)) as f:
        for ln in f:
            p = ln.split()
            if len(p) >= 6 and p[1] == "9":
                bp = int(p[3])
                if bp in bp_to_i:
                    a1[bp] = p[4].upper(); a2[bp] = p[5].upper()
    prows = []
    for bp, i in sorted(bp_to_i.items()):
        if bp not in a1:
            continue
        r_b, al_b = ref[i], alt[i]
        # map h5 (0=REF/REF, 1=HET, 2=ALT/ALT) to AADR (2=A1/A1, 1=HET, 0=A2/A2)
        if a1[bp] == r_b and a2[bp] == al_b:
            flip = True
        elif a1[bp] == al_b and a2[bp] == r_b:
            flip = False
        else:
            continue
        def call99(gp_row: np.ndarray) -> int:
            if gp_row.max() < 0.99:
                return 3
            g = int(gp_row.argmax())
            return (2 - g) if flip else g
        h_pin = -1
        if pin0[i]:
            h_pin = 2 if flip else 0
        elif pin2[i]:
            h_pin = 0 if flip else 2
        prows.append((bp, round(float(cm[i]), 4), h_pin, call99(gp_12[i]), call99(gp_14[i]), call99(gp_13[i])))
    pd.DataFrame(prows, columns=["bp37", "cm", "h_chr9_aadr", "i12991_aadr", "i14904_aadr", "i13869_aadr"]).to_csv(
        WORK / "h_chr9_pinned_codes.tsv", sep="\t", index=False
    )
    print(f"Exported chr9 trio summary ({len(srows)} metrics), ladder ({len(ladder)} cM bins), {len(crows)} ancient carriers, and {len(prows)} padded chr9 sites.")


if __name__ == "__main__":
    main()
