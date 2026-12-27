#!/usr/bin/env python3
"""Stage 3C (runs on geekom, ~/jewish-genetics/.venv_haproh/bin/python):
Official imputation-free hapROH (Ringbauer et al. 2021) on SI-45.SG (lane 1, 7-bp masked
raw-BAM 1240k calls, ~653k sites) so endogamy/ROH is directly cross-checked against diploid GP-ROH.
"""
from __future__ import annotations

import csv
from pathlib import Path
import time

import h5py
import numpy as np
import pandas as pd
from hapsburg.PackagesSupport.hapsburg_run import hapsb_ind

HOME = Path.home()
STUDY = Path(__file__).resolve().parent
WORK = STUDY / "work/si45_haproh"
OUT = STUDY / "outputs"
PUB = HOME / "jewish-genetics/shared_public"
SI45_PIL = PUB / "derived_calls/sidon_erp114192/SI-45_lane1_raw_pileup.npz"
H5_35_DIR = PUB / "derived_calls/norwich_prjeb55223/ancibd_h5_35"
HAPROH_REF = PUB / "haproh_ref/1000g1240khdf5/all1240"


def decode_alleles(arr) -> list[str]:
    a = arr[:, 0] if arr.ndim > 1 else arr
    return [x.decode().upper() if isinstance(x, bytes) else str(x).upper() for x in a]


def write_packed_eigenstrat(base: Path, names: list[str], geno_mat: np.ndarray,
                            chrs: np.ndarray, cms: np.ndarray, bps: np.ndarray,
                            refs: list[str], alts: list[str]) -> None:
    base.parent.mkdir(parents=True, exist_ok=True)
    with base.with_suffix(".ind").open("w") as f:
        for nm in names:
            f.write(f"{nm}\tM\tSidon_Medieval\n")
    with base.with_suffix(".snp").open("w") as f:
        for i in range(len(bps)):
            f.write(f"snp_{i}\t{int(chrs[i])}\t{cms[i]:.6f}\t{int(bps[i])}\t{refs[i]}\t{alts[i]}\n")
    nind, nsnp = geno_mat.shape
    rlen = max(48, (nind + 3) // 4)
    header = f"GENO    {nind} {nsnp} 0 0".encode("ascii")
    header = header + b"\x00" * (rlen - len(header))
    mt = geno_mat.T
    bits = np.zeros((nsnp, rlen * 8), dtype=np.uint8)
    bits[:, 0:2 * nind:2] = (mt >> 1) & 1
    bits[:, 1:2 * nind:2] = mt & 1
    packed = np.packbits(bits, axis=1)
    with base.with_suffix(".geno").open("wb") as f:
        f.write(header)
        f.write(packed.tobytes())


def main() -> None:
    WORK.mkdir(parents=True, exist_ok=True)
    OUT.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    rng = np.random.default_rng(23045)
    pz = np.load(SI45_PIL)

    chrs_l, cms_l, bps_l, refs_l, alts_l, g_l = [], [], [], [], [], []
    for ch in range(1, 23):
        with h5py.File(str(HAPROH_REF / f"chr{ch}.hdf5"), "r") as hf, h5py.File(str(H5_35_DIR / f"ch{ch}.h5"), "r") as h35:
            pos = hf["variants/POS"][:].astype(np.int32)
            vmap = hf["variants/MAP"][:].astype(np.float64)
            ref = decode_alleles(hf["variants/REF"][:])
            alt = decode_alleles(hf["variants/ALT"][:])
            pos35 = h35["variants/POS"][:].astype(np.int32)
            ref35 = decode_alleles(h35["variants/REF"][:])
            alt35 = decode_alleles(h35["variants/ALT"][:])

        rc = pz[f"rc_{ch}"].astype(np.int32)
        ac = pz[f"ac_{ch}"].astype(np.int32)
        p35_map = {int(p): i for i, p in enumerate(pos35.tolist())}
        n = len(pos)
        g = np.full(n, 3, dtype=np.uint8)
        for i, p in enumerate(pos.tolist()):
            j = p35_map.get(p)
            if j is None:
                continue
            r_c, a_c = int(rc[j]), int(ac[j])
            dp = r_c + a_c
            if dp == 0:
                continue
            if ref[i] == ref35[j] and alt[i] == alt35[j]:
                g[i] = 2 if rng.random() < (r_c / dp) else 0
            elif ref[i] == alt35[j] and alt[i] == ref35[j]:
                g[i] = 2 if rng.random() < (a_c / dp) else 0

        chrs_l.append(np.full(n, ch, dtype=np.int16))
        cms_l.append(vmap)
        bps_l.append(pos)
        refs_l.extend(ref)
        alts_l.extend(alt)
        g_l.append(g)

    chrs = np.concatenate(chrs_l)
    cms = np.concatenate(cms_l)
    bps = np.concatenate(bps_l)
    gvec = np.concatenate(g_l)
    n_called = int((gvec != 3).sum())

    es_base = WORK / "si45_es"
    write_packed_eigenstrat(es_base, ["SI-45.SG"], gvec[None, :], chrs, cms, bps, refs_l, alts_l)
    print(f"[hapROH] Wrote SI-45.SG EIGENSTRAT ({n_called:,} / {len(gvec):,} called sites) in {time.time()-t0:.1f}s", flush=True)

    roh_out = WORK / "out"
    roh_out.mkdir(parents=True, exist_ok=True)
    hapsb_ind(
        iid="SI-45.SG", chs=range(1, 23), path_targets=str(es_base),
        h5_path1000g=str(HAPROH_REF / "chr"), meta_path_ref=str(HAPROH_REF / "meta_df_all.csv"),
        folder_out=str(roh_out), prefix_out="",
        e_model="haploid", p_model="Eigenstrat",
        readcounts=False, delete=False, output=False, save=True,
        logfile=False, combine=True, processes=11,
    )
    csv_path = roh_out / "SI-45.SG_roh_full.csv"
    df = pd.read_csv(csv_path) if csv_path.exists() else pd.DataFrame()
    lens = df["lengthM"].values.astype(float) * 100.0 if len(df) else np.array([], dtype=float)
    row = dict(
        sample_id="SI-45.SG", method="official_hapROH_rawBAM",
        n_called_1240k=n_called,
        n_segs_ge4=int((lens >= 4.0).sum()),
        sum_ge4_cm=round(float(lens[lens >= 4.0].sum()), 2),
        sum_ge8_cm=round(float(lens[lens >= 8.0].sum()), 2),
        sum_ge12_cm=round(float(lens[lens >= 12.0].sum()), 2),
        sum_ge20_cm=round(float(lens[lens >= 20.0].sum()), 2),
        max_cm=round(float(lens.max()), 2) if len(lens) else 0.0,
    )
    with (OUT / "stage3c_si45_haproh.tsv").open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(row.keys()), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerow(row)
    print("[hapROH] Result:", row, flush=True)


if __name__ == "__main__":
    main()
