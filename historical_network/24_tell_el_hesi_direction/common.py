"""Fixed windows, archived public calls and compact tables on the analysis host."""
import csv
from pathlib import Path
import sys

import h5py
import numpy as np

from sources import ROOT, HERE, BIN, TMP, CACHE, HESI, ERF, GR21, CAT, SYR, sha

PREV = HERE.parent / "23_sidon_and_levant_trios"
S22 = HERE.parent / "22_levant_medieval_jewish_geva"
DISCOVERY = ROOT.parent / "genetic-network-discovery"
sys.path[:0] = [str(PREV), str(DISCOVERY)]
import stage1a_trios_and_sidon_2m as panels
import stage1b_offpanel_read_checks as reads

OUT = HERE / "outputs"
TMP.mkdir(exist_ok=True)
reads.WORK = TMP
SIS, SID = "I11094.AG", "SI-45.SG"
SID_DIR = panels.PUB / "derived_calls/sidon_erp114192/ancibd_h5"
FASTA = panels.PUB / "refs/hs37d5/hs37d5.fa"
WINDOWS = {
    "1q": (1, 244266817, 245490691),
    "1q_full": (1, 243686913, 245647361),
    "2p": (2, 7646362, 9324811),
    "2q": (2, 236209397, 240114137),
    "2q_core": (2, 236979552, 239463148),
}
TESTS = {
    "1q": [(HESI, ERF), (SYR, ERF), (HESI, SYR)],
    "1q_full": [(HESI, ERF)],
    "2p": [(HESI, ERF)],
    "2q": [(HESI, CAT)],
    "2q_core": [(HESI, GR21), (HESI, CAT), (CAT, GR21)],
}
REGIONS = {"1": (1, 210000000, 249000000), "2p": (2, 1000000, 33000000),
           "2q": (2, 185000000, 243000000)}
REQUIRED = {HESI: ("1", "2p", "2q"), ERF: ("1", "2p"), SYR: ("1",),
            GR21: ("2q",), CAT: ("2q",)}


def emit(name, rows):
    OUT.mkdir(exist_ok=True)
    if not rows:
        raise ValueError(f"No rows for {name}")
    with (OUT / (name + ".tsv")).open("w", newline="") as f:
        w = csv.DictWriter(f, list(rows[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def record(source, path):
    return dict(source=source, file=path.name, size=path.stat().st_size, sha256=sha(path))


def panel_positions(ch):
    with np.load(panels.MJ_PACKED_2M, allow_pickle=False) as z:
        positions = set(z["bp37"][z["chrom"] == ch].tolist())
    with np.load(panels.RAW_ANC10_NPZ, allow_pickle=False) as z:
        positions.update(z["bp"][z["chrom"] == ch].tolist())
    for folder in [panels.H5_35_DIR, panels.S52_H5_DIR]:
        with h5py.File(folder / f"ch{ch}.h5") as f:
            positions.update(f["variants/POS"][:].tolist())
    return positions


def site_grid(key):
    ch, lo, hi = REGIONS[key]
    grid = reads.load_1000g_sites(ch, lo, hi, panel_positions(ch))
    if len(grid["pos"]) < 50000 or not np.all(np.diff(grid["pos"]) > 0):
        raise ValueError(f"Incomplete or unordered marker set for {key}")
    return grid


def align(d, ch, pos, ref, alt):
    """Map public unphased draws to the REF/ALT orientation. Missing is 2."""
    idx = np.flatnonzero(d["chrom"] == ch)
    bp = d["bp"][idx]
    if np.any(np.diff(bp) <= 0):
        raise ValueError("2M position order")
    j = np.searchsorted(bp, pos).clip(max=len(bp)-1)
    i = idx[j]
    same = (bp[j] == pos) & (d["a1"][i] == ref) & (d["a2"][i] == alt)
    swap = (bp[j] == pos) & (d["a1"][i] == alt) & (d["a2"][i] == ref)
    calls = {}
    for who, g in d["raw_2m"].items():
        x = g[i]
        valid = (same | swap) & ((x == 0) | (x == 2))
        calls[who] = np.where(valid, (x == 2) == swap, 2).astype(np.uint8)
    return calls, int(same.sum()), int(swap.sum())
