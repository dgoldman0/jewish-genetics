"""Build GLIMPSE2 v2.1.0 binary split reference panels for 1000 Genomes Phase 3 GRCh37
(chr1-22 + chrX non-PAR) on geekom. Ensures AC/AN INFO tags exist first.
"""
from __future__ import annotations

import os
import subprocess
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

HOME = Path.home()
BIO_BIN = HOME / "jewish-genetics" / "tools" / "mamba_bio" / "bin"
BCFTOOLS = str(BIO_BIN / "bcftools")
GLIMPSE_DIR = HOME / "jewish-genetics" / "tools" / "glimpse2"
G_CHUNK = str(GLIMPSE_DIR / "GLIMPSE2_chunk_static")
G_SPLIT = str(GLIMPSE_DIR / "GLIMPSE2_split_reference_static")

PANEL_DIR = HOME / "jewish-genetics" / "shared_public" / "refs" / "1000g_phase3_b37"
GMAP_DIR = PANEL_DIR / "gmaps"
REF_BIN_DIR = PANEL_DIR / "glimpse2_ref"
CHUNKS_DIR = PANEL_DIR / "glimpse2_chunks"
REF_BIN_DIR.mkdir(parents=True, exist_ok=True)
CHUNKS_DIR.mkdir(parents=True, exist_ok=True)


def run_cmd(cmd: list[str] | str, shell: bool = False):
    subprocess.run(cmd, shell=shell, check=True, stdout=subprocess.DEVNULL, stderr=subprocess.PIPE)


def has_ac_an(bcf: Path) -> bool:
    out = subprocess.check_output([BCFTOOLS, "view", "-h", str(bcf)], text=True)
    return ("##INFO=<ID=AC," in out) and ("##INFO=<ID=AN," in out)


def process_chr(ch: str):
    t0 = time.time()
    bcf = PANEL_DIR / f"ALL.chr{ch}.biallelic_snps.bcf"
    gmap = GMAP_DIR / f"chr{ch}.b37.gmap.gz"
    done_flag = REF_BIN_DIR / f"chr{ch}.split.done"
    if done_flag.exists():
        print(f"[chr{ch}] Already split, skipping.", flush=True)
        return

    # 1. Add AC/AN INFO tags if absent
    if not has_ac_an(bcf):
        tmp_bcf = PANEL_DIR / f"ALL.chr{ch}.acan.tmp.bcf"
        run_cmd([BCFTOOLS, "+fill-tags", str(bcf), "-Ob", "-o", str(tmp_bcf), "--threads", "2", "--", "-t", "AC,AN"])
        tmp_bcf.replace(bcf)
        run_cmd([BCFTOOLS, "index", "-f", str(bcf)])
        print(f"[chr{ch}] Added AC/AN tags ({time.time()-t0:.0f}s).", flush=True)

    # 2. Chunk chromosome sequentially (non-PAR for chrX)
    region = "X:2699521-154931044" if ch == "X" else ch
    chunks_txt = CHUNKS_DIR / f"chunks_chr{ch}.txt"
    if not chunks_txt.exists():
        run_cmd([
            G_CHUNK, "--input", str(bcf), "--region", region,
            "--map", str(gmap), "--sequential",
            "--output", str(chunks_txt), "--threads", "2",
        ])

    lines = [ln.strip().split("\t") for ln in chunks_txt.read_text().splitlines() if ln.strip()]
    chr_out_dir = REF_BIN_DIR / f"chr{ch}"
    chr_out_dir.mkdir(parents=True, exist_ok=True)

    # 3. Split binary reference per chunk
    for parts in lines:
        irg = parts[2]
        org = parts[3]
        out_prefix = chr_out_dir / f"1000G_chr{ch}"
        # GLIMPSE2_split_reference appends _<chr>_<start>_<end>.bin
        irg_clean = irg.replace(":", "_").replace("-", "_")
        expected_bin = chr_out_dir / f"1000G_chr{ch}_{irg_clean}.bin"
        if expected_bin.exists():
            continue
        run_cmd([
            G_SPLIT, "--reference", str(bcf), "--map", str(gmap),
            "--input-region", irg, "--output-region", org,
            "--output", str(out_prefix), "--threads", "2",
        ])

    done_flag.write_text(f"chunks={len(lines)}\n")
    print(f"[chr{ch}] Built {len(lines)} GLIMPSE2 binary chunks in {(time.time()-t0)/60:.1f} min.", flush=True)


def main():
    t0 = time.time()
    chrs = [str(c) for c in range(1, 23)] + ["X"]
    with ThreadPoolExecutor(max_workers=6) as ex:
        futs = {ex.submit(process_chr, c): c for c in chrs}
        for fut in as_completed(futs):
            fut.result()
    print(f"All 23 GLIMPSE2 binary reference panels built in {(time.time()-t0)/60:.1f} min.", flush=True)


if __name__ == "__main__":
    main()
