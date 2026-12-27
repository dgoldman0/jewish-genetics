#!/usr/bin/env python3
"""Download and verify SI-45.SG HiSeq 4000 lane 1 (ERR3210452, 20.47 GB AWS S3 SRA Normalized)."""
from __future__ import annotations

import hashlib
import json
import subprocess
import sys
import time
from pathlib import Path

ARIA2C = str(Path.home() / "jewish-genetics/tools/mamba_bio/bin/aria2c")
URL = "https://sra-pub-run-odp.s3.amazonaws.com/sra/ERR3210452/ERR3210452"
EXP_BYTES = 20470780781
EXP_MD5 = "9fcbf417a656c941bf263427f8209ad8"

def main() -> None:
    out_dir = Path.home() / "jewish-genetics/historical_network/23_sidon_and_levant_trios/work/sra"
    out_dir.mkdir(parents=True, exist_ok=True)
    final = out_dir / "ERR3210452.sra"
    part = out_dir / "ERR3210452.sra.part"
    meta = out_dir / "ERR3210452.download.json"

    if final.exists() and final.stat().st_size == EXP_BYTES and meta.exists():
        print(f"Already downloaded and verified: {final}", flush=True)
        return

    t0 = time.time()
    ok = False
    for attempt in range(1, 16):
        cmd = [
            ARIA2C, "-x", "4", "-s", "4", "-k", "10M", "--file-allocation=none",
            "--max-tries=30", "--retry-wait=10", "--timeout=120", "--connect-timeout=30",
            "--lowest-speed-limit=1K", "--continue=true",
            "--summary-interval=120", "--console-log-level=warn",
            "-d", str(part.parent), "-o", part.name, URL,
        ]
        print(f"[attempt {attempt}] downloading {URL} -> {part}", flush=True)
        res = subprocess.run(cmd)
        ctrl = part.with_name(part.name + ".aria2")
        if res.returncode == 0 and part.exists() and not ctrl.exists():
            ok = True
            break
        print(f"[attempt {attempt}] rc={res.returncode}, ctrl_exists={ctrl.exists()}, retrying in 12s...", flush=True)
        time.sleep(12)

    if not ok:
        raise RuntimeError("aria2c failed to complete ERR3210452 after 15 attempts (preserving .part/.aria2)")

    sz = part.stat().st_size
    if sz != EXP_BYTES:
        raise RuntimeError(f"Size mismatch: got {sz}, expected {EXP_BYTES}")

    print(f"Download complete ({sz} bytes in {time.time()-t0:.1f}s). Computing MD5 + SHA-256...", flush=True)
    h_md5 = hashlib.md5()
    h_sha = hashlib.sha256()
    with part.open("rb") as f:
        for ch in iter(lambda: f.read(4 << 20), b""):
            h_md5.update(ch)
            h_sha.update(ch)
    got_md5 = h_md5.hexdigest()
    got_sha = h_sha.hexdigest()
    if got_md5 != EXP_MD5:
        raise RuntimeError(f"MD5 mismatch: got {got_md5}, expected {EXP_MD5}")

    part.rename(final)
    elapsed = time.time() - t0
    rec = {
        "run_accession": "ERR3210452",
        "sample_id": "SI-45.SG",
        "sample_accession": "ERS3189355",
        "study_accession": "ERP114192",
        "source": "aws_sra_normalized",
        "url": URL,
        "size_bytes": sz,
        "md5": got_md5,
        "sha256": got_sha,
        "elapsed_sec": round(elapsed, 1),
        "avg_mb_s": round(sz / 1e6 / max(elapsed, 1e-6), 2),
    }
    meta.write_text(json.dumps(rec, indent=2) + "\n")
    print(f"VERIFIED OK: {json.dumps(rec)}", flush=True)

if __name__ == "__main__":
    main()
