"""Make replayable per-run read counts on GEEKOM, one public run at a time."""
import json
import subprocess as sp
import sys
import time

import numpy as np
import pysam

from common import (BIN, HERE, TMP, CACHE, ROOT, FASTA, CAT, REGIONS, REQUIRED, panels,
                    reads, record, sha, site_grid)
from sources import RUNS, ORIGINAL, download

SAM = BIN / "samtools"
DUMP = ROOT / "tools/mamba_sra/bin/sam-dump"
LENGTHS = {1: 249250621, 2: 243199373}


def pipe(*commands):
    procs = []
    for i, cmd in enumerate(commands):
        prev = procs[-1].stdout if i else None
        procs.append(sp.Popen(cmd, stdin=prev, stdout=sp.PIPE if i+1 < len(commands) else None))
        if prev:
            prev.close()
    rc = [p.wait() for p in procs]
    if any(rc):
        raise RuntimeError(f"Read pipeline returned {rc}")


def make_bam(raw, key):
    ch, lo, hi = REGIONS[key]
    bam = TMP / f"{raw.name}.{key}.bam"
    sort = [SAM, "sort", "-m", "384M", "-@", "2", "-o", bam, "-"]
    view = [SAM, "view", "-u", "-F", "3844", "-q", "30"]
    if raw.suffix == ".sra":
        name, length = reads.sra_contig_name(raw, ch)
        if length != LENGTHS[ch]:
            raise ValueError(f"Wrong build in {raw.name}")
        pipe([DUMP, "--header", "--aligned-region", f"{name}:{lo}-{hi}", raw],
             view + ["-"], sort)
    elif raw.suffix == ".bam":
        sp.run([SAM, "index", raw], check=True)
        with pysam.AlignmentFile(str(raw)) as f:
            name = str(ch) if str(ch) in f.references else f"chr{ch}"
        pipe(view + [raw, f"{name}:{lo}-{hi}"], sort)
    else:
        # The Tàrrega WGS run is single-end. Deduplicate after mapping and sorting.
        tmp = TMP / f"{raw.name}.sorted.bam"
        pipe([BIN / "bwa", "mem", "-t", "6", FASTA, raw], view + ["-"],
             [SAM, "sort", "-m", "384M", "-@", "2", "-o", tmp, "-"])
        sp.run([SAM, "markdup", "-r", tmp, bam], check=True)
    sp.run([SAM, "quickcheck", bam], check=True)
    sp.run([SAM, "index", bam], check=True)
    with pysam.AlignmentFile(str(bam)) as f:
        for c in (1, ch):
            name = str(c) if str(c) in f.references else f"chr{c}"
            if f.get_reference_length(name) != LENGTHS[c]:
                raise ValueError(f"Not GRCh37 for {raw.name}")
        if f.mapped == 0:
            raise ValueError(f"No aligned reads in {raw.name}")
    return bam


def prepare(who, grids, original=False):
    target = CACHE / f"{who}.npz"
    meta = target.with_suffix(".json")
    if meta.exists():
        saved = json.loads(meta.read_text())
        if not target.exists() or sha(target) != saved["counts"]["sha256"]:
            raise ValueError(f"Archived count mismatch {target}")
        print("Reusing", target)
        return
    raw, origin = download(who, original)
    files = [raw]
    arrays = {}
    sources = []
    for key in REQUIRED[who]:
        ch = REGIONS[key][0]
        if key not in grids:
            grids[key] = site_grid(key)
        grid = grids[key]
        sources.append(record("1000 Genomes GRCh37", panels.KG_REF_DIR / f"ALL.chr{ch}.biallelic_snps.bcf"))
        bam = make_bam(raw, key)
        files += [bam, bam.with_suffix(".bam.bai")]
        arrays.update({key + "_" + k: v for k, v in grid.items()})
        for trim in ([7] if who == CAT else [2, 7]):
            r, a, stats = reads.count_bam_reads_at_sites(bam, ch, grid, trim)
            print(who, key, trim, stats)
            if stats["cov_sites"] < 1000:
                raise ValueError("Insufficient sites in source slice")
            arrays[f"{key}_t{trim}"] = np.stack([r,a])
    temp = CACHE / f"{who}.tmp.npz"
    np.savez_compressed(temp, **arrays)
    with np.load(temp, allow_pickle=False) as z:
        if any(not np.array_equal(z[k], x) for k,x in arrays.items()):
            raise ValueError("Failed readback")
    if target.exists() and sha(target) != sha(temp):
        raise ValueError(f"Refusing to replace {target}")
    temp.replace(target)
    if who == CAT:
        files.append(TMP / f"{raw.name}.sorted.bam")
        sources.append(record("hs37d5", FASTA))
    if original:
        files.append(raw.with_suffix(".bam.bai"))
    info = dict(origin=origin, counts=record("read counts "+who, target), build="GRCh37",
                windows={k:REGIONS[k] for k in REQUIRED[who]}, sources=sources,
                recipe={p.name:sha(p) for p in [HERE/"sources.py", HERE/"prepare.py", HERE/"common.py",
                                               HERE.parent/"23_sidon_and_levant_trios"/"stage1b_offpanel_read_checks.py"]})
    meta.write_text(json.dumps(info, indent=2)+"\n")
    if json.loads(meta.read_text())["counts"]["sha256"] != sha(target):
        raise ValueError("Count archive verification failed")
    print("Verified", target, info["counts"])
    for file in files:
        if file.parent != TMP:
            raise ValueError("Unexpected work path")
        file.unlink()


if __name__ == "__main__":
    start = time.monotonic()
    CACHE.mkdir(parents=True, exist_ok=True)
    grids = {}
    for person in (sys.argv[1:] or RUNS):
        if person.endswith(":bam"):
            if person[:-4] not in ORIGINAL:
                raise ValueError(person)
            prepare(person[:-4], grids, original=True)
        else:
            prepare(person, grids)
        print("Elapsed seconds", round(time.monotonic()-start, 1))
