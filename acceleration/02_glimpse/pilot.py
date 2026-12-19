"""Controlled single-file chromosome 22 tests in a disposable copy of GLIMPSE2."""
import hashlib
import os
from pathlib import Path
import subprocess
import sys
import tempfile
from time import perf_counter

import numpy as np
from cyvcf2 import VCF

HERE = Path(__file__).resolve().parent
WORK, OUT = HERE/"work", HERE/"outputs"
PILOT = HERE.parent/"01_pilot"
sys.path.insert(0, str(PILOT))
from common import CACHE, HVAR, digest, metadata, read, require, source, write
from regions import BCF, CHUNKS, DEFAULT, PANEL, PHASE, prepare

PROGRAM = WORK/"build/phase/bin/GLIMPSE2_phase"
LIST = WORK/"one.txt"
REGIONS = (0, 6, 14)
REV = "698e2b0b2248c55e3dd012de06adc7392967579a"


def reference(i):
    region = CHUNKS.read_text().splitlines()[i].split()[2].replace(":", "_").replace("-", "_")
    return PANEL/f"glimpse2_ref/chr22/1000G_chr22_{region}.bin"


def setup():
    old = PILOT/"outputs/regions_inputs.tsv"
    manifest = {r["source"]: r for r in read(old)}
    rows = metadata()
    for p in (PHASE, BCF, CHUNKS, *map(reference, REGIONS)):
        item = manifest[str(p.relative_to(CACHE))]
        rows.append(source(p, item["accession"]))
    rows.append(source(DEFAULT, "PRJEB78863, ERR15663923", "run", "I33893.bam"))
    for r in rows:
        require(manifest[r["source"]] == dict(r, bytes=str(r["bytes"])), r["source"])
    rows.extend(source(f, "Regional control at 3171043", "repo")
                for f in (old, PILOT/"outputs/chunks.tsv", PILOT/"regions.py", PILOT/"common.py"))
    bam = WORK/"chr22.bam"
    n = prepare(DEFAULT, bam)
    require(n == 180053, "filtered read count")
    LIST.write_text(f"{bam}\t{HVAR}\n")
    rows.append(source(bam, "PRJEB78863, ERR15663923, 180053 reads", "slice", bam.name))
    write("data", rows, WORK)
    print(n, "reads", rows[-1]["sha256"])


def run(mode, i, dest, log, paired=False):
    packed = mode in ("packed", "combined", "direct")
    path = {"packed": "cpu", "combined": "paired"}.get(mode, mode)
    binary = PHASE if mode == "installed" else PROGRAM
    cmd = [binary, "--bam-list", LIST, "--reference", reference(i),
           "--output", dest, "--threads", "1"]
    env = dict(os.environ, PILOT_MODE=path, PILOT_PACK=str(int(packed)), PILOT_CHECK=str(int(paired)),
               PILOT_KERNEL=str(WORK/"blocks.hsaco"))
    with log.open("wb") as f:
        start = perf_counter()
        subprocess.run(cmd, env=env, stdout=f, stderr=subprocess.STDOUT, check=True)
        elapsed = perf_counter()-start
    lines = [s.split() for s in log.read_text().splitlines() if s.startswith("MEASURE ")]
    return elapsed, lines


def decoded(p):
    return hashlib.sha256(subprocess.check_output([BCF, "view", "-H", p])).hexdigest()


def test(mode, check):
    path = WORK/f"dev_{mode}.log"
    with tempfile.TemporaryDirectory(dir=WORK) as tmp:
        b = Path(tmp)/"test.bcf"
        elapsed, lines = run(mode, 0, b, path, check)
        print(mode, round(elapsed, 4), "seconds", decoded(b))
        print(len(lines), "calls", *lines[:4], sep="\n")
        if lines:
            v = np.array([list(map(float, line[1:])) for line in lines])
            print("sum", v.sum(0), "max", v.max(0))


if __name__ == "__main__":
    if sys.argv[1] == "setup":
        setup()
    elif sys.argv[1] == "dev":
        test(sys.argv[2], "check" in sys.argv)
    else:
        raise SystemExit("Expected setup or dev")
