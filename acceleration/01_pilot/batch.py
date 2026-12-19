"""Timing controls for GLIMPSE2 batch size. The four files are technical read subsets."""
import argparse
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor
from contextlib import ExitStack
import hashlib
import re
import subprocess
import tempfile
from time import perf_counter as clock

import numpy as np
import pysam
from cyvcf2 import VCF

from common import BAM_SHA, CACHE, OUT, WORK, Path, digest, metadata, read, require, write
from regions import CHUNKS, PANEL, PHASE, DEFAULT, BCF, prepare

LABELS = ("load100", "load75", "load50", "load25")
N = 12
CELLS = ((1, 2), (4, 2), (1, 1), (4, 1))


def split(bam, tmp):
    require(digest(bam) == BAM_SHA, "alignment changed")
    metadata()
    paths = [tmp/f"{name}.bam" for name in LABELS]
    total = prepare(bam, paths[0])
    counts = [0]*4
    with ExitStack() as ctx:
        f = ctx.enter_context(pysam.AlignmentFile(paths[0], "rb"))
        dest = [ctx.enter_context(pysam.AlignmentFile(p, "wb", template=f)) for p in paths[1:]]
        for i, r in enumerate(f):
            for j in range(4-i%4):
                if j:
                    dest[j-1].write(r)
                counts[j] += 1
    require(counts[0] == total, "slicing")
    for p in paths[1:]:
        pysam.index(str(p))
    write("loads", [dict(workload=name, reads=n, sha256=digest(p))
                    for name, n, p in zip(LABELS, counts, paths, strict=True)])
    return paths


def decode(file, n):
    v = VCF(str(file))
    names = v.samples
    require(n == len(names), "list size")
    maximum = 150000
    gt = np.empty((maximum, n, 3), np.int16)
    gp = np.empty((maximum, n, 3), np.float32)
    tv = np.zeros(maximum, bool)
    fingerprint = hashlib.sha256()
    changes = {"AC", "CA", "GT", "TG", "AT", "TA", "CG", "GC"}
    length = 0
    for i, site in enumerate(v):
        alt = site.ALT
        fingerprint.update(f"{site.CHROM}:{site.POS}:{site.REF}:{','.join(alt)}\n".encode())
        tv[i] = len(alt) == 1 and site.REF+alt[0] in changes
        gt[i] = site.genotype.array()
        gp[i] = site.format("GP")
        length += 1
    v.close()
    require(length > 0, "empty chunk")
    return fingerprint.digest(), tv[:length], {name: (gt[:length, k].copy(), gp[:length, k].copy())
                                             for k, name in enumerate(names)}


def audit_region(args):
    folder, size, region = args
    index, samples = None, {}
    for j in range(0, 4, size):
        keys, mask, records = decode(folder/f"r{region}_{j}.bcf", size)
        if index is None:
            index, tv = keys, mask
        require(keys == index and np.array_equal(mask, tv), "marker grid")
        samples.update(records)
    require(set(samples) == set(LABELS), "technical labels")
    result = []
    for name in LABELS:
        path = folder.parent/f"initial_{region}_{name}.npz"
        gt, gp = samples[name]
        if folder.name == "trial1":
            np.savez(path, gt=gt, gp=gp, index=np.frombuffer(index, dtype="u1"))
        with np.load(path) as src:
            require(src["index"].tobytes() == index, "marker order")
            ref, base = src["gt"], src["gp"]
        require(np.isfinite(gp).all(), "invalid genotype probabilities")
        diff = {"phased": (gt != ref).any(axis=1),
                "unordered": (np.sort(gt[:, :2], axis=1) != np.sort(ref[:, :2], axis=1)).any(axis=1),
                "probabilities": (gp != base).any(axis=1),
                "confidence": (gp.max(axis=1) >= .99) != (base.max(axis=1) >= .99)}
        for label, mask in [("all", slice(None)), ("tv", tv)]:
            h = hashlib.sha256(index+gt[mask].tobytes()+gp[mask].tobytes()).hexdigest()
            result.append(dict(region=region, workload=name, markers=label, sites=len(gt[mask]),
                               **{k: int(v[mask].sum()) for k, v in diff.items()}, decoded=h))
    return result


def main(bam, tmp):
    refs = [PANEL/f"glimpse2_ref/chr22/1000G_chr22_{ln.split()[2].replace(':', '_').replace('-', '_')}.bin"
            for ln in CHUNKS.read_text().splitlines()[:N]]
    manifest = {r["source"]: r["sha256"] for r in read(OUT/"regions_inputs.tsv")}
    for p in [PHASE, BCF, CHUNKS, *refs]:
        require(digest(p) == manifest[str(p.relative_to(CACHE))], p)
    files = split(bam, tmp)
    singles = [tmp/f"input{j}.txt" for j in range(4)]
    for path, name, p in zip(singles, LABELS, files, strict=True):
        path.write_text(f"{p}\t{name}\n")
    batch = tmp/"batch.txt"
    batch.write_text("".join(p.read_text() for p in singles))

    def one(i):
        target = folder/f"r{i}_{j}.bcf"
        log = folder/f"r{i}_{j}.log"
        start = clock()
        with log.open("w") as f:
            subprocess.run([PHASE, "--bam-list", listing, "--reference", refs[i], "--threads", str(threads),
                            "--output", target], stdout=f, stderr=subprocess.STDOUT, check=True)
        subprocess.run([BCF, "index", "-f", target], check=True)
        return clock()-start, log

    folder, j, threads, listing = tmp, 0, 2, batch
    warm = one(0)
    print("Four-file warm-up", warm[0], "s", flush=True)
    timing, calls, individual = [], [], []
    for trial, (size, threads) in enumerate((*CELLS, *CELLS[::-1]), 1):
        folder = tmp/f"trial{trial}"
        folder.mkdir()
        workers = 12//threads
        jobs = []
        start = clock()
        with ThreadPoolExecutor(max_workers=workers) as pool:
            for j in range(0, 4, size):
                listing = batch if size == 4 else singles[j]
                jobs.extend(pool.map(one, range(N)))
        wall = clock()-start
        for duration, log in jobs:
            msg = log.read_text()
            def timer(key):
                matches = re.findall(key+r"[^\n(]*\(([0-9.]+)s\)", msg)
                require(len(matches) > 0, (key, log))
                return round(sum(map(float, matches)), 2)
            individual.append(dict(trial=trial, chunk=log.stem, elapsed_s=round(duration, 6),
                                   hmm_s=timer("HMM imputation"), selection_s=timer("sparsePBWT selection")))
        timing.append(dict(trial=trial, batch=size, threads=threads, workers=workers, chunks=len(jobs),
                           wall_s=round(wall, 6)))
        print(timing[-1], flush=True)
        write("batch_times", timing)
        write("batch_jobs", individual)
        with ProcessPoolExecutor(4) as pool:
            for rows in pool.map(audit_region, [(folder, size, i) for i in range(N)]):
                calls.extend(dict(trial=trial, **r) for r in rows)
        write("batch_checks", calls)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--bam", type=Path, default=DEFAULT)
    args = ap.parse_args()
    WORK.mkdir(exist_ok=True)
    with tempfile.TemporaryDirectory(dir=WORK) as tmp:
        main(args.bam, Path(tmp))
