"""Phase only the modern genotypes. Discard any fills of missing calls before scoring."""
from concurrent.futures import ThreadPoolExecutor
import gzip
import hashlib
import os
from pathlib import Path
import subprocess
import sys
from time import monotonic

import numpy as np

from stage import HERE, WORK, OUT, BOUNDS, SIX, QUARTET, SEEDS, read, require, save, sha, label


def name(c, who, seed):
    return f"c{c}_{who}_{seed}"


def phase(job):
    src, dest, c, who, seed = job
    start = monotonic()
    group = name(c, who, seed)
    folder = dest / group
    folder.mkdir()
    jar, = [r for r in read(OUT / "inputs.tsv") if r["key"].endswith(".jar")]
    program = Path.home() / "jewish-genetics" / jar["source"]
    require(sha(program) == jar["sha256"], "phasing executable")
    with np.load(src / f"aligned{c}.npz") as z:
        pos, cm, ab, g = (z[k] for k in ("bp", "cm", "alleles", "bray"))
    ids = [i for i in range(467) if who == "all" or i not in SIX or label(i) == who]
    require(len(ids) == (467 if who == "all" else 462), "panel")
    samples = [label(i) for i in ids]
    with (folder / "calls.vcf").open("x") as f, (folder / "genetic.map").open("x") as m:
        print("##fileformat=VCFv4.2", file=f)
        print(f"##contig=<ID={c}>", file=f)
        print('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">', file=f)
        print("#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT",
              *samples, sep="\t", file=f)
        code = np.array(["0/0", "0/1", "1/1", "./."])
        for p, r, pair, calls in zip(pos, cm, ab, g[ids].T, strict=True):
            print(c, p, ".", pair[1], pair[0], ".", "PASS", ".", "GT", *code[calls],
                  sep="\t", file=f)
            print(c, ".", f"{r:.9f}", p, sep="\t", file=m)
    args = ["java", "-Xmx1536m", "-XX:ActiveProcessorCount=1", "-Djava.io.tmpdir=" + str(folder),
            "-jar", str(program), "gt=calls.vcf", "map=genetic.map", "out=result", "nthreads=1",
            "impute=false", "seed=" + str(seed)]
    with (folder / "run.log").open("x") as log:
        subprocess.run(args, cwd=folder, stdout=log, stderr=log, check=True, timeout=100)
    gen = []
    with gzip.open(folder / "result.vcf.gz", "rt") as f:
        header = None
        for line in f:
            if line.startswith("#CHROM"):
                header = line.strip().split()[9:]
            if line.startswith("#"):
                continue
            v = line.rstrip().split("\t")
            j = len(gen)
            require(int(v[0]) == c and int(v[1]) == pos[j] and v[4] + v[3] == ab[j]
                    and v[8] == "GT", "phase map")
            gen.append(v[9:])
    require(header == samples and len(gen) == len(pos), "Beagle order")
    calls = np.array(gen, "S3").view("u1").reshape(len(pos), len(ids), 3)
    require((calls[:, :, 1] == 124).all(), "unphased")
    h = (calls[:, :, [0, 2]].transpose(1, 2, 0) - 48).astype("i1")
    require(np.isin(h, [0, 1]).all() and np.all((h.sum(1) == g[ids]) | (g[ids] == 3)), "dosage")
    h = np.where((g[ids] == 3)[:, None, :], 3, h).astype("i1")
    np.savez(folder / "phase.npz", ids=ids, h=h)
    print(group, round(monotonic() - start, 2), "s", flush=True)
    return dict(chrom=c, panel=who, seed=seed, people=len(ids), markers=len(pos),
                called=int((g[ids] < 3).sum()), dosage_errors=0, vcf=sha(folder / "calls.vcf"),
                map=sha(folder / "genetic.map"), calls=hashlib.sha256(h.tobytes()).hexdigest())


def main(src, dest, mode):
    require(os.getpriority(os.PRIO_PROCESS, 0) >= 15 and Path.home() / "jewish-genetics" in HERE.parents,
            "workstation")
    dest.mkdir()
    jobs = [(src, dest, c, who, seed) for c in BOUNDS
            for who in (["all"] + ([label(i) for i in QUARTET] if c == 6 else [])) for seed in SEEDS]
    if mode == "pilot":
        jobs = jobs[:1]
    else:
        require(mode == "full", mode)
    with ThreadPoolExecutor(max_workers=4) as pool:
        results = list(pool.map(phase, jobs))
    save(dest / "phasing.tsv", results)


if __name__ == "__main__":
    main(WORK / sys.argv[1], WORK / sys.argv[2], sys.argv[3])
