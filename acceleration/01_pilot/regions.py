"""Four-thread chromosome 22 scheduling pilot. Never touch the primary output tree."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import re
import subprocess
import tempfile
from time import perf_counter as clock

import h5py
import numpy as np
import pysam
from cyvcf2 import VCF

from common import BAM_SHA, CACHE, HVAR, OUT, WORK, Path, metadata, read, require, source, write

PANEL = CACHE/"shared_public/refs/1000g_phase3_b37"
CHUNKS = PANEL/"glimpse2_chunks/chunks_chr22.txt"
PHASE = CACHE/"tools/glimpse2/GLIMPSE2_phase_static"
LIGATE = CACHE/"tools/glimpse2/GLIMPSE2_ligate_static"
BCF = CACHE/"tools/mamba_bio/bin/bcftools"
SITES = CACHE/"tarrega_erfurt_kinship/03_diploid_imputation_ancibd/work/ancibd_h5/ch22.h5"
DEFAULT = CACHE/"medieval_jewish_kinship/work/stage4b/dl_tmp/I33893.TW_I33893.bam"
REF = "1000 Genomes Phase 3 GRCh37, GLIMPSE2 split reference"


def prepare(bam, dest):
    # Preserve input order, mapping filters and end qualities for this chromosome.
    n = 0
    with pysam.AlignmentFile(bam, "rb") as src:
        require(src.get_reference_length("1") == 249250621 and
                src.get_reference_length("22") == 51304566 and
                src.header["HD"]["SO"] == "coordinate", "build and order")
        tid = src.get_tid("22")
        with pysam.AlignmentFile(dest, "wb", template=src) as out:
            for r in src.fetch(until_eof=True):
                if r.reference_id != tid or r.flag & (4 | 256 | 1024 | 2048) or r.mapping_quality < 30:
                    continue
                q = r.query_qualities
                if q is not None and len(q) > 4:
                    q[0] = q[1] = q[-2] = q[-1] = 2
                    r.query_qualities = q
                out.write(r)
                n += 1
    require(n > 0, "empty slice")
    pysam.index(str(dest))
    return n


def extract(p):
    # Reproduce the cost of decoding and matching the public panel. No participant comparisons.
    with h5py.File(SITES, "r") as sf:
        positions = sf["variants/POS"][:]
        ref, alt = (sf["variants/"+k][:].astype(str) for k in ("REF", "ALT"))
        af = sf["variants/AF_ALL"][:]
    idx = {int(pos): i for i, pos in enumerate(positions)}
    gt = np.zeros((len(idx), 2), dtype=np.int8)
    gp = np.zeros((len(idx), 3), dtype=np.float32)
    matched = 0
    vcf = VCF(str(p))
    require(vcf.samples == [HVAR], "participant")
    for var in vcf:
        i = idx.get(var.POS)
        if i is None or len(var.ALT) != 1 or var.REF != ref[i] or var.ALT[0] != alt[i]:
            continue
        g = var.genotypes[0]
        gt[i] = max(0, g[0]), max(0, g[1]) if g[1] >= 0 else max(0, g[0])
        gp[i] = np.clip(np.nan_to_num(var.format("GP")[0].astype(np.float32), nan=0.)[:3], 0., 1.)
        var.INFO.get("INFO")
        matched += 1
    vcf.close()
    missing = gp.sum(axis=1) < .5
    a = np.clip(af[missing], .01, .99)
    gp[missing] = np.column_stack(((1-a)**2, 2*a*(1-a), a*a))
    require(matched > 0, "no markers")
    return matched, hashlib.sha256(gt.tobytes()+gp.tobytes()).hexdigest()


def run(bam, tmp):
    manifest = metadata()
    items = [(PHASE, "GLIMPSE2 2.1.0"), (LIGATE, "GLIMPSE2 2.1.0"), (BCF, "bcftools"),
             (SITES, "PRJEB107193, PRJEB53475, PRJEB106907, chromosome 22 marker map"), (CHUNKS, REF)]
    manifest.extend(source(p, tag) for p, tag in items)
    manifest.append(source(bam, "PRJEB78863, ERR15663923", "run", "I33893.bam"))
    require(manifest[-1]["sha256"] == BAM_SHA, "Hvar alignment identity")
    refs = []
    for line in CHUNKS.read_text().splitlines():
        region = line.split()[2].replace(":", "_").replace("-", "_")
        refs.append(PANEL/f"glimpse2_ref/chr22/1000G_chr22_{region}.bin")
    require(len(refs) == 15, "regions")
    manifest.extend(source(p, REF) for p in refs)
    write("regions_inputs", manifest)
    src = tmp/"input.bam"
    listing = tmp/"one.txt"
    t = clock()
    n = prepare(bam, src)
    print("Filtered and indexed chromosome 22", n, round(clock()-t, 2), "s")
    listing.write_text(f"{src}\t{HVAR}\n")
    raw = []
    trials = []

    def one(i):
        dest = folder/f"region_{i:02d}.bcf"
        t = clock()
        log = WORK/f"{tag}_{i:02d}.log"
        with log.open("w") as f:
            subprocess.run([PHASE, "--bam-list", listing, "--reference", refs[i], "--output", dest,
                            "--threads", str(threads)], stdout=f, stderr=subprocess.STDOUT, check=True)
        fit = clock()-t
        subprocess.run([BCF, "index", "-f", dest], check=True)
        return dest, fit, clock()-t-fit

    tag, threads, folder = "warmup", 2, tmp
    t = clock()
    one(0)
    print("Warm-up", round(clock()-t, 2), "s")
    for trial, threads in enumerate([2, 1, 1, 2], 1):
        tag = f"run{trial}"
        folder = tmp/tag
        folder.mkdir()
        t = clock()
        with ThreadPoolExecutor(max_workers=4//threads) as pool:
            parts = list(pool.map(one, range(len(refs))))
        elapsed = clock()-t
        # Exclude headers and store only digests of the full decoded genotype records.
        for i, (dest, fit, index) in enumerate(parts):
            records = subprocess.check_output([BCF, "view", "-H", dest])
            require(records, "empty chunk")
            raw.append(dict(trial=trial, region=i, threads=threads, fit_s=round(fit, 6),
                            index_s=round(index, 6), records=records.count(b"\n"),
                            decoded=hashlib.sha256(records).hexdigest()))
        write("chunks", raw)
        joinlist = folder/"join.txt"
        joinlist.write_text("".join(str(x[0])+"\n" for x in parts))
        out = folder/"joined.bcf"
        t = clock()
        with (WORK/f"{tag}_join.log").open("w") as log:
            subprocess.run([LIGATE, "--input", joinlist, "--output", out, "--threads", "2"],
                           check=True, stdout=log, stderr=subprocess.STDOUT)
        join = clock()-t
        t = clock()
        matched, arrays = extract(out)
        extraction = clock()-t
        final = subprocess.check_output([BCF, "view", "-H", out])
        trials.append(dict(trial=trial, workers=4//threads, threads=threads, reads=n,
                           phase_index_s=round(elapsed, 6), join_s=round(join, 6),
                           extract_s=round(extraction, 6), matched=matched, arrays=arrays,
                           decoded=hashlib.sha256(final).hexdigest()))
        print(tag, threads, "threads per region", round(elapsed, 2), "s", matched, "panel markers")
        write("regions", trials)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--bam", type=Path, default=DEFAULT)
    args = ap.parse_args()
    WORK.mkdir(exist_ok=True)
    with tempfile.TemporaryDirectory(dir=WORK) as tmp:
        run(args.bam, Path(tmp))
