"""Recount four public libraries on one physical marker grid. Run on GEEKOM."""
from pathlib import Path
import json
import os
import subprocess as sp
import sys
import time

import numpy as np
import pysam

from fetch import HERE, ROOT, WORK, CACHE, FASTA, BIN, RUNS, fetch, digest
sys.path.insert(0, str(ROOT/"historical_network/23_sidon_and_levant_trios"))
import stage1b_offpanel_read_checks as reads

SAM = BIN/"samtools"
KG = reads.KG_REF_DIR/"ALL.chr6.biallelic_snps.bcf"
LO, HI = 99289626, 107369045
SPAN = f"6:{LO}-{HI}"


def grid():
    assert digest(KG) == "a92d805f0d928a0f5c4a73a01374394319f2a9f01aa3db685a4d208393eeb079"
    cmd = [BIN/"bcftools", "query", "-r", SPAN, "-f", "%POS\t%REF\t%ALT\n", KG]
    sites = {}
    for line in sp.check_output(cmd).splitlines():
        p, r, a = line.split()
        p = int(p)
        assert len(r) == len(a) == 1
        sites[p] = (r, a) if p not in sites else None
    keep = [p for p in sites if sites[p] is not None]
    assert np.all(np.diff(keep)>0)
    return dict(pos=np.array(keep), ref=np.array([ord(sites[p][0]) for p in keep], "u1"),
                alt=np.array([ord(sites[p][1]) for p in keep], "u1"))


def pipe(log, *commands):
    ps = []
    with log.open("wb") as f:
        for i, cmd in enumerate(commands):
            prev = ps[-1].stdout if ps else None
            ps.append(sp.Popen(cmd, stdin=prev, stdout=sp.PIPE if i+1<len(commands) else None, stderr=f))
            if prev:
                prev.close()
        codes = [p.wait() for p in ps]
    if any(codes):
        raise RuntimeError(f"{codes} {log.read_text()[-600:]}")


def align(label, raw):
    dest = WORK/(label+".bam")
    view = [SAM,"view","-u","-q","30","-F","3844","-"]
    sort = [SAM,"sort","-@", "2","-m","384M","-o"]
    tmp = WORK/(label+".sorted.bam")
    log = WORK/(label+".log")
    files = [dest, Path(str(dest)+".bai")]
    if raw.suffix == ".sra":
        sn, length = reads.sra_contig_name(raw, 6)
        assert length == 171115067, (sn, length)
        pipe(log, [reads.SAM_DUMP,"--header","--aligned-region",f"{sn}:{LO}-{HI}",raw],
             view, sort+[dest,"-"])
    else:
        assert digest(FASTA) == "65add55817fc9a5de8221caf36e84bf8670f94bef9cff7889093692b271a765d"
        pipe(log, [BIN/"bwa","mem","-t","10", "-K", "100000000", FASTA,raw], view, sort+[tmp,"-"])
        sp.run([SAM,"markdup","-r",tmp,dest], check=True)
        files.append(tmp)
    sp.run([SAM,"quickcheck",dest], check=True)
    sp.run([SAM,"index",dest], check=True)
    with pysam.AlignmentFile(str(dest)) as f:
        for ch, length in [(1,249250621),(6,171115067)]:
            sn = str(ch) if str(ch) in f.references else "chr"+str(ch)
            assert f.get_reference_length(sn) == length
        assert f.mapped > 0
    return dest, files


def verified(label):
    meta = json.loads((CACHE/(label+".json")).read_text())
    p = CACHE/(label+".npz")
    assert meta["cache_sha256"] == digest(p)
    who, project, run, size, md5, sha = RUNS[label]
    assert meta["sample"] == who and meta["source"] == project+"/"+run and meta["bytes"] == size
    assert (md5 is None or meta["md5"] == md5) and (sha is None or meta["sha256"] == sha)
    return meta


def archive(label, sites):
    dest, meta = CACHE/(label+".npz"), CACHE/(label+".json")
    if meta.exists():
        print("Reusing", label, verified(label)["cache_sha256"])
        return
    raw, info = fetch(label)
    print("Aligning", label, flush=True)
    bam, files = align(label, raw)
    print("Counting", bam.name, len(sites["pos"]), flush=True)
    arrays = dict(sites)
    for trim in (2, 7):
        r, a, stats = reads.count_bam_reads_at_sites(bam, 6, sites, trim, bq_min=30)
        assert stats["cov_sites"] > 500, (label, stats)
        arrays["t"+str(trim)] = np.stack([r,a])
        print(label, trim, stats, flush=True)
    assert (arrays["t2"] >= arrays["t7"]).all()
    tmp = WORK/(label+".part.npz")
    np.savez_compressed(tmp, **arrays)
    with np.load(tmp) as z:
        assert all(np.array_equal(z[k],v) for k,v in arrays.items())
    if dest.exists():
        assert digest(dest) == digest(tmp)
    else:
        os.replace(tmp,dest)
    paths = [Path(__file__), HERE/"fetch.py", Path(reads.__file__), SAM, BIN/"bcftools", KG]
    paths.extend([Path(reads.SAM_DUMP)] if raw.suffix==".sra" else [BIN/"bwa",FASTA])
    desc = dict(info, build="GRCh37", region=SPAN, recipe={p.name:digest(p) for p in paths},
                pysam=pysam.__version__, cache_bytes=dest.stat().st_size, cache_sha256=digest(dest))
    meta.write_text(json.dumps(desc,indent=2)+"\n")
    assert verified(label)==desc and digest(raw)==info["sha256"]
    # Only newly acquired disposable files in this study. Never remove a prior cache.
    for p in [raw]+files:
        assert p.parent==WORK and p.is_file() and not p.is_symlink()
        p.unlink()
    print("Stored read counts and released temporary files", label,desc["cache_sha256"],flush=True)


if __name__=="__main__":
    WORK.mkdir(exist_ok=True)
    CACHE.mkdir(exist_ok=True)
    sites = grid()
    for label in sys.argv[1:] or RUNS:
        t = time.monotonic()
        archive(label, sites)
        print("Elapsed", label, round(time.monotonic()-t,1), flush=True)
