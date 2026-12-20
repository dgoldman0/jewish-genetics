"""Re-extract the chromosome 1 interval, one public person at a time."""
import argparse
import fcntl
import gzip
from pathlib import Path
import shlex
import subprocess
import sys
import time

import numpy as np
import pysam

from register import ROOT, SRC, WORK, OUT, R, D, check, digest, verify, rows, save

LO, HI = 244056489,245776322
BAM = "I26709.1240k.bam"


def fetch(r):
    # Reuse the submitted BAM downloader also for ENA's archived FASTQs.
    sys.path.insert(0,str(SRC))
    code = (SRC/"prepare.py").read_text()
    check(digest(SRC/"prepare.py")=="108890a2ff277a72f03518d9e517910a112bf8e15094069311d1b42192704255",
          "Transfer version")
    is_fastq = r["person"]==R
    folder = "fastq" if is_fastq else "run"
    check(r["url"].startswith("https://ftp.sra.ebi.ac.uk/vol1/"+folder+"/"),r["run"])
    if is_fastq:
        code = code.replace("https://ftp.sra.ebi.ac.uk/vol1/run/","https://ftp.sra.ebi.ac.uk/vol1/fastq/")
    # Use the checked copy of the same four-connection routine for both ENA paths.
    import importlib.util
    script = WORK/("transfer_"+folder+".py")
    script.write_text(code)
    spec = importlib.util.spec_from_file_location("archive_transfer",script)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    module.WORK = WORK
    record = module.transfer({k:v for k,v in r.items() if k!="sha256"})
    check(record==r,"SHA-256 and accession")
    return WORK/Path(r["url"]).name


def run(cmd):
    subprocess.run(["bash","-eo","pipefail","-c",cmd],check=True,cwd=WORK)


def align(cache,records):
    for r in rows(ROOT/"reference.tsv"):
        if "hs37d5" in r["file"]:
            verify(cache/r["file"],r)
    fa = shlex.quote(str(cache/"shared_public/refs/hs37d5/hs37d5.fa"))
    parts = []
    for r in records:
        fq = fetch(r)
        tag = r["run"]
        check(tag in ("ERR16914983","ERR16914984") and r["library"] in (R,R+"_c"),tag)
        rg = shlex.quote(r"@RG\tID:"+tag+r"\tSM:ROQ7\tPL:ILLUMINA\tLB:"+r["library"])
        cmd = f"bwa mem -t 4 -K 10000000 -R {rg} {fa} "
        if not parts:
            with gzip.open(fq,"rb") as f, (WORK/"pilot.fq").open("wb") as o:
                for _ in range(40000*4):
                    o.write(f.readline())
            start = time.monotonic()
            run(cmd+"pilot.fq | samtools view -c -F 2308 -q 30 -")
            print("Pilot seconds for 40000 reads",round(time.monotonic()-start,2),flush=True)
            (WORK/"pilot.fq").unlink()
        part = tag+".sorted.bam"
        run(cmd+fq.name+" | samtools view -u -F 2308 -q 30 - | samtools sort -m 256M -o "+part+" -")
        parts.append(part)
    run("samtools merge -u - "+" ".join(parts)+" | samtools markdup -r - ROQ7.bam")
    run("samtools index ROQ7.bam")
    run("samtools quickcheck ROQ7.bam")
    return WORK/"ROQ7.bam", [WORK/p for p in parts]


def count(bam,name,folder):
    # One-based inclusive physical bounds. Keep the two filters together.
    v = np.zeros((HI-LO+1,2,4),np.uint16)
    n = passed = 0
    with pysam.AlignmentFile(bam,"rb") as fp:
        check(fp.get_reference_length("1")==249250621 and fp.has_index(),"GRCh37")
        groups = fp.header.to_dict()["RG"]
        check({x["SM"] for x in groups}=={name},groups)
        libs = sorted({x["LB"] for x in groups})
        check(libs==([R,R+"_c"] if name==R else ["S26709.Y1.E1.L1"]),libs)
        for a in fp.fetch("1",LO-1,HI):
            n += 1
            if a.flag & 0xf04 or not 30<=a.mapping_quality<255:
                continue
            check(not a.is_paired,"Unexpected paired reads")
            passed += 1
            seq,qual = a.query_sequence,a.query_qualities
            strict = a.mapping_quality>=35 and all(op in (0,7,8) for op,_ in a.cigartuples)
            for j,pos in a.get_aligned_pairs(matches_only=True):
                x = pos+1-LO
                edge = min(j,len(seq)-j-1)
                if x<0 or x>=len(v) or edge<5 or not 30<=qual[j]<255:
                    continue
                base = "ACGT".find(seq[j])
                if base>=0:
                    v[x,0,base]+=1
                    if strict and edge>=10 and qual[j]>=35:
                        v[x,1,base]+=1
    check(0<passed<=n and (v[:,1]<=v[:,0]).all() and v.max()<65535,name)
    pos = np.where(v[:,0].sum(1)>0)[0]
    tmp = WORK/(name+".recount.npz")
    np.savez(tmp,bp=pos+LO,bases=v[pos])
    target = WORK/(name+".npz")
    if target.exists():
        check(digest(tmp)==digest(target),"Recount differs")
        tmp.unlink()
    else:
        tmp.replace(target)
    rec = dict(name=name,chrom=1,first=LO,last=HI,libraries=",".join(libs),groups=len(groups),
               fetched=n,passing=passed,covered=len(pos),bases=int(v[:,0].sum()),strict=int(v[:,1].sum()),
               size_bytes=target.stat().st_size,sha256=digest(target))
    save(folder/(name+"_counts.tsv"),[rec])
    print(rec,flush=True)


def main(args):
    check(rows(OUT/"archive.tsv")[:2]==rows(SRC/"dobric_files.tsv"),"Dobrić archive")
    for name in (D.split(".")[0],R):
        data = WORK/(name+".npz")
        record = OUT/(name+"_counts.tsv")
        if record.exists() and data.exists():
            verify(data,rows(record)[0])
            continue
        items = [r for r in rows(OUT/"archive.tsv") if r["person"]==name]
        check(len(items)==2,name)
        if name==R:
            bam,parts = align(args.cache.resolve(),items)
        else:
            bam,idx = map(fetch,items)
            check(bam.name==BAM and idx.name==BAM+".bai",name)
            parts = []
            save(OUT/"files.tsv",items)
        count(bam,name,OUT)
        count(bam,name,WORK/"repeat_counts")
        verify(data,rows(record)[0])
        check(record.read_bytes()==(WORK/"repeat_counts"/record.name).read_bytes(),name)
        for r in items:
            verify(WORK/Path(r["url"]).name,r)
        if args.release:
            completed = [WORK/Path(r["url"]).name for r in items]
            if name==R:
                completed.extend([bam,Path(str(bam)+".bai"),*parts])
            for f in completed:
                f.unlink()
            print("Released completed inputs for",name,flush=True)


if __name__=="__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("cache",type=Path)
    parser.add_argument("--release",action="store_true")
    with (WORK/"transfer.lock").open("a") as fp:
        fcntl.flock(fp,fcntl.LOCK_EX|fcntl.LOCK_NB)
        main(parser.parse_args())
