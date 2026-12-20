"""Recount the Venosa chromosome with the previous study's read masks and window checks."""
import argparse
from pathlib import Path
import sys

import numpy as np
import pysam

from register import WORK, OUT, SRC, ROOT, check, rows, save, digest, verify

sys.path.insert(0,str(SRC/"ten"))
import extract
extract.WORK = WORK


class Contig:
    def __init__(self,bam):
        self.bam = bam

    def fetch(self,key,start,stop):
        check(key=="18",key)
        return self.bam.fetch("chr18",start,stop)


def count(cache,release):
    pins = {r["key"]:r for r in rows(OUT/"inputs.tsv")}
    snp = cache/pins["snp"]["file"]
    previous, = [r for r in rows(SRC/"venosa_prev.tsv") if r["genetic_id"]=="VEN015.AG"]
    files = rows(OUT/"venosa_files.tsv")
    check(len(files)==2 and files[0]["sha256"]==previous["sha256"] and
          previous["run_accession"]==files[0]["run"] and previous["md5"]==files[0]["md5"],"Venosa input")
    for r,v in zip(files,rows(ROOT/"venosa_archive.tsv"),strict=True):
        path = WORK/Path(r["url"]).name
        verify(path,r)
        check({k:r[k] for k in v}==v and digest(path,"md5")==r["md5"],path)
    src = WORK/Path(files[0]["url"]).name
    panel = extract.full_panel(snp,{snp.name:pins["snp"]})
    path = WORK/"VEN015_18.npz"
    if release:
        verify(path,rows(OUT/"VEN015_counts.tsv")[0])
        check(len(rows(OUT/"venosa_windows.tsv"))==3 and (OUT/"venosa_reads.tsv").is_file(),"Venosa checks")
        for r in files:
            (WORK/Path(r["url"]).name).unlink()
        return
    with pysam.AlignmentFile(src,"rb") as bam:
        header = bam.header.to_dict()
        check(header["HD"]["SO"]=="coordinate" and bam.references[17]=="chr18" and bam.lengths[17]==78077248
              and bam.get_reference_length("chr1")==249250621 and bam.has_index(),"GRCh37 order")
        groups = header.get("RG",[])
        check(len(groups)==1 and groups[0]["SM"].startswith("VEN015.") and
              groups[0]["PL"].lower()=="illumina","Venosa identity")
        save(OUT/"venosa_groups.tsv",({k:r.get(k,"NA") for k in ("ID","LB","SM","PL")} for r in groups),
             ["ID","LB","SM","PL"])
        mat,stats = extract.count(src,panel)
        check(stats[0]==bam.get_index_statistics()[17].mapped,"Mapped read count")
        save(OUT/"venosa_windows.tsv",[extract.recount(Contig(bam),panel,mat,start)
                                      for start in (15000000,31600000,32800000)])
    pos,v = extract.compress(mat,stats)
    tmp = WORK/"new_venosa.npz"
    np.savez(tmp,pos=pos,bases=v)
    if path.exists():
        check(digest(tmp)==digest(path),"Count replay")
    tmp.replace(path)
    record = dict(name="VEN015",groups=len(groups),mapped=int(stats[0]),passing=int(stats[1]),
                  covered=len(pos),bases=int(stats[4]),strict=int(stats[5]),separate=int(stats[6]),
                  size_bytes=path.stat().st_size,sha256=digest(path))
    save(OUT/"VEN015_counts.tsv",[record])
    print(record,flush=True)


if __name__=="__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("cache",type=Path)
    parser.add_argument("--release",action="store_true")
    args = parser.parse_args()
    count(args.cache,args.release)
