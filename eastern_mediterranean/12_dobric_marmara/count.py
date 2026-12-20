"""Read the pinned Dobrić public alignment and verify representative windows independently."""
import argparse
from pathlib import Path
import sys
import csv
import numpy as np
import pysam

from registry import WORK, OUT, SRC, BAM, sha, rows, source, save, files, verify, check

sys.path.insert(0,str(SRC/"ten"))
import extract
extract.WORK = WORK


def annotations(path):
    with path.open(encoding="utf-8-sig",errors="replace") as fp:
        annotations = {x[0]:[v.strip() for v in x] for x in csv.reader(fp,delimiter="\t")
                       if x[0] in ("I26709.AG","I14820.AG","I14844.AG")}
    for r in rows(OUT/"people.tsv"):
        a = annotations[r["master_id"]+".AG"]
        check([a[k] for k in (2,12,21,39,40,42,43,47)]==
              [r[k] for k in ("master_id","full_date","assay","mt","damage","x","hapcon","release")],
              ("Annotation",a[0]))


def main(cache,infant,counts,cleanup=False):
    paths = files(cache,infant,counts)
    pins = {r["key"]:r for r in rows(OUT/"inputs.tsv")}
    annotations(paths["anno"])
    for f in [WORK/BAM,WORK/(BAM+".bai")]:
        verify(f,pins[f.name])
        row, = [v for v in rows(OUT/"files.tsv") if v["url"]==pins[f.name]["file"]]
        check(sha(f,"md5")==row["md5"],"Archive MD5")
    out = WORK/"I26709_18.npz"
    if cleanup:
        qc, = rows(OUT/"counts.tsv")
        verify(out,qc)
        check(len(rows(OUT/"windows.tsv"))==3 and (OUT/"phase_check.tsv").is_file(),"Complete checks")
        for name in (BAM,BAM+".bai"):
            (WORK/name).unlink()
        print("Released the two verified archive files")
        return
    snp = paths["snp"]
    panel = extract.full_panel(snp,{snp.name:pins["snp"]})
    with pysam.AlignmentFile(str(WORK/BAM),"rb") as bam:
        h = bam.header.to_dict()
        check(h["HD"]["SO"]=="coordinate" and bam.has_index() and bam.references[17]=="18" and
              bam.lengths[17]==78077248 and bam.lengths[0]==249250621 and bam.lengths[18]==59128983,
              "GRCh37 contigs and coordinate order")
        check({(g["SM"],g["LB"]) for g in h["RG"]}=={("I26709","S26709.Y1.E1.L1")},"Library")
        save(OUT/"groups.tsv",({k:g[k] for k in ("SM","LB","ID","PL","PU")} for g in h["RG"]))
        mat,stats = extract.count(WORK/BAM,panel)
        check(stats[0]==bam.get_index_statistics()[17].mapped,"Mapped chromosome read total")
        save(OUT/"windows.tsv",[extract.recount(bam,panel,mat,start)
                               for start in (15000000,30300000,32800000)])
    ix,values = extract.compress(mat,stats)
    temp = WORK/"counts_new.npz"
    np.savez(temp,pos=ix,bases=values)
    if out.exists():
        check(sha(temp)==sha(out),"Count replay")
    temp.replace(out)
    item = dict(person="I26709",groups=len(h["RG"]),mapped=int(stats[0]),passing=int(stats[1]),
                strict_reads=int(stats[2]),separate_reads=int(stats[3]),panel=int(panel.sum()),covered=len(ix),
                primary=int(stats[4]),strict=int(stats[5]),separate=int(stats[6]),
                size_bytes=out.stat().st_size,sha256=sha(out))
    save(OUT/"counts.tsv",[item])
    print(item,flush=True)


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for k in ("cache","infant","counts"):
        p.add_argument(k,type=Path)
    p.add_argument("--cleanup",action="store_true")
    main(**vars(p.parse_args()))
