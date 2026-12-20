"""Fetch a single complete indexed chromosome, verifying the index and every HTTP range."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import struct
import sys
import time
from urllib.request import Request, urlopen

from prepare import OUT, WORK, FOCAL, LATER, check, save, rows, sha

PROJECTS = {"PRJEB53475": {"ERR9842892":"I13867", "ERR9847115":"I14903",
                           "ERR9896549":"I13866", "ERR9842993":"I14737"},
            "PRJEB54831": {"ERR10043383":"I20571","ERR10043376":"I20572"},
            "PRJEB66422": {"ERR12121277":"I26766", "ERR12121347":"I35081"}}
FIELDS = "run_accession,sample_accession,sample_alias,library_name,submitted_ftp,submitted_bytes,submitted_md5"
CHUNK = 8 << 20


def metadata():
    files = []
    WORK.mkdir(exist_ok=True)
    for project,runs in PROJECTS.items():
        file = WORK/(project+".tsv")
        if not file.exists():
            url = ("https://www.ebi.ac.uk/ena/portal/api/filereport?accession="+project+
                   "&result=read_run&fields="+FIELDS+"&format=tsv")
            with urlopen(url, timeout=45) as response:
                file.write_bytes(response.read())
        for r in rows(file):
            run = r["run_accession"]
            if run not in runs:
                continue
            person = runs[run]
            check(r["sample_alias"] == person, run)
            for url,size,md5 in zip(*(r["submitted_"+k].split(";") for k in ("ftp","bytes","md5")),strict=True):
                check(url.startswith("ftp.sra.ebi.ac.uk/vol1/run/") and "/"+run+"/"+person in url, url)
                files.append(dict(person=person, project=project, run=run, sample=r["sample_accession"],
                                  file=Path(url).name, url="https://"+url, size_bytes=size, md5=md5))
    check(len(files)==16 and len({r["person"] for r in files})==8, "Archive membership")
    save(OUT/"archive.tsv", sorted(files, key=lambda r:r["file"]))


def part(row, folder, start, length):
    dest = folder/f"{row['file']}.{start}.{length}"
    if dest.exists():
        check(dest.stat().st_size==length, dest.name)
        return dest
    end = start+length-1
    for n in range(5):
        try:
            req = Request(row["url"], headers={"Range": f"bytes={start}-{end}", "Accept-Encoding":"identity"})
            with urlopen(req, timeout=40) as response:
                check(response.status==206 and response.headers["Content-Range"]==
                      f"bytes {start}-{end}/{row['size_bytes']}", "Unexpected response")
                buf = response.read(length+1)
            if len(buf)!=length:
                raise OSError("Incomplete byte range")
            tmp = dest.with_suffix(".part")
            tmp.write_bytes(buf)
            tmp.replace(dest)
            return dest
        except OSError:
            if n==4:
                raise
            time.sleep(2+n)


def span(index, chrom):
    # The BAI pseudo-bin contains the virtual offsets and mapped count for a reference.
    raw = index.read_bytes()
    check(raw[:4] == b"BAI\x01" and struct.unpack_from("<I",raw,4)[0] >= 22, "Index")
    pos = 8
    for c in range(1, chrom+1):
        bins, = struct.unpack_from("<I",raw,pos)
        pos += 4
        for _ in range(bins):
            key,n = struct.unpack_from("<II",raw,pos)
            pos += 8
            if c==chrom and key==37450:
                check(n==2, "BAI metadata")
                start,end,mapped,_ = struct.unpack_from("<QQQQ",raw,pos)
                check(0 < start < end and mapped > 0, "Mapped records")
                return start>>16,(end>>16)+65536,mapped
            pos += n*16
        pos += 4+struct.unpack_from("<I",raw,pos)[0]*8
    raise ValueError("Missing reference metadata")


def fetch(person, chrom):
    folder = WORK/person
    folder.mkdir(exist_ok=True)
    bam, bai = sorted([r for r in rows(OUT/"archive.tsv") if r["person"]==person],key=lambda r:r["file"])
    check(bai["file"]==bam["file"]+".bai", person)
    index = part(bai,folder,0,int(bai["size_bytes"]))
    check(sha(index,"md5")==bai["md5"], "Index checksum")
    start,stop,count = span(index, chrom)
    total = int(bam["size_bytes"])
    check((1<<18) < start < stop < total-28 and stop-start < (256<<20), (start,stop))
    print(person, "chromosome", chrom, stop-start, "bytes", count, "mapped", flush=True)
    spans = [(0,1<<18)] + [(s,min(CHUNK,stop-s)) for s in range(start,stop,CHUNK)] + [(total-28,28)]
    def download(item):
        return part(bam,folder,*item)
    with ThreadPoolExecutor(5) as pool:
        files = list(pool.map(download,spans))
    records = []
    def record(row,offset,path):
        records.append(dict(project=row["project"],run=row["run"],file=row["file"],chrom=chrom,
                            mapped=count,offset=offset,size_bytes=path.stat().st_size,sha256=sha(path)))
    record(bai,0,index)
    for (offset,_),file in zip(spans,files,strict=True):
        record(bam,offset,file)
    out = OUT/(person+"_ranges.tsv")
    if out.exists():
        check(rows(out)==[{k:str(v) for k,v in r.items()} for r in records], "Changed range")
    save(out,records)
    return index,files,spans,count


if __name__=="__main__":
    if sys.argv[1]=="metadata":
        metadata()
    else:
        for c, pair in (LATER if sys.argv[1]=="anatolia" else FOCAL).items():
            for code in pair[:2]:
                fetch(code.split(".")[0],c)
