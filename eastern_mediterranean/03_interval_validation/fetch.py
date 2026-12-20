"""Resolve the submitted ENA files. Download one Croatian alignment at a time."""
import csv
import hashlib
import os
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import subprocess
import sys
import time

ROOT = Path(__file__).resolve().parent
OUT, WORK = ROOT/"outputs", ROOT/"work"
IDS = ("I35010", "I35095", "syr005", "syr013")
RUNS = ("ERR12121341", "ERR12121349", "ERR4337737", "ERR4337738")
CHUNK = 8 << 20
FIELDS = ("run_accession,sample_accession,sample_alias,experiment_title,library_name,submitted_ftp,"
          "submitted_bytes,submitted_md5,fastq_ftp,fastq_bytes,fastq_md5")


def check(ok, msg):
    if not ok:
        raise ValueError(msg)


def read(path):
    with Path(path).open(newline="", encoding="utf8") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def save(path, records, fields=None):
    rows = list(records)
    path.parent.mkdir(exist_ok=True, parents=True)
    with path.open("w", newline="", encoding="utf8") as f:
        w = csv.DictWriter(f, fields or list(rows[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def sha(path, algorithm="sha256"):
    h = hashlib.new(algorithm)
    with Path(path).open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 22), b""):
            h.update(chunk)
    return h.hexdigest()


def metadata():
    result = []
    folder = WORK/"metadata"
    folder.mkdir(exist_ok=True, parents=True)
    for project in ("PRJEB66422", "PRJEB38008"):
        path = folder/(project+".tsv")
        if not path.exists():
            url = ("https://www.ebi.ac.uk/ena/portal/api/filereport?accession="+project+
                   "&result=read_run&fields="+FIELDS+"&format=tsv")
            subprocess.run(["curl", "-fsSL", url, "-o", str(path)], check=True)
        for row in read(path):
            run = row["run_accession"]
            if run not in RUNS:
                continue
            name = IDS[RUNS.index(run)]
            check(name == row["sample_alias"], "Sample alias")
            for url, size, md5 in zip(*(row["submitted_"+k].split(";") for k in ("ftp","bytes","md5")),
                                      strict=True):
                check(url.startswith("ftp.sra.ebi.ac.uk/vol1/run/") and "/"+run+"/"+name in url, url)
                result.append(dict(person=name, project=project, sample=row["sample_accession"], run=run,
                                   url="https://"+url, size_bytes=int(size), md5=md5))
    check(len(result) == 6 and {r["person"] for r in result} == set(IDS), "Expected six files")
    save(OUT/"archive.tsv", sorted(result, key=lambda r: r["url"]))


def download(r):
    url, size = r["url"], int(r["size_bytes"])
    file = WORK/Path(url).name
    started = time.monotonic()
    if not file.exists():
        count = (size+CHUNK-1)//CHUNK
        def part(i):
            start = CHUNK*i
            stop = min(size, start+CHUNK)
            dest = WORK/(r["person"].lower()+"_"+str(i)+".range" if file.suffix == ".bam" else file.name+".range")
            for attempt in range(6):
                length = dest.stat().st_size if dest.exists() else 0
                if length == stop-start:
                    return dest
                check(length < stop-start, "Oversized partial file")
                cmd = ["curl", "-fsSL", "--connect-timeout", "22", "--max-time", "75", "--range",
                       f"{start+length}-{stop-1}", "--max-filesize", str(stop-start-length),
                       "-w", "%{http_code}", "-o", str(dest)+".part", url]
                p = subprocess.run(cmd, capture_output=True, text=True)
                path = Path(str(dest)+".part")
                if p.stdout == "206" and path.exists():
                    check(0 < path.stat().st_size <= stop-start-length, "Invalid response length")
                    with dest.open("ab") as f:
                        f.write(path.read_bytes())
                    path.unlink()
                    if dest.stat().st_size == stop-start:
                        return dest
                time.sleep(1+attempt)
            raise RuntimeError(f"Retry {file.name} part {i}")
        paths = []
        with ThreadPoolExecutor(max_workers=8) as pool:
            for i, path in enumerate(pool.map(part, range(count)), 1):
                paths.append(path)
                if i % 16 == 0 or i == count:
                    print(file.name, i, count, round(time.monotonic()-started, 2), "seconds", flush=True)
        temp = file.with_suffix(file.suffix+".assembling")
        with temp.open("wb") as f:
            for path in paths:
                f.write(path.read_bytes())
        check(temp.stat().st_size == size and sha(temp, "md5") == r["md5"], "Archive digest mismatch")
        os.replace(temp, file)
        for path in paths:
            path.unlink()
    check(file.stat().st_size == size and sha(file, "md5") == r["md5"], file)
    return dict(**r, sha256=sha(file))


if __name__ == "__main__":
    if sys.argv[1] == "metadata":
        metadata()
    else:
        person = sys.argv[1]
        check(person in IDS[:2], "Croatia only")
        files = [r for r in read(OUT/"archive.tsv") if r["person"] == person]
        check(len(files) == 2, "Nuclear alignment and index")
        save(OUT/(person+"_files.tsv"), [download(r) for r in files])
