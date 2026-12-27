"""Retrieve exactly one registered run into this study's disposable work area."""
from pathlib import Path
import hashlib
import json
import subprocess
import sys
import time

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
WORK = HERE/"work"
BIN = ROOT/"tools/mamba_bio/bin"
CACHE = ROOT/"shared_public/derived_calls/chr6_boundary"
FASTA = ROOT/"shared_public/refs/hs37d5/hs37d5.fa"
PREP = ROOT/"historical_network/24_tell_el_hesi_direction"

# ENA manifest and prior verified FASTQs, NCBI normalized-run XML for aligned data.
RUNS = {
    "wgs": ("ROQ4", "PRJEB107193", "ERR16914979", 700997727, "26f606c70abf34b142ba659eff7c469e",
            "6cbdce855356976119317c1b9831ad9b27d74401c7b170180b0fb4d919537af4"),
    "capture": ("ROQ4", "PRJEB107193", "ERR16914980", 562523849, "904e594316bed677efcfe37c8231a713",
                "b8371ae3d6adaed00350a65b56c7ab2f434f21fd83c2efa1fd8365e98bdd9861"),
    "erfurt": ("I13865.AG", "PRJEB53475", "ERR9837046", 67676249, "6028f4250182bb568bcca5ff18e8318b", None),
    "syria": ("R3359.SG", "PRJEB53564", "ERR9856820", 360978694, None,
              "1131fed35aa38610565d58411b3e0d1d41a9923531d5908c70cb4dbabfd252b6"),
}


def digest(path, algorithm="sha256"):
    with path.open("rb") as f:
        return hashlib.file_digest(f, algorithm).hexdigest()


def fetch(label):
    who, project, run, n, md5, sha = RUNS[label]
    if label == "syria":
        saved = ROOT/"shared_public/derived_calls/chr6_disagreements/ERR9856820_chr6/inputs.tsv"
        # The first Tell Masaikh read experiment froze the full normalized file.
        assert sha in saved.read_text()
        if md5 is None:
            sys.path.insert(0, str(ROOT/"historical_network/23_sidon_and_levant_trios"))
            import stage1a_trios_and_sidon_2m as base
            old = json.loads((base.S52_H5_DIR.parent/"bams_raw/R3359.download.json").read_text())
            assert old["sha256"] == sha and old["size_bytes"] == n
            md5 = old["md5"]
    if who == "ROQ4":
        name = run+".fastq.gz"
        url = f"http://ftp.sra.ebi.ac.uk/vol1/fastq/ERR169/0{run[-2:]}/{run}/{name}"
    else:
        name = run+".sra"
        url = f"https://sra-pub-run-odp.s3.amazonaws.com/sra/{run}/{run}"
    WORK.mkdir(exist_ok=True)
    raw, tmp = WORK/name, WORK/(name+".part")
    if not raw.exists():
        print("Starting", run, n, url, flush=True)
        cmd = [BIN/"aria2c", "-x", "4", "-s", "4", "-k", "10M", "--file-allocation=none",
               "--max-tries=20", "--retry-wait=8", "--timeout=120", "--connect-timeout=30",
               "--lowest-speed-limit=1K", "--continue=true", "--auto-file-renaming=false",
               "--summary-interval=60", "--console-log-level=warn", "--show-console-readout=false",
               "-d", WORK, "-o", tmp.name, url]
        for i in range(15 if name.endswith(".sra") else 60):
            status = subprocess.run(cmd).returncode
            if status == 0 and tmp.exists() and not Path(str(tmp)+".aria2").exists():
                break
            time.sleep(12)
        else:
            raise RuntimeError(f"Transfer incomplete for {run}")
        assert tmp.stat().st_size == n and digest(tmp, "md5") == md5
        assert sha is None or digest(tmp) == sha
        tmp.rename(raw)
    assert raw.stat().st_size == n and digest(raw, "md5") == md5
    actual = digest(raw)
    assert sha is None or sha == actual
    meta = dict(sample=who, input=name, source=project+"/"+run, bytes=n, sha256=actual, md5=md5, url=url)
    print("Verified", run, actual, flush=True)
    return raw, meta


if __name__ == "__main__":
    fetch(sys.argv[1])
