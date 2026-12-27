"""Public runs for fixed regions. Normalized SRA for aligned records and ENA for ROQ4."""
from hashlib import file_digest
from pathlib import Path
import subprocess

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
TMP = HERE / "work"
BIN = ROOT / "tools/mamba_bio/bin"
CACHE = ROOT / "shared_public/derived_calls/tell_el_hesi_direction"
HESI, ERF, GR21, CAT, SYR = "I11095.AG", "I14741.AG.TW", "I13863.AG.TW", "ROQ4", "R3361.SG"
# Run, public project, format, bytes, MD5. NCBI efetch and Erfurt/Tàrrega manifest.
RUNS = {
    CAT: ("ERR16914979", "PRJEB107193", "fastq.gz", 700997727, "26f606c70abf34b142ba659eff7c469e"),
    HESI: ("ERR9806460", "PRJEB53219", "sra", 92419390, "8b8269336eafb9e9f37b415e056ba858"),
    ERF: ("ERR16136697", "PRJEB106907", "sra", 110326576, "c468a4ec4e79255bbebed3a58cbae83b"),
    GR21: ("ERR16136672", "PRJEB106907", "sra", 120609684, "9e3fb356339ece15539ae9ba442e0b16"),
    SYR: ("ERR9856986", "PRJEB53564", "sra", 454082915, "031af48d4459e5ff7d2b2acb3ac05b33"),
}
# Original aligned BAMs if the normalized file cannot supply hg19 coordinates.
ORIGINAL = {
    ERF: (316160137, "59218d8efa62c9b293f835d47614886a"),
    GR21: (320931596, "8602c11195ee8dbfa53ebaeda8d4567b"),
}


def sha(path, algorithm="sha256"):
    with path.open("rb") as f:
        return file_digest(f, algorithm).hexdigest()


def download(who, original=False):
    run, project, fmt, size, md5 = RUNS[who]
    if original:
        fmt = "bam"
        size, md5 = ORIGINAL[who]
        url = f"http://ftp.sra.ebi.ac.uk/vol1/run/ERR161/{run}/{who}.bam"
    elif fmt == "sra":
        url = f"https://sra-pub-run-odp.s3.amazonaws.com/sra/{run}/{run}"
    else:
        url = f"http://ftp.sra.ebi.ac.uk/vol1/fastq/ERR169/079/{run}/{run}.fastq.gz"
    TMP.mkdir(exist_ok=True)
    raw = TMP / f"{run}.{fmt}"
    part = TMP / (raw.name + ".part")
    if not raw.exists():
        print("Fetching", url, flush=True)
        subprocess.run([BIN/"aria2c", "-x", "4", "-s", "4", "-k", "10M", "--file-allocation=none",
                        "--max-tries=15", "--retry-wait=8", "--timeout=120", "--connect-timeout=30",
                        "--continue=true", "--auto-file-renaming=false", "--console-log-level=warn",
                        "--summary-interval=60", "--show-console-readout=false",
                        "-d", TMP, "-o", part.name, url], check=True)
        if Path(str(part)+".aria2").exists() or part.stat().st_size != size or sha(part,"md5") != md5:
            raise ValueError(f"Incomplete or corrupt transfer for {run}")
        part.rename(raw)
    if raw.stat().st_size != size or sha(raw,"md5") != md5:
        raise ValueError(f"Source changed for {run}")
    digest = sha(raw)
    print("Verified", run, size, digest, flush=True)
    return raw, dict(source=project + "/" + run, file=raw.name, size=size, sha256=digest, md5=md5, url=url)
