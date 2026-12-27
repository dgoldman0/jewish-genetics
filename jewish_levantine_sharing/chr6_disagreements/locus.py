"""Public inputs of the chromosome 6 model comparison."""
from pathlib import Path
import hashlib
import json
import sys

HERE = Path(__file__).resolve().parent
ORIG = HERE.parent/"chr6_reconstruction"
sys.path.insert(0, str(ORIG))
from panel import read, save, record, digest, old, np, h5py, bcf, GND
from compare import load_runs

OUT, WORK = HERE/"outputs", HERE/"work"
WORK.mkdir(exist_ok=True)
ROOT = HERE.parents[1]
S52 = old.S52_H5_DIR.parent
REF = old.KG_REF_DIR
HAP = ROOT/"shared_public/haproh_ref/1000g1240khdf5/all1240/chr6.hdf5"
BIN = REF/"glimpse2_ref/chr6/1000G_chr6_6_99148073_103485598.bin"
CHUNKS = REF/"glimpse2_chunks/chunks_chr6.txt"
BIO = ROOT/"tools/mamba_bio/bin"
SAM = ROOT/"tools/mamba_sra/bin/sam-dump"
GL = ROOT/"tools/glimpse2/GLIMPSE2_phase_avx512"
ARCHIVE = ROOT/"shared_public/derived_calls/chr6_disagreements"
SRC = "PRJEB53564 ERR9856820"
SOURCE = S52/"bams_raw/R3359.download.json"
SRA = WORK/"ERR9856820.sra"
RAW = WORK/"chr6.bam"
SEEDS = (15052011, 13091, 40973)
CORE = (100289626, 106369045)
BLOCK = CORE[0]+250000
SEQ = read(ORIG/"outputs/sequence.tsv")
DIFF = [r for r in SEQ if r["excludes_modern_phase"] == "R3359.SG"]
SIX = [int(r["bp"]) for r in DIFF]
H, M = ("".join(r[k] for r in DIFF) for k in ("conditional_base", "modern_phase"))
assert (len(SEQ), len(SIX), H, M) == (269, 6, "CTTAGA", "TGCGAG")
START, END = SIX[0], SIX[-1]
PANEL = ORIG/"work/chr6.npz"
FOCAL = "R3359.SG"
OTHER = "ROQ4"


def verify_prior():
    for r in read(ORIG/"checksums.tsv"):
        assert digest(ORIG/"outputs"/r["file"]) == r["sha256"], r["file"]


def source():
    meta = json.loads(SOURCE.read_text())
    assert meta["genetic_id"] == FOCAL and meta["url"] == (
        "https://sra-pub-run-odp.s3.amazonaws.com/sra/ERR9856820/ERR9856820")
    assert meta["sha256"] == "1131fed35aa38610565d58411b3e0d1d41a9923531d5908c70cb4dbabfd252b6"
    return meta


def check_sra(path):
    meta = source()
    assert path.stat().st_size == meta["size_bytes"] == 360978694
    assert digest(path) == meta["sha256"]
    with path.open("rb") as f:
        assert hashlib.file_digest(f, "md5").hexdigest() == meta["md5"]


def chunk():
    row, = [line.split() for line in CHUNKS.read_text().splitlines() if line.split()[0] == "34"]
    assert row[2:4] == ["6:99148073-103485598", "6:99755641-102637937"]
    return 99755641, 102637937
