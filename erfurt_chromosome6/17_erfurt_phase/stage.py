"""Pin the design, archived public records, analysis inputs and tool version."""
import csv
import hashlib
import io
from pathlib import Path
import subprocess

HERE = Path(__file__).resolve().parent
WORK = HERE / "work"
REF = WORK / "refs"
OUT = HERE / "outputs"
ROOT = HERE.parents[1]
BASE = "106b6f0e7d9dbfd96dee97d1d25a9e6a54a1458d"
MERGED = "55a7070a9353e8bbc1eb403e4961be6c944020a4"
PLAN = "6f925494de1da2ce8d483b1578d6a06009a8db5c41beaf8d2c4d854a159be408"
# chr, original start and end (inclusive marker coordinates), midpoint cM
BOUNDS = {6: (16369767, 21971326, 37), 3: (30432472, 43101176, 59)}
QUARTET = (14, 19, 210, 136)
SIX = QUARTET + (181, 374)
BOY, MOM, FIRST, SECOND, HUNGARY = ("I14853.AG", "I14850.AG", "I14741.AG.TW", "I14851.AG", "A181025.AG")
SEEDS = (17101, 17102, 17103)


def design_sha():
    """Check the registered wording with the relative links it had at registration."""
    text = (HERE / "DESIGN.md").read_bytes()
    text = text.replace(b'](../../erfurt_family/16_erfurt_search/README.md)',
                        b'](../16_erfurt_search/README.md)')
    return hashlib.sha256(text).hexdigest()


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def read(path):
    with path.open(encoding="utf8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def save(path, rows):
    rows = list(rows)
    with path.open("x", encoding="utf8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def label(i):
    return f"B{i:04}"


def archive():
    refs, manifest = {}, []

    def add(key, source, accession, size, digest):
        require(key not in {r["key"] for r in manifest} and len(digest) == 64, key)
        manifest.append(dict(key=key, source=source, accession=accession, size_bytes=size, sha256=digest))

    def pin(name, file, merged=False):
        repo, rev = (ROOT.parent / "adna-cross-site-kinship", MERGED) if merged else (ROOT, BASE)
        data = subprocess.check_output(["git", "-C", repo, "show", rev + ":" + file])
        add(name, file, ("adna-cross-site-kinship" if merged else "jewish-genetics") + " " + rev, len(data), hashlib.sha256(data).hexdigest())
        refs[name] = data
        return list(csv.DictReader(io.StringIO(data.decode()), delimiter="\t"))

    def study(n, name):
        return f"modern_placement/{n}/outputs/{name}.tsv"

    prior = pin("prior", study("16_erfurt_search", "inputs"))
    for name in ("bray", "modern_qc", "historical", "strings", "linked"):
        pin(name, study("16_erfurt_search", name))
    pin("quality", study("04_backward", "quality"))
    pin("entries", "12_modern_network/outputs/entries.tsv", True)
    pin("roster", "medieval_tsarfat/02_diaspora_ibd_and_european_source/outputs/ashkenazi_cline_per_individual.tsv")
    lock = pin("modern", study("08_single_seed", "modern_lock"))
    for r in lock:
        if r["file"] in ("all.tsv", "both_arrays.npy"):
            add(r["file"], r["file"], "Study 8 public discovery register " + BASE, "", r["sha256"])
    for r in prior:
        if r["key"] in ("h5_6", "h5_3", "A_06.npy", "A_03.npy", "BB.npz", "snp", "annotation", "matrix"):
            add(r["key"], r["source"], r["accession"], r["size_bytes"], r["sha256"])
    docs = {}
    for track in ("09_chromosome4_network", "11_repeated_haplotypes"):
        for r in pin(track, f"jewish_founder_populations/{track}/outputs/inputs.tsv"):
            docs[Path(r["source"]).name] = r
    for name in ["beagle.27Feb25.75f.jar", "gse23636.bed", "gse23636.bim", "gse23636.fam"] + [
            f"ALL.chr{c}.biallelic_snps.bcf{suffix}" for c in BOUNDS for suffix in ("", ".csi")]:
        r = docs[name]
        add(name, r["source"], r["accession"], r["size_bytes"], r["sha256"])
    return refs, manifest


if __name__ == "__main__":
    require(design_sha() == PLAN, "design")
    refs, manifest = archive()
    REF.mkdir(parents=True)
    for name, data in refs.items():
        (REF / name).write_bytes(data)
    OUT.mkdir(exist_ok=True)
    if (OUT / "inputs.tsv").exists():
        require(read(OUT / "inputs.tsv") == [{k:str(v) for k,v in r.items()} for r in manifest],
                "existing manifest")
    else:
        save(OUT / "inputs.tsv", manifest)
    print(len(manifest), sha(OUT / "inputs.tsv"))
