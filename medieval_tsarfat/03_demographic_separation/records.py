"""Public tables and prespecified selections for the western and Erfurt comparison."""
import csv
from hashlib import sha256
from itertools import product
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
OUT = HERE / "outputs"
K = ROOT / "tarrega_erfurt_kinship"
ROH = K / "02_hap_roh_bottleneck/outputs"
IBD = K / "03_diploid_imputation_ancibd/outputs"
ARCHIVE = K / "06_historical_archival_cross_check"
TS = HERE.parent / "01_integrated_tsarfat_profile/outputs"
ERF = ROOT / "medieval_jewish_diaspora/02_eastern_ashkenaz"
WEST = ("ROQ1", "ROQ4", "ROQ5", "ROQ7")
CORE = ("I13861.AG", "I13863.AG.TW", "I13864.AG", "I13865.AG", "I13867.AG", "I13870.AG",
        "I14736.AG", "I14737.AG", "I14739.AG", "I14741.AG.TW", "I14851.AG", "I14903.AG")
ALT = "I14852.AG.TW"
AG = "I14852.AG"
ONLY_AG = tuple(k for k in CORE if k.endswith(".AG"))
ERF_ACC = "PRJEB53475, PRJEB106907"
ACC = "PRJEB107193, " + ERF_ACC
AADR = "AADR v66.p1 GRCh37, doi:10.7910/DVN/FFIDCW"
FILES = {
    IBD / "ancibd_segments.tsv": ACC, IBD / "ancibd_pair_summary.tsv": ACC,
    IBD / "bam_qc_damage.tsv": ACC, IBD / "inputs.tsv": ACC,
    K / "05_norwich_network_dates_diaspora/outputs/ibd_divergence_timing.tsv": ACC + ", PRJEB55223",
    ROH / "inputs.tsv": ACC + ", Zenodo 4992532",
    ROH / "haproh_summary.tsv": ACC, ROH / "haproh_segments.tsv": ACC,
    TS / "inputs.tsv": AADR, TS / "tsarfat_haproh_ne.tsv": ACC,
    TS / "tsarfat_af_divergence_fst.tsv": ACC, ERF / "outputs/roster.tsv": AADR,
    ERF / "outputs/inputs.tsv": AADR, ARCHIVE / "outputs/inputs.tsv": "10.1016/j.cell.2022.11.002 and 10.3390/genes17030358",
    ARCHIVE / "outputs/erfurt_bioarchaeology_isotopes.tsv": "10.1016/j.cell.2022.11.002",
    ROOT / "medieval_jewish_diaspora/03_eastern_affinity/outputs/tarrega.tsv": "PRJEB107193",
}


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


def write(name, rows):
    items = list(rows)
    with (OUT / (name+".tsv")).open("w") as f:
        w = csv.DictWriter(f, fieldnames=list(items[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(items)


def record(source, accession, content):
    return dict(source=str(source), accession=accession, bytes=len(content), sha256=sha256(content).hexdigest())


def samples():
    yield "primary", WEST, CORE
    yield "swap_kin", WEST[:-1]+(ALT,), CORE
    yield "swap_kin_AG", WEST[:-1]+(AG,), CORE
    yield "no_Twist", WEST, ONLY_AG
    for k in WEST+CORE:
        name = {"ROQ1": "trio", "ROQ7": "neither_kin"}.get(k, "omit_"+k)
        yield name, tuple(i for i in WEST if i != k), tuple(i for i in CORE if i != k)
    for i, j in product(("I13863.AG.TW", "I14851.AG"), ("I14741.AG.TW", "I14903.AG")):
        yield "omit_"+i+"_"+j, WEST, tuple(k for k in CORE if k not in (i, j))
    long_runs = ("I14736.AG", "I14739.AG", "I14741.AG.TW")
    yield "no_long_runs", WEST, tuple(k for k in CORE if k not in long_runs)
