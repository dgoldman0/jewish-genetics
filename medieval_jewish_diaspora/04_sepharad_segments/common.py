"""Shared identifiers for the public Tàrrega comparison."""
import csv
from pathlib import Path
from hashlib import sha256

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
OUT = HERE / "outputs"
WORK = HERE / "work"
OLD = ROOT / "medieval_tsarfat/02_diaspora_ibd_and_european_source"
KIN = ROOT / "tarrega_erfurt_kinship"
ARCH = KIN / "06_historical_archival_cross_check"
SITE = HERE.parent / "01_sepharad_diaspora/outputs"
PRIOR = ROOT / "medieval_tsarfat/03_demographic_separation/outputs"
IBERIAN = ("ROQ2","ROQ3","ROQ13")
WEST = ("ROQ1","ROQ4","ROQ5","ROQ7")
ALL = IBERIAN + WEST
SETS = {"Town": ALL, "Iberian": IBERIAN, "Western": WEST,
        "Omit2": IBERIAN[1:], "Omit13": IBERIAN[:2]}
NAMES = {"Morocco_Jew":"Morocco", "Maghreb_Other_Jew":"Other_Maghreb", "Italy_Jew":"Italy",
         "Balkan_Sephardic":"Bulgaria", "Turkish_Sephardic":"Turkey"}
TARGET = tuple(NAMES.values())
CONTROLS = ("Europe","Levant","Moroccan_controls","Middle_East_J","Ashkenazi")
OTHER = ("AlgeriaJew","LibyaJew","TunisiaJew")
ACCESS = "PRJEB107193, PRJEB53475, PRJEB106907, Behar et al. 2013 khazar3, Estonian Biocentre"
ORIG = OLD / "stage1_diaspora_ibd_khazar3.py"
CALLS = OLD / "outputs/diaspora_ibd_top_tracts.tsv"
SRC = {ORIG: ACCESS, CALLS: ACCESS, OLD/"outputs/inputs.tsv": ACCESS,
       OLD/"outputs/diaspora_ibd_indiv_summary.tsv": ACCESS,
       OLD/"outputs/diaspora_ibd_qc_gates.tsv": ACCESS,
       OLD/"outputs/diaspora_ibd_sphere_summary.tsv": ACCESS,
       PRIOR/"map_inputs.tsv": "AADR v66.p1 GRCh37, Zenodo 4992532",
       SITE/"burials.tsv": "PRJEB107193", SITE/"sharing.tsv": ACCESS,
       ARCH/"outputs/inputs.tsv": "doi:10.3390/genes17030358",
       ARCH/"analyze_archival_cross_check.py": "doi:10.3390/genes17030358",
       KIN/"03_diploid_imputation_ancibd/outputs/bam_qc_damage.tsv":"PRJEB107193",
       PRIOR/"roster.tsv":"PRJEB53475, PRJEB106907, AADR v66.p1",
       HERE.parent/"03_eastern_affinity/outputs/tarrega.tsv":"PRJEB107193",
       HERE.parent/"03_eastern_affinity/outputs/alignment.tsv":"AADR v66.p1, Behar et al. 2013 khazar3"}


def read(p):
    with p.open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


def rows(key):
    return read(OUT/(key+".tsv"))


def write(key, data):
    out = list(data)
    with (OUT/(key+".tsv")).open("w") as f:
        w = csv.DictWriter(f, fieldnames=list(out[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(out)


def record(path, name, accession):
    return dict(source=str(name), accession=accession, size_bytes=path.stat().st_size,
                sha256=sha256(path.read_bytes()).hexdigest())


def classify(group, cat, iid):
    if iid=="sephardic11bel":
        return "Europe_Seph_unresolved"
    if group in NAMES:
        return NAMES[group]
    if group in ("Western_Ashkenazi","Eastern_Ashkenazi"):
        return "Ashkenazi"
    if group in ("Iraq_Jew","Iran_Kurd_Jew","Yemen_Jew"):
        return "Middle_East_J"
    return {"Control_Europe":"Europe","Control_Levant":"Levant",
            "Control_NorthAfrica":"Moroccan_controls"}.get(cat,group)
