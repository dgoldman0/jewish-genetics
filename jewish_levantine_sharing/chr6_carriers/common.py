"""Frozen public inputs of the two chromosome 6 checks."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
PARENT, ROOT = HERE.parent, HERE.parents[1]
PREV = PARENT/"chr6_reconstruction"
WORK, OUT = HERE/"work", HERE/"outputs"
WORK.mkdir(exist_ok=True)
OUT.mkdir(exist_ok=True)
sys.path.insert(0, str(PREV))
import panel as orig
from panel import read, save, record, digest, old, GND, np, h5py
import scan_consensus as sc

BUNDLE = (Path.home()/"adna-cross-site-kinship/64_global_coverage_expansion/"
          "10_unified_deep_sweep/work/partitioned_cohort")
PAIR = "R3359.SG", "ROQ4"
ER = "I13865.AG"
CONTROL = "SB676.SG", "ROQ2"
CHECKS = (ER, "I14903.AG", "I14741.AG.TW", "SI-45.SG")
REGIONS = {"primary": (100403515,106369045), "full": (100289626,106369045),
           "trim250": (100539626,106369045), "erfurt": (102609098,106350725),
           "control4": (11285331,17224345)}
LEFT, RIGHT = REGIONS["primary"]
SOURCE = "AADR v66.p1 doi:10.7910/DVN/FFIDCW and Study 64 41-panel collection"
MODERN = {"tarrega": (258,458), "erfurt": (47,168), "original": (418,462)}
ERFURT = ("I13865.AG", "I13863.AG.TW", "I13864.AG", "I13868.AG", "I14903.AG",
          "I14897.AG.TW", "I14904.AG", "I13869.AG")


def out(name, rows, fields=None):
    save(OUT/(name+".tsv"), rows, fields)


def previous(name):
    return read(PREV/"outputs"/(name+".tsv"))


def inp(name):
    return read(OUT/(name+".tsv"))
