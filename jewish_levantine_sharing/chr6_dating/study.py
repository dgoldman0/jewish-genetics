"""Public resources and fixed decisions for the chromosome 6 dating checks."""
from pathlib import Path
import hashlib
import sys

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
WORK, OUT = HERE/"work", HERE/"outputs"
PRIOR = HERE.parent/"chr6_reconstruction"
EDGE = HERE.parent/"chr6_disagreements"
SURVEY = ROOT/"historical_network/22_levant_medieval_jewish_geva"
MS = ROOT/"jewish_founder_populations/07_dating_shared_copies/work/mslibs"
GND = Path.home()/"genetic-network-discovery/tools/experimental"
sys.path[:0] = list(map(str, (MS, SURVEY, GND)))
import stage2_geva_and_gamma_dating as old
from stage2_geva_and_gamma_dating import read_tsv as read, write_tsv as write, np
from scan_consensus import build_consensus_template

KG = old.KG_REF_DIR/"ALL.chr6.biallelic_snps.bcf"
MAP = old.KG_GMAP_DIR/"chr6.b37.gmap.gz"
HG = WORK/"hgdp.chr6.bcf"
AA = WORK/"ancestral.tsv"
PANEL = PRIOR/"work/chr6.npz"
CID = "CL06_R3359_100Mb"
FIRST, LAST = 100289626, 106369045
START = 100403515
WINDOWS = {"full": (FIRST, LAST), "after_six": (START, LAST),
           "trim250k": (FIRST+250000, LAST), "erfurt": (102609098, 106350725)}
R, T, E = "R3359.SG", "ROQ4", "I13865.AG"


def digest(p):
    with p.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def table(name):
    result = read(SURVEY/"outputs"/(name+".tsv"))
    assert result, name
    return [r for r in result if r.get("cluster_id", CID) == CID]


def save(name, rows, fields=None):
    write(OUT/(name+".tsv"), rows, fields)


def modern_panel():
    book = read(old.KG_PANEL_FILE)
    ids = [s for pop in ("TSI", "IBS", "CEU", "GBR")
           for s in sorted(r["sample"] for r in book if r["pop"] == pop)[:50]]
    assert len(set(ids)) == 200
    return ids


def coordinates():
    convert = old.ExactLiftover(old.CHAIN_FILE).lift_37_to_38
    lo, hi = (convert("6", p) for p in (FIRST, LAST))
    assert not lo[1] and not hi[1] and hi[0] > lo[0]
    return f"chr6:{lo[0]-2000000}-{hi[0]+2000000}"
