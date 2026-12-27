"""Coordinates, public resources and assay order for the historical trio."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
WORK,OUT = HERE/"work",HERE/"outputs"
PARENT,ROOT = HERE.parent,HERE.parents[1]
CARRIERS = PARENT/"chr6_carriers"
BOUNDARY = PARENT/"chr6_boundary"
CACHE = ROOT/"shared_public/derived_calls/chr6_boundary"
SURVEY = ROOT/"historical_network/22_levant_medieval_jewish_geva"
sys.path.insert(0,str(PARENT/"chr6_reconstruction"))
from panel import read,save,digest,record,GND,old,np,h5py,HIST,FLIP,h5_map,bcf,gmap

WORK.mkdir(exist_ok=True)
OUT.mkdir(exist_ok=True)
T,E,R = IDS = ("ROQ4","I13865.AG","R3359.SG")
PAIRS = {"TE":(0,1),"TR":(0,2),"ER":(1,2)}
INTERVALS = {r["test"]:(int(r["lo"]),int(r["hi"])) for r in read(CARRIERS/"outputs/spans.tsv")}
TE,TR,ER,ALT = (INTERVALS[k] for k in ("long","reference","erfurt","short"))
assert (TE,TR,ER,ALT)==((91646159,106805167),(100289626,106369045),
                       (102609098,106350725),(92432608,103229346))
BOUNDS = dict(long=TE,alternative=ALT,syrian=TR,common=ER,short=(ER[0],ALT[1]),
              before=(TE[0],TR[0]-1),disputed=(TR[0],ER[0]-1),
              tip=(ER[1]+1,TR[1]),after=(TR[1]+1,TE[1]),beyond=(ALT[1]+1,ER[1]))
TOOL = "Genetic Network Discovery f52336dbb1191c93cae9d7acfa62d5f33b835cd1"
H5 = (old.H5_35_DIR/"ch6.h5",old.S52_H5_DIR/"ch6.h5")
TAGS = sorted(int(r["bp"]) for n in ("six","tags") for r in
              read(PARENT/"chr6_disagreements"/"outputs"/(n+".tsv")))


def out(name,rows,fields=None):
    save(OUT/(name+".tsv"),rows,fields)


def load(name="observed"):
    with np.load(WORK/(name+".npz")) as d:
        return dict(d)


def inside(bp,span):
    lo,hi = BOUNDS[span] if isinstance(span,str) else span
    return (bp>=lo)&(bp<=hi)


def rnd(x):
    return round(float(x),7) if np.isfinite(x) else "."


def tv_mask(ab):
    return ~np.isin(ab,["AG","GA","CT","TC"])


def indices(bp,x):
    j=np.searchsorted(bp,x)
    assert np.array_equal(bp[j],x)
    return j
