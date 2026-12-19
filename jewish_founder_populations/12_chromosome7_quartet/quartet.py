"""Frozen interval and public source checks for the chromosome 7 comparison."""
from pathlib import Path
import itertools,sys
import numpy as np
HERE=Path(__file__).resolve().parent
TRACK=HERE.parent
SIX=TRACK/'06_shared_copies'
NINE=TRACK/'09_chromosome4_network'
PREV=TRACK/'11_repeated_haplotypes'
sys.path[:0]=[str(HERE),str(TRACK),str(SIX)]
from public import ROOT,SHARED,TS,MED,BEHAR,BRAY,read,dump,digest,Evidence,freq
from medieval import people,arrays
from config import KG,REF,JAR
WORK=HERE/'work'
OUT=HERE/'outputs'
FOCUS=(76,87,196,224)
LO,HI=4539599,8567347
GROUPS={'Italy_Jew':'I','Western_Ashkenazi':'W','Eastern_Ashkenazi':'E','France_Jew':'F'}
def table(name,folder=HERE):
    return read(folder/'outputs'/(name+'.tsv'))
def save(name,rows,keys=None):
    dump(OUT/(name+'.tsv'),rows,keys)
def resume():
    e=Evidence(HERE)
    e.manifest={r['source']:r for r in table('inputs')}
    return e
def bind(e,p):
    sources={r['source']:r for r in table('inputs',PREV)}
    old=sources[str(p.relative_to(ROOT))]
    return e.bind(p,old['accession'],old['sha256'])
def core(bp):
    return (bp>=LO)&(bp<=HI)
def load():
    with np.load(WORK/'panel.npz') as f:
        return dict(f)
def roster():
    return {int(r['index']):r['group'] for r in table('participants')}
def textids(xs):
    return ','.join(map(str,xs))
