"""GRCh37 public array pair and frozen interval."""
from pathlib import Path
import sys
import numpy as np
HERE=Path(__file__).resolve().parent
TRACK=HERE.parent
PRE=TRACK/'06_shared_copies'
PREV=TRACK/'08_italian_ashkenazi_dates'
sys.path[:0]=[str(HERE),str(TRACK),str(PRE)]
from public import (ROOT,SHARED,TS,BEHAR,BRAY,COHORT,AADR,MED,ITA,read,dump,digest,Evidence,freq,corr)
from medieval import people,arrays
from config import KG,REF,IMP,SEEDS
WORK=HERE/'work'
OUT=HERE/'outputs'
JAR=PRE/'work/beagle.27Feb25.75f.jar'
PAIR=(216,87)
LO,HI=148727355,170175324
PER=64
TYPES=('full','switch','unrelated')
LABELS=['observed']+sum(([k]*PER for k in TYPES),[])

def resume():
    e=Evidence(HERE)
    e.manifest={r['source']:r for r in read(OUT/'inputs.tsv')}
    return e
