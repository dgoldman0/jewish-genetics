"""Inputs common to the public date tests."""
from pathlib import Path
import sys
import numpy as np

HERE=Path(__file__).resolve().parent
PRE=HERE.parent/'06_shared_copies'
sys.path[:0]=[str(HERE),str(HERE.parent),str(PRE)]
from public import ROOT,BEHAR,SITES,AADR,TS,EAST,read,dump,digest,Evidence
from config import KG,REF,IMP,CASES,SEEDS,NETWORK

WORK=HERE/'work'
OUT=HERE/'outputs'
LAB=BEHAR+', '+SITES+', '+KG
DATES=(300,700,1050,1225)
OFFSET=(2000-1325)/28
MU=1.25e-8
PAIRS=((0,1),(0,2),(1,2))

def resume():
    e=Evidence(HERE)
    e.manifest={r['source']:r for r in read(OUT/'inputs.tsv')}
    return e

def load(c):
    with np.load(PRE/f'work/chr{c}.npz') as data:
        return dict(data)

def fixed(d):
    g=np.vstack((d['modern'],d['gt'].sum(0)))
    keep=d['valid']&(g[:2]<3).all(0)&(d['gp']>=.90)
    assert not (keep&(g==0).any(0)&(g==2).any(0)).any()
    return np.where(keep,np.where((g==0).any(0),0,np.where((g==2).any(0),1,-1)),-1)
