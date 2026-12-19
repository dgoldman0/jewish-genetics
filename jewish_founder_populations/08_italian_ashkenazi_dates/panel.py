"""Public comparison groups, time families and common units."""
from pathlib import Path
import sys
import numpy as np
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent))
from public import (ROOT,TRACK,MED,ITA,EAST,BEHAR,SITES,AADR,TS,SHARED,
                    read,dump,Evidence,digest,freq)
from medieval import NETWORK,CORE,people,arrays,map37,extract
WORK=HERE/'work'
OUT=HERE/'outputs'
IMP=ROOT/'tarrega_erfurt_kinship/03_diploid_imputation_ancibd'
KG='1000 Genomes Project 20130502 GRCh37, doi:10.1038/nature15393'
SOURCE=BEHAR+', '+SITES+', '+AADR
GROUPS=('IA','II','AA','IE','AE','EE')
KINDS=('modern','mixed','medieval')
N={'I':10,'A':18,'E':12}
EDGES=(8,10,12,16,20)
LENGTHS=(4,6,7,8,9,10,11,12,13,14,16,18,20,24,32,40)
FAMILIES=('early','intermediate','late','two_periods')

def resume():
    e=Evidence(HERE)
    e.manifest={r['source']:r for r in read(OUT/'inputs.tsv')}
    return e

def counts(x):
    return np.histogram(x,bins=[*EDGES,np.inf])[0]

def pairs(sizes):
    return np.array([sizes[i]*sizes[j] if i!=j else sizes[i]*(sizes[i]-1)//2 for i,j in GROUPS])

def checked(x,y):
    n=int(((x<3)&(y<3)).sum())
    op=int((((x==2)&(y==0))|((x==0)&(y==2))).sum())
    return n,op,n>=75 and op*100<=n
