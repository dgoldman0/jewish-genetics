"""Common input, allele likelihood and linked simulation routines."""
from pathlib import Path
import argparse
import numpy as np

from register import ROOT, SRC, OUT, WORK, D, R, F, rows, save, check, verify, digest
from materials import files, source
from model import fmt, posterior
from predictions import calls


def inputs(medieval=True):
    parser = argparse.ArgumentParser()
    for name in ("cache","woman","infant","counts","prepared","imputed","dobric"):
        parser.add_argument(name,type=Path)
    parser.add_argument("--out",type=Path,default=OUT)
    args = parser.parse_args()
    paths = files(args)
    for r in rows(OUT/"inputs.tsv"):
        k,t = r["key"],r["kind"]
        if t=="local":
            verify(ROOT/r["file"],r)
        if k in ("donor1","te1","te1_idx","donor1_idx","dob18"):
            paths[k] = getattr(args,t)/r["file"]
            verify(paths[k],r)
    for k in ((D.split(".")[0],R) if medieval else ()):
        r, = rows(OUT/(k+"_counts.tsv"))
        verify(WORK/(k+".npz"),r)
    args.out.mkdir(parents=True,exist_ok=True)
    return paths,args.out


def interval_counts(pos,ref,alt,path,chrom):
    with np.load(path) as data:
        bp = data["bp"] if chrom==1 else data["pos"]+1
        check((np.diff(bp)>0).all(),"Sorted bases")
        _,a,b = np.intersect1d(pos,bp,assume_unique=True,return_indices=True)
        v = np.zeros((len(pos),2,4),"i8")
        v[a] = data["bases"][b,:2]
    i = np.arange(len(pos))
    alphabet = np.array(list("ACGT"))
    x,y = (v[i,:,np.searchsorted(alphabet,z)] for z in (ref,alt))
    return np.stack((x,y,v.sum(2)-x-y),axis=-1)


def usable(x):
    return (x[...,2]==0)&(x[...,:2].sum(-1)>0)


def readings(x):
    return calls(x[:,[1,0,2]])


def likelihood(ref,alt,p,q):
    """Log evidence for one proposed copy with ALT probability q vs population frequency p."""
    het = (ref+alt)*np.log(.5)
    lr,le = np.log(.99),np.log(.01)
    when_ref = np.logaddexp(np.log1p(-p)+lr*ref+le*alt,np.log(p)+het)
    when_alt = np.logaddexp(np.log(p)+lr*alt+le*ref,np.log1p(-p)+het)
    def total(t):
        return np.logaddexp(np.log(t)+when_alt,np.log1p(-t)+when_ref)
    with np.errstate(divide="ignore"):
        return total(q)-total(p)


def draw(rng,haps,n,copies):
    # Sample without replacement within each configuration, preserving phased linkage.
    a = rng.integers(len(haps)//2,size=(n,copies))
    for i in range(1,copies):
        while (bad:=(a[:,:i]==a[:,i,None]).any(1)).any():
            a[bad,i] = rng.integers(len(haps)//2,size=bad.sum())
    return haps[(2*a+rng.integers(2,size=a.shape)).T]


def q95(a):
    return float(np.quantile(a,.95,method="higher"))


def stats(z,score):
    z = np.round(z,7)
    score = round(float(score),7)
    return dict(n_trial=len(z),observed=fmt(score),median=fmt(np.median(z)),cut=fmt(q95(z)),
                ge=int((z>=score).sum()),above=int(score>q95(z)))


def people(dest):
    known = rows(SRC/"dobric_people.tsv")
    net = {r["person"]:r for r in source("network")}
    qc = {r["sample_id"]:r for r in rows(SRC/"quality.tsv")}
    prev = {r["id"]:r for r in source("quality")}
    result = []
    for k in [D,R,F,"I14820.AG","I14844.AG"]:
        p = prev[k]
        if k in net:
            r = net[k]
            check(all(r[i]==p[i] for i in ("build","full_date","damage","mt","review","assay")),k)
        else:
            r, = [r for r in known if r["master_id"]==k.split(".")[0]]
            check(all(r[i]==p[i] for i in ("build","full_date","damage","mt","review","assay")),k)
        if k in (F,R):
            check(abs(float(qc[k]["ct_5p_pos1_pct"])/100-float(p["damage"]))<.001,k)
        check(p["build"]=="GRCh37" and p["release"].lower()=="pass",k)
        result.append({i:p[i] for i in ("id","country","site","full_date","build","assay","damage","mt",
                                          "x","hapcon","review","warning","source")})
    save(dest/"people.tsv",result)
