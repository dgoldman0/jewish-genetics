"""Align sequence counts and reproduce the archived Dobrić result before testing the reads."""
from collections import Counter
from types import SimpleNamespace as NS
from pathlib import Path
import sys
import cyvcf2
import h5py
import numpy as np

from registry import OUT, WORK, SRC, PEOPLE, rows, save, source, verify, check

sys.path[:0] = [str(SRC/"eleven"),str(SRC/"ten")]
from model import posterior, group, score_rows, fmt
from predictions import fixed, calls

LO,MID,HI = 51.25,52.75,54.25
INTERVALS = dict(right=(MID,HI),left=(LO,MID),full=(LO,HI))
QUARTERS = {f"quarter{i+1}":(LO+.75*i,LO+.75*(i+1)) for i in range(4)}


def load(paths):
    paths["I26709_18"] = WORK/"I26709_18.npz"
    verify(paths["I26709_18"],rows(OUT/"counts.tsv")[0])
    data = {}
    for name in PEOPLE:
        with np.load(paths[name+"_18"]) as m:
            pos,v = m["pos"]+1,m["bases"]
            check(v.shape==(len(pos),3,4) and (np.diff(pos)>0).all(),name)
            data[name] = (pos,v)
    with np.load(paths["map.npz"]) as m:
        t = m["take"]
        x = t[m["chrom"][t]==18]
        bp,cm = m["bp"][x],m["cm"][x]
        panel = m["bp"][m["chrom"]==18]
    offset = 0
    for i in range(1,18):
        with h5py.File(paths[f"grid_{i}"],"r") as f:
            offset += len(f["variants/POS"])
    with h5py.File(paths["grid_18"],"r") as f:
        grid = f["variants/POS"][:]
        ref,alt = [f["variants/"+k][:].astype(str) for k in ("REF","ALT")]
    check(len(panel)==37150 and offset==987721 and len(grid)==33914 and (np.diff(grid)>0).all() and
          (np.diff(cm)>=0).all() and (np.diff(bp)>0).all(),"Map axes")
    with np.load(paths["extra_I26709.AG"]) as z:
        gt = z["gt"][offset:offset+len(grid)]
        gp = z["gp"][offset:offset+len(grid)]
        good = gp.max(1)>=.99
        check(np.array_equal(gp[np.arange(len(grid)),gt.sum(1)]>=.99,good),"Phase confidence")
    return NS(bp=bp,cm=cm,panel=panel,grid=grid,ref=ref,alt=alt,gt=gt,good=good,data=data)


def at(pos,obs):
    bp,mat = obs
    ix = np.searchsorted(bp,pos)
    out = np.zeros((len(pos),2,4),"i8")
    ok = (ix<len(bp))&(bp[np.minimum(ix,len(bp)-1)]==pos)
    out[ok] = mat[ix[ok],:2]
    return out


def ordered(mat,ref,alt):
    i = np.arange(len(mat))
    a,b = [mat[i,:,np.searchsorted(np.array(list("ACGT")),x)] for x in (ref,alt)]
    return np.stack((a,b,mat.sum(2)-a-b),axis=-1)


def reference(paths,g):
    lo,hi = np.ceil(np.interp([LO,HI],g.cm,g.bp)).astype(int)
    check((lo,hi)==(29547705,33792522),"Earlier physical interval")
    meta = {r["sample"]:r["super_pop"] for r in rows(paths["meta"])}
    reader = cyvcf2.VCF(str(paths["donors"]))
    eur = np.array([meta[k]=="EUR" for k in reader.samples])
    check(len(eur)==2504 and eur.sum()==503,"Donors")
    region = f"18:{lo}-{hi-1}"
    pos = [r.POS for r in reader(region)]
    counts = Counter(pos)
    seen = [at(np.array(pos),g.data[k]) for k in PEOPLE[:2]]
    usable = np.flatnonzero((seen[0][:,0].sum(1)>0)&(seen[1][:,0].sum(1)>0))
    candidate = {pos[k] for k in usable if counts[pos[k]]==1}
    sites,haps = [],[]
    for r in reader(region):
        if r.POS not in candidate:
            continue
        a = r.genotype.array()
        check(len(r.ALT)==1 and len(r.REF)==len(r.ALT[0])==1 and a[:,2].all() and a.min()>=0 and a.max()<=1,
              "Biallelic phased reference")
        hap = a[eur,:2].ravel()
        if .05<=hap.mean()<=.95:
            sites.append((r.POS,r.REF,r.ALT[0],a[:,:2].mean()))
            haps.append(hap.astype("u1"))
    reader.close()
    bp = np.array([r[0] for r in sites])
    ref,alt,world = (np.array([r[i] for r in sites]) for i in (1,2,3))
    reads = np.array([ordered(at(bp,g.data[k]),ref,alt) for k in PEOPLE])
    ok = (reads[:2,:,0,2]==0).all(0)
    bp,ref,alt,world,reads = bp[ok],ref[ok],alt[ok],world[ok],reads[:,ok]
    tight = (reads[:2,:,1,:2].sum(2)>0).all(0)&(reads[:2,:,1,2]==0).all(0)
    haps = np.stack(haps,axis=1)[:,ok]
    check(len(bp)==755 and tight.sum()==654 and (np.diff(bp)>0).all(),"Original variants")
    h = NS(bp=bp,cm=np.interp(bp,g.bp,g.cm),ref=ref,alt=alt,world=world,haps=haps,
           freq=haps.mean(0),reads=reads,tight=tight,panel=np.isin(bp,g.panel),
           tv=np.isin(ref,["A","G"])!=np.isin(alt,["A","G"]),post={},sure=[])
    for j,arm in enumerate(("primary","strict")):
        a,b = reads[:2,:,j,:]
        h.sure.append(fixed(a[:,[1,0,2]],b[:,[1,0,2]]))
        h.post[arm] = posterior(reads[:2,:,j,0],reads[:2,:,j,1],h.freq)
    h.post["global"] = posterior(reads[:2,:,0,0],reads[:2,:,0,1],h.world)
    return h


def replay(h,g,dest):
    _,x,y = np.intersect1d(h.bp,g.grid,assume_unique=True,return_indices=True)
    check(len(x)==524 and (g.ref[y]==h.ref[x]).all() and (g.alt[y]==h.alt[x]).all(),"Saved imputation grid")
    h.ongrid = np.isin(h.bp,g.grid)
    phase = np.full((1,2,len(h.bp)),3,"u1")
    phase[0][:,x] = g.gt[y].T
    h.phase = phase
    h.imp = np.full(len(h.bp),3,"u1")
    h.imp[x[g.good[y]]] = g.gt[y[g.good[y]]].sum(1)
    target = group("imputed",["I26709.AG"],h.imp[None,:],[1],[1],h.bp,h.cm,h.tv,["none"])
    result, = list(score_rows(target,h))
    old, = [r for r in source("screen") if r["id"]=="I26709.AG"]
    check(all(str(result[k])==v for k,v in old.items() if k!="cohort"),"Archived individual result")
    save(dest/"imputed.tsv",[result])
    qc = []
    for j,arm in enumerate(("primary","strict")):
        mat = ordered(at(g.grid,g.data["I26709"]),g.ref,g.alt)[:,j]
        gt = g.gt.sum(1)
        sites = g.good&(gt!=1)&(mat[:,2]==0)&(mat[:,:2].sum(1)>=3)&(mat[:,:2].min(1)==0)
        wrong = sites&((mat[:,1]>0)!=(gt==2))
        tv = np.isin(g.ref,["A","G"])!=np.isin(g.alt,["A","G"])
        check(sites.sum()>100 and wrong.sum()<.03*sites.sum(),"Allele orientation")
        qc.append(dict(arm=arm,n=int(sites.sum()),wrong=int(wrong.sum()),
                       tv=int((sites&tv).sum()),tv_wrong=int((wrong&tv).sum())))
    save(dest/"orientation.tsv",qc)


def phase_check(h,dest):
    evidence,detail = [],[]
    for j,arm in enumerate(("primary","strict")):
        a = h.reads[2,:,j]
        pred = h.sure[j]
        called = calls(a[:,[1,0,2]])
        valid = h.tight if j else np.ones(len(pred),bool)
        for i in np.flatnonzero(valid&(pred>=0)):
            expected = int(pred[i])
            ref,alt,other = map(int,a[i])
            genotype = int(called[i]) if not other else -1
            item = dict(arm=arm,bp=h.bp[i],cm=fmt(h.cm[i]),tv=int(h.tv[i]),ref=h.ref[i],alt=h.alt[i],
                        predicted_alt=expected,copy1=int(h.phase[0,0,i]) if h.imp[i]<3 else "NA",
                        copy2=int(h.phase[0,1,i]) if h.imp[i]<3 else "NA",ref_reads=ref,alt_reads=alt,
                        other=other,support=int(a[i,expected]),opposite=int(a[i,1-expected]),
                        called_alt=genotype,conflict=int(genotype==2*(1-expected)))
            evidence.append(item)
            if h.imp[i]<3 and h.phase[0,0,i]!=expected:
                detail.append(item)
    check(len(detail)==8,"Primary and strict phase checks")
    save(dest/"predictions.tsv",evidence)
    save(dest/"phase_check.tsv",detail)
