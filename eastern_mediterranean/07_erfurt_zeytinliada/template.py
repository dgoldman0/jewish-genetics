"""Fix the Erfurt alleles before looking at any Anatolian genotypes."""
import argparse
from pathlib import Path

import h5py
import numpy as np

from prepare import CODES, C, INNER, H5_SHA, OUT, WORK, PRIOR, check, rows, save, setup, sha

TRAINERS = CODES[0],CODES[2]


def reconstruct(path, dest):
    setup()
    check(path.stat().st_size==2089071 and sha(path)==H5_SHA,"Prior chromosome 19 imputation")
    seg, = [r for r in rows(PRIOR/"erfurt_ancibd_segments.tsv")
            if {r["iid1"],r["iid2"]}==set(TRAINERS) and int(r["ch"])==C]
    check((float(seg["start_cm"]),float(seg["end_cm"]))==INNER and seg["ibd_type"]=="IBD1", seg)
    left,right = int(seg["start_bp"]),int(seg["end_bp"])
    with h5py.File(path) as f:
        people = f["samples"][:].astype(str).tolist()
        check(len(people)==32 and CODES[1] not in people,"Training roster")
        pos = f["variants/POS"][:]
        take = (pos>=left)&(pos<=right)
        bp = pos[take]
        cm = f["variants/MAP"][:][take].astype(float)*100
        af = f["variants/AF_ALL"][:][take].astype(float)
        ref,alt = (f["variants/"+k][:][take].astype("S1").view("u1") for k in ("REF","ALT"))
        gp = f["calldata/GP"][:][take][:,[people.index(k) for k in TRAINERS],:]
    check(np.all(np.diff(bp)>0) and np.all(np.diff(cm)>=0) and len(bp)==int(seg["n_snps"])
          and tuple(np.round(cm[[0,-1]],4))==INNER and np.isfinite(gp).all(),"Mapped interval")
    pass_af = (af>=.05)&(af<=.95)
    confident = gp.max(2)>=.99
    high = pass_af & confident.all(axis=1)
    gt = gp.argmax(2)
    homo_alt = (gt==2).any(axis=1)
    homo_ref = (gt==0).any(axis=1)
    conflict = homo_alt & homo_ref
    fixed = high & (homo_alt ^ homo_ref)
    with np.load(WORK/"map.npz") as z:
        sites = z["take"]
        on = np.flatnonzero(z["chrom"][sites]==C)
        match = np.intersect1d(bp,z["bp"][sites[on]],return_indices=True)
        _,i,d = match
        j = on[d]
        a,b = z["first"][sites[j]], z["second"][sites[j]]
        ok = ((a==ref[i])&(b==alt[i]))|((a==alt[i])&(b==ref[i]))
        ok &= ~np.isin(a+b,[ord("C")+ord("G"),ord("A")+ord("T")])
        valid = ok & fixed[i]
        v = i[valid]
        first = a[valid]==np.where(homo_alt[v],alt[v],ref[v])
        freq = np.where(homo_alt[v],af[v],1-af[v])
        grid = j[valid]
        tv = z["tv"][sites[grid]]
        data = dict(index=grid,bp=bp[v],cm=cm[v],first=first,freq=freq,tv=tv,homo=gt[v]!=1)
    np.savez(WORK/"template.npz",**data)
    audit = dict(trainer1=TRAINERS[0],trainer2=TRAINERS[1],start_bp=left,end_bp=right,sites=len(bp),
                 pass_af=int(pass_af.sum()),joint_high=int(high.sum()),
                 conflicts=int((high&conflict).sum()),both_het=int((high&~homo_alt&~homo_ref).sum()),
                 fixed=int(fixed.sum()),projected=len(v),tv=int(tv.sum()),
                 two_homo=int(data["homo"].all(axis=1).sum()),sha256=sha(WORK/"template.npz"))
    save(dest/"template.tsv",[audit])
    print(audit)


if __name__=="__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("h5",type=Path)
    ap.add_argument("--out",type=Path,default=OUT)
    args = ap.parse_args()
    reconstruct(args.h5,args.out)
