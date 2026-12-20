"""Align public genotypes and the two sets of read counts by position and base on GRCh37."""
from collections import Counter
from types import SimpleNamespace as NS

import cyvcf2
import numpy as np

from materials import LO, HI, PAIR, check, source, rows

BASES = "ACGT"
COMP = str.maketrans("ACGT","TGCA")
FLIP = np.array([2,1,0,3],np.uint8)


def load_map(paths,people):
    with np.load(paths["map.npz"]) as m:
        t = m["take"]
        idx = t[(m["chrom"][t]==18)&(m["cm"][t]>=LO)&(m["cm"][t]<HI)]
        axis = t[m["chrom"][t]==18]
        bp,cm = m["bp"][axis],m["cm"][axis]
        within = np.flatnonzero((m["chrom"]==18)&(m["bp"]>=bp[0])&(m["bp"]<=bp[-1]))
        panel = m["bp"][m["chrom"]==18]
        ix = np.searchsorted(t,idx)
        block = NS(ix=ix,idx=idx,bp=m["bp"][idx],cm=m["cm"][idx],tv=m["tv"][idx],
                   first=m["first"][idx].view("S1").astype(str),second=m["second"][idx].view("S1").astype(str),
                   all_bp=bp,all_cm=cm,panel=panel,inside=within)
        with np.load(paths["matrix"]) as v:
            check(list(v["genetic_id"].astype(str))==[r["genetic_id"] for r in source("roster")],"Label order")
            for x,y in (("bp","bp37"),("chrom","chrom"),("tv","is_tv"),("cm","cm")):
                check(np.allclose(m[x][t],v[y],rtol=0,atol=1e-9),x)
            packed = v["packed_mat"]
            codes = (packed[:,ix//4]>>(6-2*(ix%4)).astype("u1"))&3
            del packed
    check(len(idx)==1454 and len(panel)==37150 and np.all(np.diff(panel)>0) and
          np.all(np.diff(bp)>0) and np.all(np.diff(cm)>=0),"Grid")
    block.ids = [r["id"] for r in people]
    block.raw = codes[[int(r["idx"]) for r in people]]
    check(not np.any(block.raw==1),"Unexpected diploid historical code")
    block.raw = np.where(block.raw==3,3,block.raw//2).astype("u1")
    block.original = [np.load(paths[k+".npy"],mmap_mode="r")[idx,0].astype("i8") for k in PAIR]
    return block


def variants(paths,g):
    # Interpolate at base positions, retaining the fixed half-open interval exactly.
    lo = int(np.floor(np.interp(LO,g.all_cm,g.all_bp)))-2
    hi = int(np.ceil(np.interp(HI,g.all_cm,g.all_bp)))+2
    region = f"18:{lo}-{hi}"
    donors = cyvcf2.VCF(str(paths["donors"]))
    tagged = cyvcf2.VCF(str(paths["diploid"]))
    meta = {r["sample"]:r["super_pop"] for r in rows(paths["meta"])}
    eu = np.array([meta[k]=="EUR" for k in donors.samples])
    check(len(eu)==2504 and eu.sum()==503,"1000 Genomes sample labels")
    check(len(tagged.samples)==32,"Imputation roster")
    seq = []
    for r in donors(region):
        check(len(r.ALT)==1 and r.REF in BASES and r.ALT[0] in BASES and r.REF!=r.ALT[0],"SNVs")
        seq.append((r.POS,r.REF,r.ALT[0],r.ID))
    pos = np.array([v[0] for v in seq])
    cm = np.interp(pos,g.all_bp,g.all_cm)
    counts = Counter(pos)
    keep = (cm>=LO)&(cm<HI)&np.array([counts[k]==1 for k in pos])
    block = NS(bp=pos[keep],cm=cm[keep],ids=tagged.samples)
    block.ref,block.alt,block.rs = [np.array([str(v[j]) for v in seq])[keep] for j in (1,2,3)]
    block.tv = np.isin(block.ref,["A","G"])!=np.isin(block.alt,["A","G"])
    block.panel = np.isin(block.bp,g.panel)
    block.grid = np.isin(block.bp,g.bp)
    # A reversed reference/alternate order is common. Align by base, never by column number.
    x,y = np.nonzero(block.grid)[0],np.searchsorted(g.bp,block.bp[block.grid])
    ok = (((g.first[y]==block.ref[x])&(g.second[y]==block.alt[x]))|
          ((g.first[y]==block.alt[x])&(g.second[y]==block.ref[x])))
    block.x,block.y = x[ok],y[ok]
    check(len(block.x)>1000 and (np.diff(block.bp)>0).all() and
          np.array_equal(block.tv[block.x],g.tv[block.y]),"Grid to reference")
    block.raw = np.full((len(g.ids),len(block.bp)),3,np.uint8)
    raw = g.raw[:,block.y]
    block.raw[:,block.x] = np.where(raw==3,3,raw^(g.first[block.y]==block.ref[block.x]))
    n = len(block.bp)
    block.gt = np.zeros((32,2,n),np.uint8)
    block.gp = np.zeros((32,n),np.float32)
    block.af = np.zeros(n)
    block.global_af = np.zeros(n)
    block.haps = np.empty((1006,n),np.uint8)
    j = 0
    stream = iter(tagged(region))
    v = next(stream,None)
    for k,r in enumerate(donors(region)):
        check((r.POS,r.REF,r.ALT[0],r.ID)==seq[k],seq[k])
        observed = None
        if v is not None:
            check(v.POS>=r.POS,"Imputed position missing in reference")
            if v.POS==r.POS:
                check((v.POS,v.REF,v.ALT[0],v.ID)==seq[k],seq[k])
                observed = v
                v = next(stream,None)
        if not keep[k]:
            continue
        a = r.genotype.array()
        check(a.shape==(2504,3) and a[:,2].all() and a.min()>=0 and a.max()<=1,"Donor genotype")
        block.haps[:,j] = a[eu,:2].ravel()
        block.af[j] = block.haps[:,j].mean()
        block.global_af[j] = a[:,:2].mean()
        if observed is None:
            j += 1
            continue
        b = observed.genotype.array()
        check(b.shape==(32,3) and b[:,2].all() and b.min()>=0 and b.max()<=1,"Phased genotype")
        check(abs(block.global_af[j]-observed.INFO.get("RAF"))<1e-5,"Reference frequency")
        block.gt[:,:,j] = b[:,:2]
        gp = observed.format("GP")
        check(np.isfinite(gp).all() and (abs(gp.sum(1)-1)<.005).all(),"Posterior")
        # Retain posterior support for the actual phased call.
        block.gp[:,j] = gp[np.arange(32),b[:,:2].sum(1)]
        check(np.all((gp.max(1)<.99)|(block.gp[:,j]>=.99)),"Phased dosage")
        j += 1
    check(j==n and v is None,"Variant coverage")
    block.imp = np.where(block.gp>=.99,block.gt.sum(1),3).astype("u1")
    return block


def observations(paths,g,d):
    result = []
    audit = []
    for person,earlier in zip(PAIR,g.original,strict=True):
        with np.load(paths[person+"_18"]) as m:
            bp = m["pos"]+1
            left,right = np.searchsorted(bp,[d.bp[0]-1,d.bp[-1]+2])
            # Include all original grid sites at the edges as well.
            left = min(left,np.searchsorted(bp,g.bp[0]))
            right = max(right,np.searchsorted(bp,g.bp[-1]+1))
            ix = bp[left:right]
            mat = m["bases"][left:right]
        def get(pos,a,b):
            i,j = np.intersect1d(ix,pos,assume_unique=True,return_indices=True)[1:]
            bases = np.zeros((len(pos),2,4),dtype="i8")
            bases[j] = mat[i,:2]
            codes = np.array(list("ACGT"))
            p = np.arange(len(pos))
            x = bases[p,:,np.searchsorted(codes,a)]
            y = bases[p,:,np.searchsorted(codes,b)]
            return np.stack((x,y,bases.sum(2)-x-y),axis=-1)
        direct = get(g.bp,g.first,g.second)
        check(np.array_equal(direct[:,0],earlier),person+" panel counts")
        z = get(d.bp,d.ref,d.alt)
        check(np.array_equal(z[d.x,0].sum(1),earlier[d.y].sum(1)),"Grid depths")
        result.append(z)
        match = g.raw[g.ids.index(person+".AG")]
        usable = (earlier[:,:2].sum(1)>=3)&(earlier[:,2]==0)&(earlier[:,:2].min(1)==0)&(match<2)
        err = np.count_nonzero((match!=(earlier[:,0]>0))&usable)
        check(usable.sum()>=100 and err<.03*usable.sum(),"Source polarity")
        audit.append(dict(person=person,positions=len(g.bp),reference=len(d.bp),aligned=len(d.x),
                          imputed=int(np.any(d.gp>0,axis=0).sum()),
                          typed=int(usable.sum()),disagreed=err,
                          primary=int((z[:,0,:2].sum(1)>0).sum()),strict=int((z[:,1,:2].sum(1)>0).sum())))
    d.reads = np.array(result)
    d.use = (d.af>=.05)&(d.af<=.95)&(d.reads[:,:,0,:2].sum(2)>0).all(0)&(d.reads[:,:,0,2]==0).all(0)
    d.tight = d.use&(d.reads[:,:,1,:2].sum(2)>0).all(0)&(d.reads[:,:,1,2]==0).all(0)
    return audit


def by_key(path,by_rs):
    out = {}
    with path.open() as f:
        for i,line in enumerate(f):
            c,rs,_,pos,a,b = line.split()
            if c!="18":
                continue
            key = rs if by_rs else int(pos)
            out[key] = None if key in out else (i,a,b)
    return out


def array_calls(paths,key,roster,g,d):
    count,records,ids = roster
    by_rs = key=="BB"
    prefix = "br_" if by_rs else ""
    sites = by_key(paths[prefix+"bim"],by_rs)
    keys = d.rs if by_rs else d.bp
    mult = Counter(keys)
    matched = []
    for j,k in enumerate(keys):
        entry = sites.get(k)
        if not entry or mult[k]!=1 or (by_rs and not k.startswith("rs")):
            continue
        i,a,b = entry
        r,t = d.ref[j],d.alt[j]
        if r.translate(COMP)==t or len(a)!=1 or len(b)!=1:
            continue
        if {a,b}!={r,t}:
            a,b = a.translate(COMP),b.translate(COMP)
        if {a,b}=={r,t}:
            matched.append((i,j,a==r))
    at,loc,flip = np.array(matched).T
    bed = np.memmap(paths[prefix+"bed"],dtype="u1",mode="r")
    check(list(bed[:3])==[108,27,1] and len(set(at))==len(at),"SNP-major unique rows")
    packed = bed[3:].reshape(-1,(count+3)//4)[at]
    members = np.array(records)
    raw = (packed[:,members//4]>>(2*(members%4)).astype("u1"))&3
    calls = np.array([2,3,1,0],np.uint8)[raw.T]
    rev = flip.astype(bool)
    calls[:,rev] = FLIP[calls[:,rev]]
    # Reproduce the corresponding previously aligned calls on their original shared grid.
    with np.load(paths[key]) as m:
        old,_,pick = np.intersect1d(m["loc"],g.ix[d.y],assume_unique=True,return_indices=True)
        col = np.searchsorted(m["loc"],old)
        gridpos = d.x[pick]
        _,a,b = np.intersect1d(loc,gridpos,assume_unique=True,return_indices=True)
        prior = m["g"][:,col[b]]
        rev = g.first[d.y[pick[b]]]==d.ref[gridpos[b]]
        prior[:,rev] = FLIP[prior[:,rev]]
        check(len(a)>50 and np.array_equal(calls[:,a],prior),("Array check",key,len(a),int((calls[:,a]!=prior).sum())))
    z = np.full((len(ids),len(d.bp)),3,np.uint8)
    z[:,loc] = calls
    # Order is now the ordered reference variants, including those missed by the original arrays.
    both = d.use[loc]
    info = dict(cohort=key,people=len(ids),mapped=len(loc),old_grid=len(old),checked=len(a),checked_calls=prior.size,
                search=int(both.sum()),outside=int((both&~d.panel[loc]).sum()),
                strict=int(d.tight[loc].sum()),transversions=int((both&d.tv[loc]).sum()))
    return z,info


def genotypes(paths,people,modern,dest):
    from materials import save
    g = load_map(paths,people)
    d = variants(paths,g)
    save(dest/"source_check.tsv",observations(paths,g,d))
    print("Sites, usable, strict and grid",len(d.bp),d.use.sum(),d.tight.sum(),len(d.x),flush=True)
    d.arrays = {}
    audits = []
    for key,roster in modern.items():
        z,r = array_calls(paths,key,roster,g,d)
        d.arrays[key] = z
        audits.append(r)
        print(r,flush=True)
    save(dest/"arrays.tsv",audits)
    return g,d
