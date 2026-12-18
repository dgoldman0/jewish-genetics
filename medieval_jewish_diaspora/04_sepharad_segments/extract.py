"""Recover the exact search grid and a disjoint set of directly typed markers."""
from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
import subprocess
import sys
import h5py
import numpy as np
import pandas as pd
from common import (ALL, CALLS, HERE, OLD, ORIG, OUT, ROOT, WORK,
                    classify, read, record, rows, write)


def pinned(path):
    table={r["source"]:r for r in rows("inputs")}
    source=str(path.relative_to(ROOT))
    p=WORK/path.name if (WORK/path.name).exists() else path
    assert sha256(p.read_bytes()).hexdigest()==table[source]["sha256"], source
    return p


def extract(shared, h5, plink):
    WORK.mkdir(exist_ok=True)
    script=pinned(ORIG)
    sys.path.insert(0,str(script.parent))
    import stage1_diaspora_ibd_khazar3 as original
    manifest=[]
    expected={r["input_id"]:r for r in read(pinned(OLD/"outputs/inputs.tsv"))}
    def check(path,key=None,source=None):
        if source is None:
            source=expected[key]['public_source_accession']
        item=record(path,path.name,source)
        if key:
            assert item["sha256"]==expected[key]["sha256"],path
        manifest.append(item)
        return path
    prefix=next(shared.glob("khazar3*.bed")).name[:-4]
    bed,bim,fam=[check(shared/(prefix+"."+ext),"Behar2013_khazar3_plink_"+ext) for ext in ("bed","bim","fam")]
    meta=check(shared/"khazar3_public_samples.tsv","Behar2013_public_sample_map")
    snp=check(next(shared.glob("*2M*PUB.snp")),"AADR_v66p1_2M_snp_manifest","AADR v66.p1 GRCh37")
    tar=check(shared/"aadr_cache/roquetes_11_called.npz","PRJEB107193_tarrega_11_called_npz","PRJEB107193")
    samples=pd.read_csv(fam,sep=r"\s+",header=None,names=["fid","iid","pid","mid","sex","pheno"])
    sel=original.assign_khazar_groups(samples,pd.read_csv(meta,sep="\t"))
    assert len(sel)==325 and sel.iid.is_unique
    labels={r["sample"]:r for r in rows("labels")}
    assert set(labels)==set(sel.loc[sel.fine_pop=="Sephardic_Jews","iid"])
    write("people",(dict(index=i,panel=classify(r.target_group,r.category,r.iid),group=r.target_group,
                         fine=r.fine_pop,category=r.category,row=r.fam_idx)
                    for i,r in enumerate(sel.itertuples())))
    names={name:j for j,name in enumerate(sel.iid)}
    archived=read(pinned(CALLS))
    assert all(sel.iloc[names[r["mod_iid"]]].target_group==r["target_group"] for r in archived)
    # Read the same HDF5 position and allele arrays as the original study.
    comp=str.maketrans("ACGT","TGCA")
    variants=[line.split() for line in bim.open()]
    assert len(variants)==270898
    loci={}
    for i,(ch,rs,_,bp,a,b) in enumerate(variants):
        key=(int(ch),int(bp))
        loci[key]=None if key in loci else (i,rs,a+b)
    def orientation(pair,alleles):
        if pair in (alleles,alleles.translate(comp)):
            return False
        if pair in (alleles[::-1],alleles[::-1].translate(comp)):
            return True
        return None
    matched=[]
    ids=None
    def strings(a):
        return a[:].astype("U").reshape(-1)
    for c in range(1,23):
        file=check(h5/f"ch{c}.h5","te32_GLIMPSE2_chr22_h5" if c==22 else None,
                   "PRJEB107193, PRJEB53475, PRJEB106907, archived GLIMPSE2 calls")
        with h5py.File(file) as f:
            people=strings(f["samples"]).tolist()
            if ids is None:
                ids=people
            assert people==ids
            pos=f["variants/POS"][:]
            ref,alt=(strings(f["variants/"+field]) for field in ("REF","ALT"))
            cm=f["variants/MAP"][:].astype(float)
            if cm.max()<10:
                cm*=100
            loc={int(p):i for i,p in enumerate(pos)}
            for (chrom,p),entry in loci.items():
                if chrom!=c or not entry or p not in loc:
                    continue
                j=loc[p]
                ix,rs,pair=entry
                alleles=alt[j]+ref[j]
                if any(v in ("AT","TA","CG","GC") for v in (pair,alleles)):
                    continue
                flip=orientation(pair,alleles)
                if flip is not None:
                    matched.append((c,p,ix,rs,j,cm[j],flip))
    assert len(matched)==262385,len(matched)
    matched.sort()
    sel[["fid","iid"]].to_csv(WORK/"keep",sep="\t",index=False,header=False)
    (WORK/"markers").write_text("".join(r[3]+"\n" for r in matched))
    subprocess.run([str(plink),"--bfile",str(shared/prefix),"--keep",str(WORK/"keep"),
                    "--extract",str(WORK/"markers"),"--indep-pairwise","50","5","0.2",
                    "--threads","1","--memory","1024","--out",str(WORK/"search")],
                   check=True,stdout=subprocess.DEVNULL)
    keep=set((WORK/"search.prune.in").read_text().split())
    selected=[r for r in matched if r[3] in keep]
    assert len(selected)==94891, len(selected)
    search={(r[0],r[1]) for r in selected}
    print("Recreated 94,891 search markers.",flush=True)
    def load_modern(indices,flips):
        raw=np.memmap(bed,dtype=np.uint8,mode="r")
        assert raw[:3].tolist()==[108,27,1]
        x=raw[3:].reshape(len(variants),(len(samples)+3)//4)[indices]
        j=sel.fam_idx.to_numpy()
        code=(x[:,j//4] >> ((j%4)*2).astype(np.uint8)) & 3
        g=np.array([2,3,1,0],np.uint8)[code.T]
        g[:,flips]=np.array([2,1,0,3],np.uint8)[g[:,flips]]
        return np.ascontiguousarray(g)
    chrom,bp,ix,_,hidx,cm,flip=map(np.array,zip(*selected))
    modern=load_modern(ix,flip)
    chunks=[]
    for c in range(1,23):
        with h5py.File(h5/f"ch{c}.h5") as f:
            gp=f["calldata/GP"][:][hidx[chrom==c]]
        gt=gp.argmax(2).astype(np.uint8)
        gt[gp.max(2)<.90]=3
        chunks.append(gt)
    medieval=np.ascontiguousarray(np.concatenate(chunks).T)
    def freq(g):
        return np.where(g<3,g*.5,0.).sum(0)/np.maximum(1,(g<3).sum(0))
    pool=freq(modern)
    old=freq(medieval[[ids.index(k) for k in original.ALL_MEDIEVAL_PRIMARY]])
    assert round(np.corrcoef(old,pool)[0,1],6)==.968645
    ashkenazi=modern[sel.category.isin(["Jewish_Ashk_West","Jewish_Ashk_East"]).to_numpy()]
    erf=medieval[[ids.index(k) for k in original.ASHKENAZ_ME]]
    assert len(ashkenazi)==27 and len(erf)==12
    aj_r=float(np.corrcoef(freq(ashkenazi),freq(erf))[0,1])
    assert round(aj_r,6)==.911606
    modern[:,np.abs(old-pool)>.5]=3
    # The archived estimator bounds both its pooled prior and the final estimates.
    bounds=int(((pool<.01)|(pool>.99)).sum())
    pool=np.clip(pool,.01,.99)
    groups=sel.target_group.to_numpy()
    af=[]
    for name in sorted(set(groups)):
        group=modern[groups==name]
        af.append(np.clip((np.where(group<3,group,0).sum(0)+20*pool)/(2*(group<3).sum(0)+20),.01,.99))
    med=medieval[[ids.index(k) for k in ALL]]
    assert min((med[:,chrom==c]<3).sum(1).min() for c in range(1,23))>=50
    np.savez(WORK/"discovery.npz",chrom=chrom,bp=bp,cm=cm,modern=modern,med=med,af=np.stack(af))
    grid_hash=sha256(np.stack([chrom,bp],axis=1).astype("<i4").tobytes()).hexdigest()
    # Use the AADR orientation of the observed Tàrrega alleles. Restrict comparisons
    # to unique autosomal positions and exclude discovery markers by physical key.
    def sites():
        with snp.open() as f:
            for i,line in enumerate(f):
                _,c,m,p,a,b=line.split()
                if c.isdigit() and 1<=int(c)<=22 and a+b in ("AC","CA","AG","GA","TC","CT","TG","GT"):
                    yield i,int(c),float(m),int(p),a+b in ("AC","CA","TG","GT"),a+b
        assert i+1==1243531
    dtype=[("i","<i4"),("ch","i1"),("map","<f8"),("bp","<i4"),("tv","?")]
    grid=np.fromiter(sites(),dtype=dtype+[("pair","S2")])
    _,pos,n=np.unique(grid["ch"].astype(np.int64)*10**9+grid["bp"],return_index=True,return_counts=True)
    grid=grid[np.sort(pos[n==1])]
    assert sha256(grid[[x[0] for x in dtype]].astype(dtype).tobytes()).hexdigest()==(
        "869cd22a953be9a1576cedf5c48152b9316a32eb10d55fc539bcde0cdb428dba")
    aligned=[]
    for j,(c,p,ab) in enumerate(zip(grid["ch"],grid["bp"],grid["pair"])):
        key=int(c),int(p)
        loc=loci.get(key)
        if loc:
            i,rs,pair=loc
            flip=orientation(pair,ab.decode())
            if flip is not None:
                aligned.append((j,i,flip,key in search))
    g,idx,rev,used=map(np.array,zip(*aligned))
    assert len(g)==155282 and rev.sum()==112334 and grid["tv"][g].sum()==27259
    observed=load_modern(idx[~used],rev[~used])
    j=g[~used]
    with np.load(tar) as z:
        who=z["individuals"].tolist()
        merged,cap=(z[k][[who.index(name) for name in ALL]] for k in ("merged_geno","cap_geno"))
    roster={r["id"]:r for r in read(pinned(HERE.parent/"03_eastern_affinity/outputs/tarrega.tsv"))}
    for suffix,x in (("",merged),("_capture",cap)):
        for name,v in zip(ALL,x):
            item=roster[name+suffix]
            assert (v<3).sum()==int(item["sites"]) and ((v<3)&grid["tv"]).sum()==int(item["transversions"])
    r=np.corrcoef(freq(merged[:,j]),freq(observed))[0,1]
    # A pooled frequency comparison mixes different populations and seven
    # partially observed single alleles. Measure the sampling component directly.
    count=(merged[:,j]<3).sum(0)
    valid=count>0
    f=freq(observed)[valid]
    rng=np.random.default_rng(714823)
    sample_corr=[np.corrcoef(rng.binomial(count[valid],f)/count[valid],f)[0,1] for _ in range(100)]
    checks=[]
    for c in range(1,23):
        ix=j[grid["ch"][j]==c]
        with h5py.File(h5/f"ch{c}.h5") as hf:
            positions=hf["variants/POS"][:]
            alt,ref=(strings(hf["variants/"+k]) for k in ("ALT","REF"))
            at=np.searchsorted(positions,grid["bp"][ix])
            take=(at<len(positions)) & (positions[at.clip(max=len(positions)-1)]==grid["bp"][ix])
            loci=ix[take]
            at=at[take]
            flips=[orientation(ab.decode(),alt[a]+ref[a]) for ab,a in zip(grid["pair"][loci],at)]
            use=np.array([v is not None for v in flips])
            flip=np.array([v for v in flips if v is not None])
            gp=hf["calldata/GP"][:][at[use]][:,[ids.index(k) for k in ALL]]
        gt=gp.argmax(2)
        gt[flip]=2-gt[flip]
        raw=merged[:,loci[use]].T
        high=(gp.max(2)>=.9)&(gt!=1)&(raw<3)
        for z,k in enumerate(ALL):
            n=int(high[:,z].sum())
            same=int(((gt[:,z]==raw[:,z])&high[:,z]).sum())
            checks.append(dict(chrom=c,person=k,homozygous=n,agree=same,flipped_agree=n-same))
    write("orientation",checks)
    for k in ALL:
        ck=[z for z in checks if z["person"]==k]
        print("Allele agreement",k,sum(z["agree"] for z in ck)/sum(z["homozygous"] for z in ck))
    print("sampling comparison",np.quantile(sample_corr,[.025,.5,.975]),"called-only",np.corrcoef(f,freq(merged[:,j])[valid])[0,1])
    assert all(z["agree"]>z["flipped_agree"] for z in checks)
    assert all(sum(z["agree"] for z in checks if z["person"]==k) >
               .9*sum(z["homozygous"] for z in checks if z["person"]==k) for k in ALL)
    held=np.stack([grid["ch"][j],grid["bp"][j]],axis=1).astype("<i4")
    write("alignment",[dict(discovery=len(search),search_sha256=grid_hash,aligned=len(g),also_used=used.sum(),
                            unused=len(j),unused_tv=grid["tv"][j].sum(),unused_sha256=sha256(held.tobytes()).hexdigest(),
                            aj_frequency_r=aj_r,prior_clipped=bounds,
                            raw_frequency_r=r,naive_above_075=r>.75,
                            called_frequency_r=np.corrcoef(f,freq(merged[:,j])[valid])[0,1],
                            n_called=int(valid.sum()),sampling_low=np.quantile(sample_corr,.025),
                            sampling_median=np.median(sample_corr),sampling_high=np.quantile(sample_corr,.975))])
    np.savez(WORK/"observed.npz",chrom=grid["ch"][j],bp=grid["bp"][j],tv=grid["tv"][j],
             merged=merged[:,j],capture=cap[:,j],modern=observed)
    write("search_inputs",manifest)
    print("Additional sites",len(j),"transversions",grid["tv"][j].sum(),"frequency correlation",r,flush=True)


if __name__=="__main__":
    ap=ArgumentParser()
    ap.add_argument("--shared",type=Path,default=Path.home()/"jewish-genetics/shared_public")
    ap.add_argument("--h5",type=Path,default=ROOT/"tarrega_erfurt_kinship/03_diploid_imputation_ancibd/work/ancibd_h5")
    ap.add_argument("--plink",type=Path,default=ROOT/"tools/mamba_bio/bin/plink")
    extract(**vars(ap.parse_args()))
