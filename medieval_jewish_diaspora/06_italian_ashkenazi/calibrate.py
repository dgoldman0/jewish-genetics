"""Insert phased shared haplotypes on representative autosomes and replay the segment search."""
from argparse import ArgumentParser
import subprocess
from time import monotonic
import h5py
import numpy as np
from common import (BASE, OLD, WORK, LENGTHS, GENOMES, record, read, save)
from search import Grid,validate

ROOT = BASE.parent
CHROMS = (22,12,6,1)


def phased(grid,c,samples,manifest):
    bcf = ROOT/f"shared_public/refs/1000g_phase3_b37/ALL.chr{c}.biallelic_snps.bcf"
    h5 = ROOT/f"tarrega_erfurt_kinship/03_diploid_imputation_ancibd/work/ancibd_h5/ch{c}.h5"
    for f in (bcf,bcf.with_suffix(".bcf.csi")):
        manifest.append(record(f,GENOMES,f.name))
    h5rec, = [r for r in read(OLD/"outputs/search_inputs.tsv") if r["source"]==h5.name]
    assert {k:str(v) for k,v in record(h5,h5rec["accession"],h5.name).items()}==h5rec
    manifest.append(h5rec)
    main,other = grid.ch==c,grid.c==c
    x,y = grid.bp[main],grid.pos[other]
    union = np.union1d(x,y)
    region = WORK/f"c{c}.tsv"
    region.write_text("".join(f"{c}\t{z}\n" for z in union))
    cmd = [str(ROOT/"tools/mamba_bio/bin/bcftools"),"query","-R",str(region),
           "-s",",".join(samples),"-f",r"%POS\t%REF\t%ALT[\t%GT]\n",str(bcf)]
    output = subprocess.check_output(cmd,stderr=None)
    data = {}
    for line in output.splitlines():
        pos,a,b,seq = line.split(b"\t",3)
        k = int(pos)
        if k in data:
            data[k] = None
        else:
            data[k] = (a,b,seq)
    def fetch(positions):
        calls = np.full((len(samples),2,len(positions)),3,np.uint8)
        for i,k in enumerate(positions):
            if data.get(k) is None:
                continue
            raw = np.frombuffer(data[k][2]+b"\t",np.uint8).reshape(len(samples),4)
            assert (raw[:,1]==124).all()
            al = raw[:,::2]-48
            assert al.max()<=1
            calls[:,:,i] = al
        return calls
    a,b = fetch(x),fetch(y)
    with h5py.File(h5) as f:
        pos = f["variants/POS"][:]
        ref,alt = [f["variants/"+k][:].reshape(-1) for k in ("REF","ALT")]
        idx = np.searchsorted(pos,x)
        assert np.array_equal(pos[idx],x)
        for i,k in enumerate(x):
            if data.get(k) is not None:
                assert data[k][:2]==(ref[idx[i]],alt[idx[i]])
    summary = dict(chrom=c,samples=len(samples),discovery=len(x),check=len(y),
                   usable=int((a[0,0]<3).sum()),check_usable=int((b[0,0]<3).sum()))
    assert summary["usable"]>.95*len(x) and summary["check_usable"]>.95*len(y)
    return summary,a,b


def run(pilot):
    grid = Grid()
    meta = BASE/"03_eastern_affinity/outputs/aadr.tsv"
    manifest = [record(meta,GENOMES)]
    samples = [r["person"] for r in read(meta) if r["group"] in ("TSI","CEU")]
    assert len(set(samples))==40
    book,records = [],[]
    for c in CHROMS[:1] if pilot else CHROMS:
        info,A,B = phased(grid,c,samples,manifest)
        book.append(info)
        print(info,round(monotonic()-start,2),flush=True)
        rng = np.random.default_rng(16304+c)
        main,held = grid.ch==c,grid.c==c
        chrom,cm,af = grid.ch[main],grid.cm[main],grid.pool[main]
        hcm = grid.hcm[held]
        stop = np.searchsorted(grid.pos[held],grid.bp[main])
        hits = np.empty((500,5),np.int32)
        def detect(x,y,h,g,left,right):
            n = grid.fun(len(cm),1,1,chrom,cm,x,y,af,0,1,0,1,len(hits),hits)
            assert n>=0
            best = score = 0
            for _,_,_,i,j in hits[:n]:
                overlap = min(right,cm[j])-max(left,cm[i])
                length = round(float(cm[j]-cm[i]),3)
                if overlap<.5*(right-left) or overlap<=score or length<8:
                    continue
                sl = slice(stop[i],stop[j])
                if validate(h[sl],g[sl])[2]:
                    best,score = length,overlap
            return best
        for length in LENGTHS:
            results = [[],[]]
            for _ in range(25 if pilot else 250):
                i,j = rng.choice(len(samples),size=2,replace=False)
                allele,replace = rng.integers(0,2,size=2)
                left = rng.uniform(cm.min(),cm.max()-length)
                right = left+length
                def copies(a,position):
                    x = a[i,0]+a[i,1]
                    y = a[j,0]+a[j,1]
                    use = (position>=left)&(position<=right)
                    z = np.where(use,a[i,allele]+a[j,1-replace],y)
                    return np.minimum(x,3),np.minimum(y,3),np.minimum(z,3)
                x,y,z = copies(A,cm)
                u,v,w = copies(B,hcm)
                results[0].append(detect(x,y,u,v,left,right))
                results[1].append(detect(x,z,u,w,left,right))
            for kind,values in zip(("background","insert"),results):
                detected = [k for k in values if k]
                records.append(dict(chrom=c,kind=kind,truth=length,trials=len(values),
                                    **{f"n{k}":sum(v>=k for v in values) for k in [8,12,16,20]},
                                    median_cm=np.median(detected) if detected else "NA"))
        print("Replayed",c,round(monotonic()-start,2),flush=True)
    if not pilot:
        save("reference",book)
        save("reference_inputs",manifest)
        save("calibration",records)


if __name__=="__main__":
    p = ArgumentParser()
    p.add_argument("--pilot",action="store_true")
    start = monotonic()
    run(p.parse_args().pilot)
