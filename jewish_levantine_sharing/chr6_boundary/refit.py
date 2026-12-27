"""Rephase individual Bray participants with one fixed, reduced background."""
import gzip
import subprocess
from region import (PRIOR,WORK,orig,data,digest,inp,np,out,EDGE_END,END,DISPUTED,M,H)

MAP = PRIOR/"work/chr6.map"


def write_panel(folder,d,ids):
    folder.mkdir(parents=True,exist_ok=True)
    vcf = folder/"sample.vcf"
    with vcf.open("w") as f:
        print("##fileformat=VCFv4.2","##contig=<ID=6>",
              '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',sep="\n",file=f)
        print("#CHROM","POS","ID","REF","ALT","QUAL","FILTER","INFO","FORMAT",
              *(f"B{j:04}" for j in ids),sep="\t",file=f)
        gt = np.array(["0/0","0/1","1/1","./."])[d["g"][ids]].T
        for p,ab,calls in zip(d["bp"],d["ab"],gt,strict=True):
            print(6,p,"m"+str(p),ab[1],ab[0],".","PASS",".","GT","\t".join(calls),sep="\t",file=f)
    return vcf


def phase(folder,vcf,seed,d,j):
    target = folder/str(seed)
    with target.with_suffix(".stdout").open("w") as log:
        subprocess.run(["java","-Xmx1536m","-XX:ActiveProcessorCount=1","-jar",orig.JAR,
                        "gt="+str(vcf),"map="+str(MAP),"out="+str(target),"nthreads=1",
                        "impute=false","seed="+str(seed)],stdout=log,stderr=subprocess.STDOUT,check=True)
    x = []
    with gzip.open(target.with_suffix(".vcf.gz"),"rt") as f:
        for line in f:
            if line.startswith("#CHROM"):
                assert line.split()[9]==f"B{j:04}"
            if line.startswith("#"):
                continue
            z = line.split("\t",10)
            assert int(z[1])==d["bp"][len(x)] and z[4]+z[3]==d["ab"][len(x)]
            x.append([int(c) for c in z[9].split("|")])
    h = np.array(x,dtype="i1").T
    assert h.shape==(2,len(d["bp"])) and ((h.sum(0)==d["g"][j])|(d["g"][j]==3)).all()
    np.save(target.with_suffix(".npy"),h)
    return h,digest(target.with_suffix(".npy"))


def main():
    d = data()
    bp,g,proxy = d["bp"],d["g"],d["proxy"]
    right = (bp>EDGE_END)&(bp<=END)&(proxy<2)
    early = right&(bp<=EDGE_END+2000000)
    opposite = (g==2*(1-proxy.astype(int)))&(proxy<2)
    remove = ((g[:,early]<3).sum(1)>=.95*early.sum()) & ~opposite[:,early].any(1)
    selected = [int(r["sample"][1:]) for r in inp("bray") if r["compatible"]=="1"]
    assert len(selected)==7 and remove.sum()==14 and remove[selected].all()
    assert digest(MAP)=="12d0f5a5aae54be4f8f6d880f575f42b0feff0e84c02ec9b25dad3cc357c870f"
    assert digest(orig.JAR)=="7319f4af9638be05c18dcc1bfb8fb41a58a09293507ebf0d54617d0e40df5a70"
    omit = ",".join(f"B{j:04}" for j in np.flatnonzero(remove))
    ledger,rows = [],[]
    ix = np.searchsorted(bp,DISPUTED)
    for j in selected:
        name = f"B{j:04}"
        folder = WORK/"refits"/name
        ids = [j]+np.flatnonzero(~remove).tolist()
        vcf = write_panel(folder,d,ids)
        for seed in orig.SEEDS[0]:
            h,pin = phase(folder,vcf,seed,d,j)
            ledger.append(dict(sample=name,seed=seed,background=len(ids)-1,excluded_from_background=omit,
                               input_sha256=digest(vcf),map_sha256=digest(MAP),calls_sha256=pin))
            ok = right&(g[j]<3)
            bad = (h!=proxy)&ok
            for k in (0,1):
                seq = "".join(d["ab"][i][1-h[k,i]] if g[j,i]<3 else "." for i in ix)
                rows.append(dict(sample=name,seed=seed,copy=k,sites=ok.sum(),
                                 closer=int(bad[k].sum()==bad.sum(1).min()),bad=bad[k].sum(),
                                 tv_bad=(bad[k]&d["tv"]).sum(),sequence=seq,
                                 version="M" if seq==M else "H" if seq==H else "other"))
            print(name, seed,bad.sum(1),flush=True)
    out("refit",rows)
    out("refit_runs",ledger)


if __name__=="__main__":
    main()
