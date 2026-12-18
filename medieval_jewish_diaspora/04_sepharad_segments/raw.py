"""Exploratory frequency comparison at observed loci disjoint from the search grid."""
from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
import numpy as np

from common import ALL, IBERIAN, OLD, PRIOR, ROOT, TARGET, WORK, read, record, rows, write
from extract import pinned


def frequency(g,n):
    count=(g<3).sum(0)
    return np.divide(np.where(g<3,g,0).sum(0),2*count,out=np.full(count.shape,np.nan),where=count>=n)


def score(values,block,mask):
    use=mask&np.isfinite(values)
    b=block[use]
    groups,idx,n=np.unique(b,return_inverse=True,return_counts=True)
    total=np.bincount(idx,weights=values[use])
    avg=total.sum()/n.sum()
    weights=n/n.sum()
    # For an arithmetic mean, the weighted delete-block pseudovalues are block means.
    se=np.sqrt(np.mean(weights/(1-weights)*(total/n-avg)**2))
    return dict(sites=int(n.sum()),blocks=len(n),f4=avg,se=se,z=avg/se),zip(groups,n,total)


def run(shared):
    path=shared/"erfurt_norwich_50_aut.npz"
    archive,=[r for r in read(pinned(OLD/"outputs/inputs.tsv"))
              if r["input_id"]=="AADR_v66p1_erfurt_norwich_50_aut_npz"]
    source=record(path,path.name,archive["public_source_accession"])
    assert source["sha256"]==archive["sha256"]
    maps=read(pinned(PRIOR/"map_inputs.tsv"))
    with np.load(shared/"tier1_full.npz") as z:
        ch,bp,tv,cm=(z[k] for k in ("chrom","bp37","is_tv","cm"))
    for r,v in zip(maps,(ch,bp,tv,cm),strict=True):
        assert sha256(v.tobytes()).hexdigest()==r["sha256"]
    write("regional_inputs",[source]+[dict(source=r["source"],accession=r["accession"],
                                           size_bytes=r["bytes"],sha256=r["sha256"]) for r in maps])
    roster=[r for r in read(pinned(PRIOR/"roster.tsv")) if r["group"]=="core"]
    assert len(roster)==12
    with np.load(path) as z:
        ids=z["genetic_id"].tolist()
        g=z["aut_geno"][[ids.index(r["id"]) for r in roster]]
    for r,v in zip(roster,g):
        assert sha256(v.tobytes()).hexdigest()==r["earlier_row_sha256"]
        assert r["source_pass"]=="Pass" and r["date"]
    with np.load(WORK/"observed.npz") as z:
        c,p,t,m,cap,x=(z[k] for k in ("chrom","bp","tv","merged","capture","modern"))
    key=ch.astype(np.int64)*10**9+bp
    ix=np.searchsorted(key,c.astype(np.int64)*10**9+p)
    for a,b in ((ch,c),(bp,p),(tv,t)):
        assert np.array_equal(a[ix],b)
    blocks=c.astype(int)*1000+np.floor(cm[ix].astype(float)/5).astype(int)
    keep=np.ones(len(ix),bool)
    people=rows("people")
    n=0
    for r in rows("erfurt")+rows("replay"):
        if people[int(r["index"])]["panel"] in TARGET:
            keep&=~((c==int(r["chrom"]))&(p>=int(r["start_bp"]))&(p<=int(r["end_bp"])))
            n+=1
    assert n==178
    print(n,"intervals masked,",keep.sum(),"sites left")
    e=g[:,ix]
    single=e[[r["assay"]=="1240k" for r in roster]]
    assert len(single)==10
    details=[]
    sums=[]
    for panel in TARGET:
        target=frequency(x[[r["panel"]==panel for r in people]],2)
        other=frequency(x[[r["panel"] in TARGET and r["panel"]!=panel for r in people]],2)
        for name,idx in (("Town",slice(None)),("Iberian",slice(len(IBERIAN)))):
            assert ALL[:3]==IBERIAN
            for tech,a,b in (("merged",m[idx],e),("restricted",cap[idx],single)):
                values=(target-other)*(frequency(a,1)-frequency(b,1))
                for mask,ok in (("full",np.ones(len(ix),bool)),("outside",keep)):
                    for kind,eligible in (("all",ok),("tv",ok&t)):
                        entry=dict(sample=name,panel=panel,assay=tech,mask=mask,markers=kind)
                        result,parts=score(values,blocks,eligible)
                        details.append({**entry,**result})
                        if tech=="merged" and mask=="full":
                            for z,q,v in parts:
                                sums.append(dict(sample=name,panel=panel,markers=kind,block=z,sites=q,total=v))
    write("frequency",details)
    write("blocks",sums)


if __name__=="__main__":
    p=ArgumentParser()
    p.add_argument("--shared",type=Path,default=ROOT/"shared_public/aadr_cache")
    run(**vars(p.parse_args()))
