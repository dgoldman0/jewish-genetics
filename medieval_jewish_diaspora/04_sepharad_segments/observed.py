"""Compare observed alleles inside and outside the archived intervals on unused sites."""
from argparse import ArgumentParser
from collections import Counter
import numpy as np
from common import ALL, CALLS, ROOT, WORK, rows, write, read
from extract import pinned


def measure(gen, x, b, members, positions, interval, outside, tv):
    # Probability of a mismatch with one randomly sampled modern allele.
    panel=gen[members][:,positions]
    x=x[positions]
    y=gen[b,positions]
    n=(panel<3).sum(0)-1
    alleles=np.where(panel<3,panel,0).sum(0)-y
    valid=(x<3)&(y<3)&(n>=2)
    actual=np.where(x==0,y,2-y)*.5
    other=alleles/(2*n.clip(min=1))
    other=np.where(x==0,other,1-other)
    for label,select in (("all",valid),("tv",valid&tv[positions])):
        row=dict(markers=label)
        for place,mask in (("in",interval),("out",outside)):
            ix=select&mask
            row[place+"_sites"]=int(ix.sum())
            row[place+"_partner"]=float(actual[ix].sum())
            row[place+"_other"]=float(other[ix].sum())
        yield row


def run(fam):
    people=rows("people")
    all_ids=[r.split()[1] for r in fam.read_text().splitlines()]
    by_id={all_ids[int(r["row"])]:int(r["index"]) for r in people}
    archive=read(pinned(CALLS))
    def signature(r):
        return (r["med_id"],by_id[r["mod_iid"]],int(r["ch"]),int(r["start_bp"]),int(r["end_bp"]),
                float(r["len_cm"]),int(r["n_snps"]))
    hits=rows("replay")
    assert Counter(signature(r) for r in archive if r["med_id"] in ALL)==Counter(
        (r["person"],int(r["index"]),int(r["chrom"]),int(r["start_bp"]),int(r["end_bp"]),
         float(r["cm"]),int(r["markers"])) for r in hits)
    write("erfurt",(dict(person=r["med_id"],index=by_id[r["mod_iid"]],chrom=r["ch"],
                         start_bp=r["start_bp"],end_bp=r["end_bp"],cm=r["len_cm"])
                    for r in archive if r["med_sphere"]=="Ashkenaz_ErfME"))
    with np.load(WORK/"observed.npz") as f:
        chrom,bp,tv,gen,merged,cap=(f[k] for k in ("chrom","bp","tv","modern","merged","capture"))
    assert len(bp)==int(rows("alignment")[0]["unused"])
    stats=[]
    for h,r in enumerate(hits):
        a,b,c=ALL.index(r["person"]),int(r["index"]),int(r["chrom"])
        refs=["panel"] if people[b]["panel"] in ("Morocco","Italy","Turkey","Bulgaria") else ["group"]
        if people[b]["panel"]=="Other_Maghreb":
            refs.append("fine")
        pos=np.flatnonzero(chrom==c)
        segment=lambda v: (bp[pos]>=int(v["start_bp"]))&(bp[pos]<=int(v["end_bp"]))
        outside=np.ones(len(pos),bool)
        for v in hits:
            if (v["person"],v["index"],v["chrom"])==(r["person"],r["index"],r["chrom"]):
                outside&=~segment(v)
        for key in refs:
            members=[j for j,p in enumerate(people) if p[key]==people[b][key]]
            for name,array in (("merged",merged),("capture",cap)):
                for m in measure(gen,array[a],b,members,pos,segment(r),outside,tv):
                    stats.append(dict(hit=h,assay=name,reference="fine" if key=="fine" else "panel",
                                      panel=people[b][key],**m))
    write("mismatches",stats)
    print("Observed-site summaries for",len(hits),"Tàrrega intervals and",len(rows("erfurt")),"Erfurt comparison calls.")


if __name__=="__main__":
    p=ArgumentParser()
    p.add_argument("--fam",type=type(ROOT))
    run(p.parse_args().fam or next((ROOT/"shared_public").glob("khazar3*.fam")))
