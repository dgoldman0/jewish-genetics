"""Search historical observations with actual modern pairs after the six sites."""
import subprocess
import sys
from region import (WORK,CARRIERS,sc,read,save,np,h5py,data,out,DISPUTED,TAGS,
                    EDGE_END,END,R,T,E,M,H)

TARGET = CARRIERS/"work/target"
REFS = ("east","west")
PAIRS = ("B0418","B0462")
CASES = (R,E)
MEMBERS = ["B0047",*PAIRS]


def run():
    d = data()
    dip = WORK/"dip"
    dip.mkdir(exist_ok=True)
    # Encode directly observed calls as one-hot probabilities. Missing entries have no support.
    g = d["g"][[47,418,462]].copy()
    g[:,d["focal"]&(d["proxy"]==3)]=3
    with h5py.File(dip/"ch6.h5","w") as f:
        f["samples"] = np.array(MEMBERS,dtype="S")
        f["variants/POS"] = d["bp"]
        for j,label in enumerate(("ALT","REF")):
            f["variants/"+label] = np.array([s[j] for s in d["ab"]],dtype="S1")
        f["calldata/GP"] = np.eye(4,dtype="f4")[g.T][:,:,:3]
    save(WORK/"queries.tsv",[dict(locus_id=p,chrom=6,start_bp=EDGE_END+1,end_bp=END,
                                   members="B0047,"+p) for p in PAIRS])
    for ref in REFS:
        subprocess.run([sys.executable,"-B",sc.__file__,"--bundle",TARGET,"--diploid-h5-dir",dip,
                        "--loci",WORK/"queries.tsv","--target-het-policy","reject",
                        "--af-ids",CARRIERS/"work"/(ref+".txt"),"--out",WORK/ref,
                        "--top-specificity","30","--specificity-all-loci"],check=True)


def summarize():
    info = {r["genetic_id"]:r for r in read(TARGET/"panel.tsv")}
    assert len(info)==13706 and R in info and E in info and T not in info
    all_hits,leaders,tables,passes = [],[],[],[]
    for ref in REFS:
        folder = WORK/ref
        results = read(folder/"hits.tsv")
        top = read(folder/"specificity.tsv")
        for s in read(folder/"loci_summary.tsv"):
            p = s["locus_id"]
            assert s["template_ok"]=="1" and p in PAIRS
            rows = [r for r in results if r["locus_id"]==p]
            passed = {r["target_id"] for r in rows}
            passes.append(passed)
            tables.append(dict(ref=ref,**s,eligible=next(r["total_tested"] for r in top if r["locus_id"]==p)))
            print(ref,p,len(passed),"two-half passes",s["candidate_continuous"],"continuous")
        all_hits.extend(dict(ref=ref,**r) for r in results)
        leaders.extend(dict(ref=ref,**r) for r in top)
    out("historical_summary",tables)
    out("leaders",leaders)
    out("hits",all_hits,["ref","locus_id","target_id","full_z","full_ztv","d_n","h_n","d_tv","h_tv",
                         "worst_oh_ratio_all","worst_oh_ratio_tv","min_hmm_all_cm",
                         "min_hmm_tv_cm","continuity_flag","collection_rank_z"])
    shared = set.intersection(*passes)
    review = sorted(shared.union(CASES))
    # Inspect the six labels and prior tags only after completing the body search.
    b = sc.open_packed_bundle(TARGET)
    m = b.smap
    sites = [("six",p,H[i],M[i]) for i,p in enumerate(DISPUTED)]
    sites.extend(("tags",int(r["bp"]),r["hist"],r["modern"]) for r in TAGS)
    record = {g:{"six":[],"tags":[]} for g in review}
    grid = []
    for group,p,h,a in sites:
        j = np.flatnonzero((m.chrom==6)&(m.bp==p))
        if len(j)==1 and {m.a1[j[0]],m.a2[j[0]]}=={h,a}:
            i = j[0]
            vals = sc.unpack_subset(b.packed_mat,b.keep_idx,m.idx[j])
            assert (vals!=1).all()
            bases = np.array([m.a2[i],"?",m.a1[i],"."])[vals[:,0]]
        else:
            bases = np.full(len(info),".")
        grid.append(dict(group=group,bp=p,syrian=h,modern=a,usable=int((bases!=".").any()),
                         called=(bases!=".").sum()))
        for g in review:
            v = bases[b.id_to_pos[g]]
            record[g][group].append((v,h,a))
    out("historical_grid",grid)
    results=[]
    for g in review:
        s = info[g]
        hit = [r for r in all_hits if r["target_id"]==g]
        row = dict(sample=g,anchor=int(g in CASES),two_half=len(hit),
                   continuous=sum(r["continuity_flag"]=="continuous_all_carrier" for r in hit),
                   best_rank=min([int(x["rank_z"]) for x in leaders if x["target_id"]==g],default="."),
                   group=s["cohort_role"],tv_guard=s["tv_only_guard"],date=s["reported"],
                   assay=s["assay"],review=s["review"],assessment=s["assessment"],site=s["site"],
                   sources=s["accessions"],publication=s["publication"],contamination=s["contam_summary"],
                   qc=s["qc_flags"],screened_bases="".join(v for v,h,a in record[g]["six"]))
        for key in ("six","tags"):
            alleles = record[g][key]
            row[key+"_H"] = sum(v==h for v,h,a in alleles)
            row[key+"_M"] = sum(v==a for v,h,a in alleles)
        results.append(row)
    out("historical_review",results)
    print(len(shared),"in all four comparisons, including",sorted(shared.intersection(CASES)))


if __name__=="__main__":
    if "--summarize" not in sys.argv:
        run()
    summarize()
