"""Pair the same modern recipients across medieval sites at equal sample sizes."""
from math import comb
import numpy as np
from common import ALL, OLD, NAMES, SETS, TARGET, read, rows, write
from results import CORE, ERFURT, PEOPLE, SUBSETS, TOWN

IND=[r["index"] for r in PEOPLE if r["panel"] in TARGET]
LABELS=np.array([PEOPLE[int(i)]["panel"] for i in IND])
COMPONENTS=("Tarrega","Erfurt","difference")


def individual(ancient,core,threshold,drop=0):
    nt=len(ancient)
    ne=len(core)
    tar={i:set() for i in IND}
    erf={i:set() for i in IND}
    for hits,book,ids in ((TOWN,tar,ancient),(ERFURT,erf,core)):
        for r in hits:
            if r["index"] in book and r["person"] in ids and float(r["cm"])>=threshold and int(r["chrom"])!=drop:
                book[r["index"]].add(r["person"])
    x=np.array([int(bool(tar[i])) for i in IND])
    y=np.array([1-comb(ne-len(erf[i]),nt)/comb(ne,nt) for i in IND])
    counts=[(len(tar[i]),len(erf[i])) for i in IND]
    return np.column_stack([x,y,x-y]),counts


def contrast(x,labels,panel):
    use=labels==panel
    return x[use].mean(0)-x[~use].mean(0)


def compare():
    rng=np.random.default_rng(4672026)
    perms=rng.permuted(np.tile(np.arange(len(IND)),(19999,1)),axis=1)
    weights={}
    for panel in TARGET:
        member=LABELS==panel
        n=member.sum()
        weights[panel]=np.where(member[perms],1/n,-1/(len(IND)-n))
    people,results=[],[]
    cases=[(name,SUBSETS[name],CORE) for name in ("Town","Iberian","Omit2","Omit13","Town_omit2","Town_omit13")]
    cases.append(("Single_assay",ALL,tuple(k for k in CORE if k.endswith(".AG"))))
    for name,anc,core in cases:
        for limit in (8,12):
            x,counts=individual(anc,core,limit)
            for j,i in enumerate(IND):
                t,e=counts[j]
                people.append(dict(sample=name,min_cm=limit,index=i,panel=LABELS[j],n_tar=len(anc),n_erf=len(core),
                                   t_partners=t,e_partners=e,e_probability=x[j,1]))
            for panel in TARGET:
                use=LABELS==panel
                observed=contrast(x,LABELS,panel)
                null=weights[panel]@x
                tails=(np.abs(null)>=np.abs(observed)-1e-12).sum(axis=0)
                both=sum(t>0 and e>0 for j,(t,e) in enumerate(counts) if use[j])
                for k,metric in enumerate(COMPONENTS):
                    p=(1+int(tails[k]))/20000
                    results.append(dict(sample=name,min_cm=limit,panel=panel,metric=metric,
                                        in_panel=x[use,k].mean(),remaining=x[~use,k].mean(),
                                        difference_pp=100*observed[k],both_full=both,tail_n=tails[k],
                                        p=p,adjusted=min(1,5*p)))
    write("individuals",people)
    write("regions",results)
    omissions=[]
    x,_=individual(ALL,CORE,8)
    def store(drop,k,vals,labels=LABELS):
        for panel in TARGET:
            omissions.append(dict(panel=panel,drop=drop,omitted=k,
                                  difference_pp=100*contrast(vals,labels,panel)[2]))
    for j,i in enumerate(IND):
        store("modern",i,np.delete(x,j,axis=0),np.delete(LABELS,j))
    for k in ALL+CORE:
        sub=[i for i in ALL if i!=k]
        esub=[i for i in CORE if i!=k]
        store("ancient",k,individual(sub,esub,8)[0])
    for c in range(1,23):
        store("chromosome",c,individual(ALL,CORE,8,c)[0])
    write("regional_omissions",omissions)
    return results,omissions


def older_model():
    source=read(OLD/"outputs/diaspora_ibd_sphere_summary.tsv")
    a={(r["af_mode"],r["medieval_sphere"],NAMES[r["target_group"]]):r
       for r in source if r["target_group"] in NAMES}
    result=[]
    for mode in ("target_eb","pooled_weur_jew"):
        for threshold in (8,12):
            for name in ("Town","Iberian"):
                key="mean_cm_ge"+str(threshold)
                z={}
                for panel in TARGET:
                    def cm(group):
                        return float(a[mode,group,panel][key])
                    t=cm("Sepharad_TarIbe")
                    if name=="Town":
                        t=(3*t+4*cm("Tsarfat_4_ROQ"))/7
                    z[panel]=(int(a[mode,"Ashkenaz_ErfME",panel]["n_modern"]),t,cm("Ashkenaz_ErfME"))
                for panel,(n,t,e) in z.items():
                    other=sum(i*(x-y) for k,(i,x,y) in z.items() if k!=panel)/(61-n)
                    result.append(dict(sample=name,panel=panel,original_n=n,min_cm=threshold,frequencies=mode,
                                       tarrega=t,erfurt=e,other_balance=other,relative_cm=t-e-other))
    write("frequency_models",result)
    return result


def assess(result,omissions,old):
    table=rows("frequency")
    decisions=[]
    for panel in TARGET:
        group=[r for r in result if r["metric"]=="difference" and r["panel"]==panel]
        first,=[r for r in group if r["sample"]=="Town" and r["min_cm"]==8]
        sign=np.sign(first["difference_pp"])
        same=lambda x:float(x)*sign>0
        omitted=all(same(r["difference_pp"]) for r in omissions if r["panel"]==panel)
        cutoff=all(same(r["difference_pp"]) for r in group if r["sample"]=="Town")
        models=all(same(r["relative_cm"]) for r in old if r["sample"]=="Town" and r["panel"]==panel)
        filters=all(same(r["difference_pp"]) for r in group if r["min_cm"]==8 and
                    r["sample"] in ("Town_omit2","Town_omit13","Single_assay"))
        checks=[r for r in table if r["sample"]=="Town" and r["panel"]==panel]
        z={r["markers"]:float(r["z"]) for r in checks if r["mask"]=="full" and r["assay"]=="merged"}
        raw=all(same(r["z"]) for r in checks) and z["all"]*sign>=3 and z["tv"]*sign>=2
        ok=first["adjusted"]<=.05 and omitted and cutoff and models and filters
        decisions.append(dict(panel=panel,adjusted=first["adjusted"],omissions=omitted,
                              threshold=cutoff,models=models,kin_and_assay=filters,
                              relative_sharing=ok,all_z=z["all"],tv_z=z["tv"],raw_agreement=raw,
                              genome_wide=ok and raw))
    write("regional_decisions",decisions)


if __name__=="__main__":
    result,omit=compare()
    assess(result,omit,older_model())
