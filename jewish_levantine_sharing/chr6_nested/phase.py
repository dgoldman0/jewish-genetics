"""Compare phased historical observations with two original single alleles using the toolkit."""
from itertools import groupby
from trio_data import *
from genetic_kinship.phase_review import PhasedDiploid, SingleAllele, review_phase, study40_replay_config
from posteriors import orientation, call, masks, REGIONS


def review(d):
    q=load("donors")
    i=inside(d["bp"],(90000000,108000000))
    j=indices(q["bp"],d["bp"][i])
    cm=d["cm"][i]
    hits=[]
    cfg=study40_replay_config("PSS",mode="challenge",run_sensitivity=False)
    for lab in ("common","short","disputed","syrian","beyond"):
        lo,hi=np.interp(BOUNDS[lab],d["bp"],d["cm"])
        for a in range(3):
            others=[k for k in range(3) if k!=a]
            obs=[PhasedDiploid(d["hap"][i,a].astype(int))]
            for k in others:
                x=d["raw"][i,k]
                obs.append(SingleAllele(np.where(x==3,-1,x//2).astype(int)))
            for panel,f,n in (("eur",q["x"][j].sum(1),1006),("all",q["alt"][j],5008)):
                data=dict(people=[IDS[k] for k in [a]+others],marker_stage="unspaced",
                       chrom=np.full(len(f),6),bp=d["bp"][i],cm=cm,tv=d["tv"][i],
                       ones=f,zeros=n-f,observations=obs)
                result=review_phase(data,"PSS",(6,float(lo),float(hi+1e-7)),config=cfg)
                c=result.coverage
                row=dict(region=lab,focal=IDS[a],panel=panel,total=c.used_total,tv=c.used_tv,
                     adequate=int(c.eligible),event=result.event_label,flags=",".join(result.flags) or ".")
                for key,view in (("pooled",result.sumprod_pooled),("tv",result.sumprod_tv),
                                 ("hidden",result.fhmm_pooled)):
                    row[key+"_class"]=view.map_class if view else "."
                    row[key+"_continuous"]=rnd(view.post["continuous"]) if view else "."
                hits.append(row)
        print(lab,[(r["focal"],r["adequate"],r["event"]) for r in hits[-6::2]])
    out("phase_review",hits)


def details(d):
    _,q=call(d,WORK/"actual")
    p,z=orientation(q)
    triple,sure,agree=masks(p,z,.9)
    runs=[]
    def tag(i):
        if not triple[i]:
            return "weak_pair"
        if not sure[:,i].all():
            return "unclear"
        return "".join(k for k,b in zip("TER",agree[:,i]) if not b) or "same"
    for s in ("disputed","common","tip"):
        for key,it in groupby(np.where(inside(d["bp"],s))[0],key=tag):
            span=list(it)
            a,b=span[0],span[-1]
            runs.append(dict(region=s,disagree=key,lo=d["bp"][a],hi=d["bp"][b],
                        first_cm=rnd(d["cm"][a]),last_cm=rnd(d["cm"][b]),sites=len(span),
                        tv=int(d["tv"][span].sum())))
    out("runs",runs)
    rows=[]
    for r in read(PARENT/"chr6_disagreements/outputs/six.tsv"):
        i=int(indices(d["bp"],int(r["bp"])))
        entry=dict(bp=r["bp"],tv=r["tv"],H=r["hist"],M=r["modern"],disagree=tag(i))
        for j,k in enumerate("TER"):
            entry[k+"_gp"]=rnd(d["gp"][i,j].max())
            for key,v in zip([x for x in PAIRS if k in x],z[j,:,i]):
                allele=d["hap"][i,j,int(v>.5)]
                entry[k+"_"+key]=d["ab"][i][allele]
                entry[k+"_"+key+"_preference"]=rnd(max(v,1-v))
            for lab in ("H","M"):
                entry[k+"_"+lab+"_calls"]=int(d["reads"][0,i,j,d["ab"][i].index(entry[lab])])
        rows.append(entry)
    out("six",rows)


if __name__=="__main__":
    d=load()
    details(d)
    review(d)
