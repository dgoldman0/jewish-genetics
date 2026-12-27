"""Replay the join trials, holding the historical site mask fixed in each cell."""
import os
from multiprocessing import get_context
from trio_data import *
import controls as ct
from gap import POINTS,parts
from joins import MODELS,genotype

CUTS=(.95,.99)
NOISE=("clean","stress")


def run(task):
    trial,model,noise,cutoff,split=task
    d=genotype(trial,model,noise)
    m=ct.D["gp"].max(2).min(1)>=cutoff
    a={k:v[m] for k,v in d.items()}
    ends,q=ct.call(a,WORK/("maskedrun"+str(os.getpid())))
    blocks=parts(a,q["TE"])
    spans=any(lo<=POINTS[0] and hi>=POINTS[1] for lo,hi in blocks)
    u,v=ends.get("TE",(0,0))[:2]
    survey=len(ends)==3 and ends["TR"][3]-ends["TR"][2]>=5
    delta=ends["ER"][2]-ends["TR"][2] if survey else None
    return dict(model=model,noise=noise,cutoff=cutoff,seed=64217+trial,
                originally_split=split,now_unbroken=int(spans),closed=split*int(spans),
                reported=int(u<=POINTS[0] and v>=POINTS[1]),survey=int(survey),
                aligned=int(survey and abs(delta)<=.05),left_diff=rnd(delta) if survey else ".")


if __name__=="__main__":
    rows=read(OUT/"join_trials.tsv")
    jobs=[(int(r["seed"])-64217,r["model"],r["noise"],t,int(r["split"]))
          for r in rows for t in CUTS if r["noise"] in NOISE]
    with get_context("fork").Pool(6,initializer=ct.prepare) as pool:
        results=pool.map(run,jobs,chunksize=4)
    out("mask_trials",results)
    block=[]
    for model in MODELS:
        for noise in NOISE:
            for cut in CUTS:
                rr=[r for r in results if r["model"]==model and r["noise"]==noise and r["cutoff"]==cut]
                counts={k:sum(r[k] for r in rr) for k in list(rr[0])[4:-1]}
                block.append(dict(model=model,noise=noise,cutoff=cut,trials=len(rr),**counts))
    out("mask_recovery",block)
    print("completed",len(results))
