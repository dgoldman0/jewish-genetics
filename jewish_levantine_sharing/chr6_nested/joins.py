"""Compare merged calls from one medieval segment and two planted segments."""
import os
from multiprocessing import get_context
from trio_data import *
import controls as ct
from gap import LEFT,RIGHT,POINTS,GAP,parts

MODELS=("uninterrupted","separate")
LOW=min(float(r["TE"]) for r in read(OUT/"gap.tsv"))


def genotype(trial,model,noise):
    seed=64217+trial
    rng=np.random.default_rng(seed)
    bp=ct.D["bp"]
    if model=="uninterrupted":
        h=ct.plant(ct.X,bp,"common",rng)
    else:
        h=ct.founders(ct.X,rng)
        for span,target,source in ((LEFT,0,1),(RIGHT,1,0)):
            m=inside(bp,span)
            h[m,1,target]=h[m,0,source]
        m=inside(bp,TR)
        h[m,2,0]=h[m,0,0]
    return ct.perturb(ct.D,h,rng,noise)


def run(task):
    trial,model,noise=task
    seed=64217+trial
    d=genotype(trial,model,noise)
    bp=d["bp"]
    ends,q=ct.call(d,WORK/("jointrial"+str(os.getpid())))
    # Any interval covering both points must also cover CENTER.
    assert POINTS[0]<ct.CENTER<POINTS[1]
    def find(spans,x):
        return next((s for s in spans if s[0]<=x<=s[1]),None)
    merged="TE" in ends and ends["TE"][0]<=POINTS[0] and ends["TE"][1]>=POINTS[1]
    spans=parts(d,q["TE"])
    a,b=(find(spans,x) for x in POINTS)
    split=a is not None and b is not None and a!=b
    prob=np.clip(1-q["TE"][0],0,1)
    minimum=min(prob[inside(bp,POINTS)])
    local=min(prob[inside(bp,GAP)])
    return dict(model=model,noise=noise,seed=seed,
                unbroken=int(a is not None and a==b),split=int(split),reported=int(merged),
                joined=int(split and merged),deep=int(minimum<=LOW),deep_gap=int(local<=LOW),
                joined_deep=int(split and merged and minimum<=LOW),
                joined_deep_gap=int(split and merged and local<=LOW),
                min_any=minimum,min_gap=local)


if __name__=="__main__":
    tasks=[(i,m,n) for i in range(ct.N) for m in MODELS for n in ct.NOISE]
    with get_context("fork").Pool(6,initializer=ct.prepare) as pool:
        rows=pool.map(run,tasks,chunksize=6)
    out("join_trials",rows)
    summary=[]
    for model in MODELS:
        for mode in ct.NOISE:
            rr=[r for r in rows if r["model"]==model and r["noise"]==mode]
            counts={k:sum(r[k] for r in rr) for k in list(rr[0])[3:-2]}
            summary.append(dict(model=model,noise=mode,trials=len(rr),**counts))
    out("join_recovery",summary)
    print("completed",len(rows))
