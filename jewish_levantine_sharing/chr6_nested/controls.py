"""Plant observed donor chromosomes and run the same unmodified ancIBD and summary rules."""
import os
from multiprocessing import get_context
from collections import defaultdict
from trio_data import *
from posteriors import call, assess, orientation, TARGET, CENTER

MODELS=("common","switch","opposite","cycle","TE","none")
NOISE=("clean","phase","stress")
N=120


def founders(x,rng):
    return x[:,rng.choice(x.shape[1]//2,6,replace=False)*2+rng.integers(0,2,6)].reshape(-1,3,2)


def plant(x,bp,model,rng):
    # Index 0 is the focal copy shared by T and E. The extra copy is 1.
    h=founders(x,rng)
    if model!="none":
        t=inside(bp,TE)
        h[t,1,0]=h[t,0,0]
    tr=inside(bp,TR)
    if model in ("common","switch"):
        h[tr,2,0]=h[tr,0,0]
        if model=="switch":
            m=tr&~inside(bp,ER)
            h[m,2,0]=h[m,0,1]
    if model in ("opposite","cycle"):
        h[tr,2,0]=h[tr,0,1]
    if model=="cycle":
        m=inside(bp,ER)
        h[m,2,1]=h[m,1,1]
    return h


def perturb(d,h,rng,mode):
    n=len(h)
    if mode!="clean":
        # Exchange the two labels at Poisson-distributed positions, independently by person.
        events=rng.poisson(.5*np.diff(d["cm"],prepend=d["cm"][0])[:,None],size=(n,3))
        flip=np.cumsum(events,axis=0)%2==1
        h[flip]=h[flip][:,::-1]
    confidence=np.ones((n,3))
    if mode=="stress":
        confidence=d["gp"].max(2).astype(float)
        # Force one allele error at a subset of sites, using the original uncertainty as a stress scale.
        idx=np.where(rng.random((n,3))<1-confidence)
        h[idx[0],idx[1],rng.integers(0,2,len(idx[0]))]^=1
    gp=np.eye(3)[h.sum(2)]
    gp=gp*confidence[:,:,None]+(1-gp)*(1-confidence[:,:,None])*.5
    return dict(d,hap=h,gp=gp)


def prepare():
    global D,X
    d=load()
    m=inside(d["bp"],(85000000,114000000))
    D={k:d[k][m] for k in ("bp","cm","ab","gp","tv","af")}
    donors=load("donors")
    X=donors["x"][indices(donors["bp"],D["bp"])]
    # The flanking context must be long enough for the local replay.
    actual={**D,"hap":d["hap"][m]}
    ends,p=call(actual,WORK/("check"+str(os.getpid())))
    assert all(ends[k][:2]==v for k,v in TARGET.items())
    assert assess(D,*orientation(p))["same"]==586


def run(task):
    trial,model,mode=task
    seed=64217+trial
    rng=np.random.default_rng(seed)
    d=perturb(D,plant(X,D["bp"],model,rng),rng,mode)
    ends,post=call(d,WORK/("run"+str(os.getpid())))
    p,z=orientation(post)
    stats=assess(d,p,z)
    side=assess(d,p,z,"disputed")
    scores=dict(model=model,noise=mode,seed=seed)
    for k in PAIRS:
        a,b=ends[k][2:] if k in ends else (0.,0.)
        scores[k+"_cm"]=rnd(b-a)
        scores[k+"_start"]=rnd(a) if k in ends else "."
        scores[k+"_end"]=rnd(b) if k in ends else "."
    complete=len(ends)==3
    above=complete and scores["TR_cm"]>=5
    scores.update(complete=int(complete),survey=int(above),left_gap=".",right_gap=".",contained=0)
    if complete:
        a,b=ends["TR"][2:]
        c,e=ends["ER"][2:]
        scores.update(left_gap=rnd(c-a),right_gap=rnd(e-b),
                    contained=int(ends["TE"][2]<=min(a,c) and ends["TE"][3]>=max(b,e)))
    scores.update(stats,side_resolved=side["resolved"],side_same=side["same"],side_pass=side["pass_rule"])
    return scores


def summarize(rows):
    t=read(OUT/"segments.tsv")
    obs={r["pair"]:r for r in t}
    gap=float(obs["ER"]["start_cm"])-float(obs["TR"]["start_cm"])
    summary=[]
    for model in MODELS:
        for mode in NOISE:
            rr=[r for r in rows if r["model"]==model and r["noise"]==mode]
            if not rr:
                continue
            subset=[r for r in rr if int(r["survey"])]
            enclosed=[r for r in subset if int(r["contained"])]
            def total(x,key):
                return sum(int(r[key]) for r in x)
            def jumps(x):
                return sum(float(r["left_gap"])>=gap-1e-6 for r in x)
            def med(x,field):
                return rnd(np.median([float(r[field]) for r in x])) if x else "."
            summary.append(dict(model=model,noise=mode,trials=len(rr),three=total(rr,"complete"),
                  survey=len(subset),resolved=total(rr,"adequate"),passes=total(rr,"pass_rule"),
                  survey_resolved=total(subset,"adequate"),survey_pass=total(subset,"pass_rule"),
                  survey_side_pass=total(subset,"side_pass"),left_gap=jumps(subset),enclosed=len(enclosed),
                  enclosed_gap=jumps(enclosed),median_TE_cm=med(subset,"TE_cm"),
                  median_TR_cm=med(subset,"TR_cm"),median_ER_cm=med(subset,"ER_cm"),
                  median_left_gap=med(subset,"left_gap")))
    out("recovery",summary)


if __name__=="__main__":
    number=int(sys.argv[1]) if len(sys.argv)>1 else N
    tasks=[(i,m,e) for i in range(number) for m in MODELS for e in NOISE]
    with get_context("fork").Pool(6,initializer=prepare) as pool:
        rows=[]
        for i,row in enumerate(pool.imap(run,tasks,chunksize=6)):
            rows.append(row)
            if i%270==269:
                print(i+1,flush=True)
    if number==N:
        out("trials",rows)
        summarize(rows)
    print("calibrated",len(rows))
