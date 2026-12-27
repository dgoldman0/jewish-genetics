"""Use the toolkit's copy assignments on the directly observed allele counts."""
from multiprocessing import get_context
from trio_data import *
from controls import MODELS, N, plant
from genetic_kinship import copies

DRAWS=21
REGIONS=("common","short","disputed","syrian","beyond")


def prepare():
    global G, REF
    rg=load("read_grid")
    d=load()
    q=load("donors")
    keep=(rg["calls"][1].sum(2)>0).all(1)
    bp=rg["bp"][keep]
    i=indices(q["bp"],bp)
    ab=rg["ab"][keep]
    assert (q["ab"][i]==ab).all()
    G=dict(bp=bp,counts=rg["calls"][:,keep],tv=tv_mask(ab),cm=np.interp(bp,d["bp"],d["cm"]),
           off=~np.isin(bp,d["bp"]),tag=np.isin(bp,TAGS),x=q["x"][i],all=q["alt"][i])
    REF={k:np.interp(v,d["bp"],d["cm"]) for k,v in BOUNDS.items()}


def compare(lab,key,t,panel,doses,rng):
    left,right=REF[lab]
    mask=inside(G["bp"],lab)&(doses.sum(2)>0).all(1)
    if key=="outside":
        mask &= G["off"]
    if key=="unselected":
        mask &= ~G["tag"]
    counts=doses[mask]
    n=len(counts)
    cm=G["cm"][mask]
    if panel=="eur":
        ones,total=G["x"][mask].sum(1),1006
    else:
        ones,total=G["all"][mask],5008
    data=dict(chrom=np.full(n,6),bp=G["bp"][mask],tv=G["tv"][mask],cm=cm,ones=ones,zeros=total-ones)
    use=(ones>=2)&(total-ones>=2)
    halves=cm<.5*(left+right)
    tv=data["tv"]&use
    meta=dict(region=lab,grid=key,trim=t,panel=panel,covered=n,eligible=int(use.sum()),
              tv=int(tv.sum()),left_tv=int((tv&halves).sum()),right_tv=int((tv&~halves).sum()))
    enough=meta["tv"]>=20 and min(meta["left_tv"],meta["right_tv"])>=5
    estimates=[]
    labels=[]
    for j in range(DRAWS):
        data["calls"]=(rng.random((n,3))<counts[:,:,1]/counts.sum(2)).astype("i1")
        check=copies.compare(data,[(6,float(left),float(right+1.e-7))])["checks"][0]
        rows=[r for r in check if r["comparison"]=="triple"]
        assert len(rows)==10
        estimates.append([float(r["difference"]) if r["observed"] else np.nan for r in rows])
        labels.append([r["alternative"] for r in rows])
    values=np.asarray(estimates)
    med=np.median(values,0)
    full=np.array([0,5])
    summary=dict(**meta,adequate=int(enough),median_ts=rnd(med[0]),median_tv=rnd(med[5]),
                 positive=int((med[full]>0).all()),stable=int((med>0).all()))
    detail=[]
    for j,row in enumerate(rows):
        cnt={name:sum(x[j]==name for x in labels) for name in sorted(set(x[j] for x in labels))}
        winner=max(cnt,key=cnt.get)
        detail.append(dict(**meta,marker=row["markers"],omit=row["omit"],sites=row["observed"],
                minimum=rnd(values[:,j].min()),median=rnd(med[j]),maximum=rnd(values[:,j].max()),
                favors_shared=int((values[:,j]>0).sum()),draws=DRAWS,
                top_alternative=winner,times=cnt[winner]))
    return summary,detail


def evidence(lab):
    summary,detail=[],[]
    for k,t in enumerate((7,2)):
        for group in ("eur","all"):
            for key in ("all","outside","unselected"):
                if key=="unselected" and lab not in ("disputed","syrian"):
                    continue
                meta,rows=compare(lab,key,t,group,G["counts"][k],np.random.default_rng(19081+k))
                summary.append(meta)
                detail.extend(rows)
    return summary,detail


def result(rows):
    assert len(rows)==4
    return dict(covered=int(all(r["adequate"] for r in rows)),all_positive=int(all(r["positive"] for r in rows)),
       primary_stable=rows[0]["stable"],passes=int(all(r["adequate"] and r["positive"] for r in rows) and rows[0]["stable"]))


def trial(task):
    i,model=task
    seed=84001+i
    rng=np.random.default_rng(seed)
    h=plant(G["x"],G["bp"],model,rng)
    # One observed base at a time from the two copies. The second trim adds bases.
    prob=h.mean(2)*.99+.005
    cov=G["counts"].sum(3)
    assert (cov[1]>=cov[0]).all()
    alt=rng.binomial(cov[0],prob)
    other=rng.binomial(cov[1]-cov[0],prob)
    rows=[]
    for k,t in enumerate((7,2)):
        y=alt if k==0 else alt+other
        c=np.stack((cov[k]-y,y),axis=2)
        for group in ("eur","all"):
            meta,_=compare("common","all",t,group,c,np.random.default_rng(19081+k))
            rows.append(meta)
    return dict(model=model,seed=seed,median_ts=rows[0]["median_ts"],median_tv=rows[0]["median_tv"],**result(rows))


if __name__=="__main__":
    prepare()
    data=[evidence(l) for l in REGIONS]
    summary=[r for s,_ in data for r in s]
    out("read_summary",summary)
    out("read_checks",[r for _,d in data for r in d])
    status=[]
    for lab in REGIONS:
        for key in ("all","outside","unselected"):
            rows=[r for r in summary if r["region"]==lab and r["grid"]==key]
            if rows:
                status.append(dict(region=lab,grid=key,**result(rows)))
    out("read_decisions",status)
    print(status[0],summary[0],flush=True)
    if "--test" in sys.argv:
        print(trial((0,"common")))
    else:
        with get_context("fork").Pool(8) as pool:
            rows=[]
            for n,row in enumerate(pool.imap(trial,[(i,m) for i in range(N) for m in MODELS],chunksize=3)):
                rows.append(row)
                if n%120==119:
                    print(n+1,flush=True)
        out("read_trials",rows)
        score=[]
        for model in MODELS:
            block=[r for r in rows if r["model"]==model]
            score.append(dict(model=model,trials=len(block),**{k:sum(r[k] for r in block)
                          for k in ("covered","all_positive","primary_stable","passes")}))
        out("read_recovery",score)
        print(score)
