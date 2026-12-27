"""Apply the previous exponential crossover draws to the three distinct paths around a locus."""
from trio_data import *

OLD=(-999,-499,1,300,600)
LATER=(900,1050,1200)
BASE=(741,1300,28)
PARAMS=(BASE,(680,1250,25),(827,1400,30),(741,1300,25),(741,1300,30),
        (680,1300,28),(827,1300,28),(741,1250,28),(741,1400,28))
N=250000
BAND=.5


def geometry():
    d=load()
    spans={k:np.interp(v,d["bp"],d["cm"]) for k,v in
           (("survey",TE),("alternative",ALT),("TR",TR),("ER",ER))}
    rows=[]
    for name in ("survey","alternative"):
        a,b=spans[name]
        c,e=spans["TR"]
        f,g=spans["ER"]
        left=sorted([a,c,f],reverse=True)
        right=sorted([b,e,g])
        x,y=left[0]-left[1],right[1]-right[0]
        rows.append(dict(TE=name,TE_start=rnd(a),TE_end=rnd(b),TE_cm=rnd(b-a),TR_cm=rnd(e-c),
                    ER_cm=rnd(g-f),intersection=rnd(min(b,e,g)-max(a,c,f)),
                    left_discrepancy=rnd(x),right_discrepancy=rnd(y),min_per_end=rnd(max(x,y)/2)))
    out("geometry",rows)
    return spans


def draw(rng,n,t,e,r,k,model):
    """The two T-R ends are competing exponential events, conditional on a selected T-R length."""
    rate=t+r
    length=k+rng.exponential(1/rate,n)
    if model=="locus":
        # A gamma-2 survival beyond k is a mixture of one and two remaining waits.
        length+=rng.exponential(1/rate,n)*(rng.random(n)<1/(1+rate*k))
    expected=k+(1+(model=="locus")/(1+rate*k))/rate
    assert abs(length.mean()-expected)<9*np.sqrt(2/n)/rate
    left=rng.random(n)*length
    tr=np.stack([left,length-left],axis=1)
    first_t=rng.random((n,2))<t/rate
    # Extend only the branch that did not limit the selected T-R segment.
    t_arms=tr+rng.exponential(1/t,(n,2))*(~first_t)
    r_arms=tr+rng.exponential(1/r,(n,2))*first_t
    e_arms=rng.exponential(1/e,(n,2))
    te=np.minimum(t_arms,e_arms)
    er=np.minimum(r_arms,e_arms)
    assert np.array_equal(np.minimum(t_arms,r_arms),tr)
    for x,y,z in ((te,tr,er),(tr,te,er),(er,tr,te)):
        assert (x>=np.minimum(y,z)).all()
    return tr,te,er


def cells(n,dates,old,later,cut,model,seed,spans):
    s,e,g=dates
    tpath,epath,rpath=(1348-later)/(100*g),(e-later)/(100*g),(s+later-2*old)/(100*g)
    assert min(tpath,epath,rpath)>0
    assert abs((tpath+rpath)*100*g-(1348+s-2*old))<1e-8
    tr,te,er=draw(np.random.default_rng(seed),n,tpath,epath,rpath,cut,model)
    u,v,w=[a.sum(1) for a in (tr,te,er)]
    target=float(np.diff(spans["TR"])[0])
    third=float(np.diff(spans["ER"])[0])
    found=(w>=3)&(v>=3)
    close_tr=np.abs(u-target)<=BAND
    close_er=np.abs(w-third)<=BAND
    selected=found&close_tr
    joint=selected&close_er
    row=dict(old_ce=old,TE_ce=later,history="same" if old==later else "later",
             R_ce=s,E_ce=e,generation=g,cut=cut,model=model,seed=seed,draws=n,
             T_path=rnd(100*tpath),E_path=rnd(100*epath),R_path=rnd(100*rpath),
             RT_close=int(close_tr.sum()),found=int(found.sum()),selected=int(selected.sum()),
             joint_lengths=int(joint.sum()))
    for name in ("survey","alternative"):
        th=float(np.diff(spans[name])[0])
        exceeds=v>=th
        close_te=np.abs(v-th)<=BAND
        matches=joint&close_te
        # Use distinct conditions for a length contrast and an endpoint contrast.
        row[name+"_long"]=int((selected&exceeds).sum())
        row[name+"_rate"]=rnd((selected&exceeds).sum()/selected.sum()) if selected.any() else "."
        row[name+"_near"]=int((selected&close_te).sum())
        row[name+"_all_lengths"]=int(matches.sum())
        row[name+"_contains_TR"]=int((matches&(te>=tr).all(1)).sum())
        if name=="survey":
            assert row[name+"_contains_TR"]==0
    return row


def block(args):
    i,dates,old,later,k,model,spans=args
    return cells(N if dates==BASE else 50000,dates,old,later,k,model,433200+i,spans)


def main():
    from multiprocessing import get_context
    spans=geometry()
    jobs=[]
    for dates in PARAMS:
        for old in OLD:
            for later in (old,*LATER):
                for k in (4,5):
                    for model in ("tract","locus"):
                        if dates!=BASE and (k!=5 or model!="tract"):
                            continue
                        jobs.append((len(jobs),dates,old,later,k,model,spans))
    with get_context("fork").Pool(4) as pool:
        rows=pool.map(block,jobs)
    out("timing",rows)
    print(len(rows),sum(r["draws"] for r in rows),"selected T-R length draws")


if __name__=="__main__":
    main()
