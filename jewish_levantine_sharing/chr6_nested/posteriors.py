"""Replay the ancIBD survey and tabulate its four marked pair assignments."""
from trio_data import *
from ancIBD.run import hapBLOCK_chrom

REGIONS=("common","short","disputed","beyond","syrian")
TARGET = dict(TE=TE,TR=TR,ER=ER)
CENTER = sum(ER)//2


def call(d,folder,swap=False):
    folder.mkdir(exist_ok=True,parents=True)
    with h5py.File(folder/"ch6.h5","w") as f:
        f.create_dataset("samples",data=np.array(IDS,dtype=object),dtype=h5py.string_dtype("utf-8"))
        for k,x in (("POS",d["bp"]),("MAP",d["cm"]/100),("AF_ALL",d["af"]),
                    ("REF",np.array([s[0] for s in d["ab"]],"S1")),
                    ("ALT",np.array([s[1] for s in d["ab"]],"S1"))):
            f["variants/"+k]=x
        h=d["hap"].copy()
        if swap:
            h[:,0]=h[:,0,::-1].copy()
        f["calldata/GT"]=h
        f["calldata/GP"]=d["gp"]
    post={}
    ends={}
    for k,(a,b) in PAIRS.items():
        assert a<b
        frame,q,m=hapBLOCK_chrom(folder_in=str(folder/"ch"),iids=[IDS[a],IDS[b]],
                           ch=6,p_col="variants/AF_ALL",min_cm=3.0,cutoff_post=.99,output=False)
        assert q.shape==(5,len(m)) and np.allclose(m,d["cm"]/100)
        assert np.isfinite(q).all() and np.allclose(q.sum(0),1,atol=1.e-5)
        post[k]=q
        hits=[r for _,r in frame.iterrows() if int(r.StartBP)<=CENTER<=int(r.EndBP)]
        assert len(hits)<=1
        if hits:
            r,=hits
            ends[k]=(int(r.StartBP),int(r.EndBP),float(r.StartM)*100,float(r.EndM)*100)
    return ends,post


def orientation(post):
    # Columns follow the input HDF5 order T,E,R. State 1+2*i+j uses copies i,j.
    p={k:np.clip(1-q[0],0,1) for k,q in post.items()}
    views=[[] for i in IDS]
    for k,(a,b) in PAIRS.items():
        q=post[k][1:].reshape(2,2,-1)
        for j,margin in ((a,q.sum(1)),(b,q.sum(0))):
            views[j].append(margin[1]/np.maximum(1e-20,margin.sum(0)))
    z=np.asarray(views)
    return p,z


def masks(p,z,level):
    present=np.stack([p[k]>=.99 for k in PAIRS])
    triple=present.all(0)
    sure=(np.maximum(z,1-z).min(1)>=level)&triple
    agree=(z[:,0]>.5)==(z[:,1]>.5)
    return triple,sure,agree


def assess(d,p,z,name="common",level=.9):
    site=inside(d["bp"],name)
    eligible,sure,agree=masks(p,z,level)
    bounds=np.interp(BOUNDS[name],d["bp"],d["cm"])
    left=d["cm"]<bounds.mean()
    all_resolved=site&sure.all(0)
    same=all_resolved&agree.all(0)
    n=int(all_resolved.sum())
    tv=int((all_resolved&d["tv"]).sum())
    hl=[int((all_resolved&m).sum()) for m in (left,~left)]
    good=[int((same&m).sum()) for m in (left,~left)]
    ok=n>=20 and tv>=5 and min(hl)>0
    result=dict(sites=int(site.sum()),three_calls=int((site&eligible).sum()),resolved=n,tv=tv,
                same=int(same.sum()),same_tv=int((same&d["tv"]).sum()),left=hl[0],left_same=good[0],
                right=hl[1],right_same=good[1],adequate=int(ok),
                pass_rule=int(ok and same.sum()>=.95*n and all(2*g>h for g,h in zip(good,hl))))
    for i,person in enumerate("TER"):
        m=site&sure[i]
        result[person+"_resolved"]=int(m.sum())
        result[person+"_opposite"]=int((m&~agree[i]).sum())
    return result


def main():
    d=load()
    ends,q=call(d,WORK/"actual")
    print(ends)
    assert all(ends[k][:2]==span for k,span in TARGET.items()),ends
    ends2,q2=call(d,WORK/"flip",True)
    assert ends==ends2
    rows=[]
    for k,(lo,hi,a,b) in ends.items():
        order=[0,3,4,1,2] if k.startswith("T") else list(range(5))
        err=float(np.max(np.abs(q[k]-q2[k][order])))
        assert err<1.e-6,err
        rows.append(dict(pair=k,lo=lo,hi=hi,start_cm=rnd(a),end_cm=rnd(b),length_cm=rnd(b-a),
                         max_relabel_difference=err))
    out("segments",rows)
    p,z=orientation(q)
    summaries=[]
    for name in REGIONS:
        for level in (.75,.9,.95):
            entry=dict(region=name,threshold=level,**assess(d,p,z,name,level))
            summaries.append(entry)
            if level==.9:
                print(name,entry)
    out("orientation",summaries)
    rows=[]
    for j in np.flatnonzero(inside(d["bp"],"syrian")):
        row=dict(bp=d["bp"][j],cm=rnd(d["cm"][j]),tv=int(d["tv"][j]))
        for k in PAIRS:
            row[k]=rnd(p[k][j])
        for i,person in enumerate("TER"):
            for k,val in zip([k for k in PAIRS if person in k],z[i,:,j]):
                row[person+"1_"+k]=rnd(val)
        rows.append(row)
    out("margins",rows)


if __name__=="__main__":
    main()
