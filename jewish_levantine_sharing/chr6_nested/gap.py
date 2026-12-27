"""Inspect the two unmerged blocks, original observations in the gap and reporting sensitivity."""
from trio_data import *
from posteriors import assess,orientation,call
from ancIBD.postprocessing import load_Postprocessing
import read_review

LEFT=(TE[0],103229346)
RIGHT=(103486590,TE[1])
GAP=(LEFT[1]+1,RIGHT[0]-1)
CORE=(RIGHT[0],ER[1])
POINTS=(100000000,105000000)


def parts(d,q):
    pp=load_Postprocessing()
    pp.set_params(ch=6,min_cm=3.,cutoff_post=.99,max_gap=0,output=False)
    df,_,_=pp.call_roh(d["cm"]/100,d["bp"],q)
    return [(int(r.StartBP),int(r.EndBP)) for _,r in df.iterrows() if r.EndBP>=TE[0] and r.StartBP<=TE[1]]


def joint_parts(d,q):
    result=[]
    for lab,span in (("left",LEFT),("right",RIGHT)):
        x=sorted([np.interp(a,d["bp"],d["cm"]) for a in (span[0],TR[0],ER[0])],reverse=True)
        y=sorted([np.interp(a,d["bp"],d["cm"]) for a in (span[1],TR[1],ER[1])])
        result.append(dict(piece=lab,start=span[0],end=span[1],length=rnd(np.diff(np.interp(span,d["bp"],d["cm"]))[0]),
                        common_length=rnd(y[0]-x[0]),left_discrepancy=rnd(x[0]-x[1]),right_discrepancy=rnd(y[1]-y[0])))
    out("separate",result)
    BOUNDS["right_core"]=CORE
    p,z=orientation(q)
    out("right_orientation",[dict(level=l,**assess(d,p,z,"right_core",l)) for l in (.75,.90,.95)])
    read_review.prepare()
    summary,detail=read_review.evidence("right_core")
    out("right_summary",summary)
    out("right_checks",detail)


def inspect(d,q):
    gt=d["hap"].sum(2).astype(int)
    gp=d["gp"].max(2)
    gap=inside(d["bp"],GAP)
    conflict=gap&(np.abs(gt[:,0]-gt[:,1])==2)
    rows=[]
    for j in np.where(gap)[0]:
        row=dict(bp=d["bp"][j],cm=rnd(d["cm"][j]),ref=d["ab"][j][0],alt=d["ab"][j][1],
                 tv=int(d["tv"][j]),conflict=int(conflict[j]))
        for k,post in q.items():
            row[k]=float(1-post[0,j])
        for i,who in enumerate("TER"):
            row[who+"_gt"]="|".join(map(str,d["hap"][j,i]))
            row[who+"_gp"]=rnd(gp[j,i])
            for k,t in enumerate((7,2)):
                for a,label in enumerate(("ref","alt")):
                    row[f"{who}_{label}_{t}"]=d["reads"][k,j,i,a]
        rows.append(row)
    out("gap",rows)
    rows=[]
    for level in (0,.9,.95,.99,.999):
        ok=gap&(gp[:,:2].min(1)>=level)
        rows.append(dict(cutoff=level,opportunities=ok.sum(),conflicts=(conflict&ok).sum(),
                       tv=(ok&d["tv"]).sum(),conflict_tv=(ok&conflict&d["tv"]).sum(),
                       R_heterozygous=(ok&conflict&(gt[:,2]==1)).sum()))
    out("gap_calls",rows)
    rg=load("read_grid")
    rows=[]
    for k,t in enumerate((7,2)):
        y=rg["calls"][k,:,:2]
        for n in (1,3):
            ok=inside(rg["bp"],GAP)&(y.sum(2)>=n).all(1)&(y.min(2)==0).all(1)
            bad=y.argmax(2)[:,0]!=y.argmax(2)[:,1]
            for grid,mask in (("all",rg["bp"]>0),("outside",~np.isin(rg["bp"],d["bp"]))):
                eligible=ok&mask
                tv=eligible&tv_mask(rg["ab"])
                rows.append(dict(trim=t,min_depth=n,grid=grid,unanimous=eligible.sum(),opposing=(eligible&bad).sum(),
                              tv=tv.sum(),tv_opposing=(tv&bad).sum()))
    out("gap_reads",rows)
    checks=[]
    for name,drop in (("none",np.zeros(len(gap),bool)),("opposed",conflict),
                      ("other",gap&~conflict),("entire",gap)):
        a={key:d[key][~drop] for key in ("bp","af","cm","tv","hap","gp","ab")}
        ends,p=call(a,WORK/("join_"+name))
        blocks=parts(a,p["TE"])
        spanning=[s for s in blocks if s[0]<=POINTS[0] and s[1]>=POINTS[1]]
        m=inside(a["bp"],GAP)
        checks.append(dict(omit=name,removed=drop.sum(),lowest_te=min(1-p["TE"][0,m],default="."),
                           separate=len(blocks),spans_both=int(bool(spanning)),
                           start=ends.get("TE",(".","."))[0],stop=ends.get("TE",(".","."))[1]))
    out("gap_omissions",checks)
    p,z=orientation(q)
    rows=[]
    for side,span in (("left",LEFT),("right",RIGHT)):
        for threshold in (.90,.95):
            enough=inside(d["bp"],span)&(p["TE"]>=.99)&(np.maximum(z[:2,0],1-z[:2,0]).min(0)>=threshold)
            ix=np.flatnonzero(enough)
            pick=ix[-1] if side=="left" else ix[0]
            rows.append(dict(side=side,threshold=threshold,markers=len(ix),nearest=d["bp"][pick],
                             T_copy=int(z[0,0,pick]>.5),E_copy=int(z[1,0,pick]>.5)))
    out("flanks",rows)


if __name__=="__main__":
    d=load()
    _,q=call(d,WORK/"actual")
    assert parts(d,q["TE"])==[LEFT,RIGHT]
    inspect(d,q)
    joint_parts(d,q)
