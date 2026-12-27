"""Inspect ancIBD's own block reports and the effects of omitting the six marker observations."""
from itertools import product
from trio_data import *
from posteriors import call,orientation,masks,TARGET
from ancIBD.postprocessing import load_Postprocessing

FIRST=(100289626,100411417)


def sensitivity(d,post):
    rows,overlap=[],[]
    for cutoff in (.95,.99,.999):
        for minimum,gap in product(([0,2,3,4,5] if cutoff==.99 else [0,3,4,5]),(0,.75)):
            spec=dict(posterior=cutoff,minimum=minimum,gap=gap)
            pieces={}
            for pair,p in post.items():
                pp=load_Postprocessing()
                pp.set_params(ch=6,min_cm=minimum,cutoff_post=cutoff,max_gap=gap/100,output=False)
                df,_,_=pp.call_roh(d["cm"]/100,d["bp"],p)
                pieces[pair]=[]
                for _,r in df.iterrows():
                    a,b=int(r.StartBP),int(r.EndBP)
                    if a>TE[1] or b<TE[0]:
                        continue
                    pieces[pair].append((a,b))
                    rows.append(dict(**spec,pair=pair,lo=a,hi=b,start_cm=rnd(100*r.StartM),
                                     end_cm=rnd(100*r.EndM),length=rnd(100*r.lengthM)))
                if cutoff==.99 and minimum==3 and gap==.75:
                    assert TARGET[pair] in pieces[pair]
            intervals=[]
            for triple in product(*pieces.values()):
                a,b=max(s[0] for s in triple),min(s[1] for s in triple)
                if a<b:
                    left,right=np.interp([a,b],d["bp"],d["cm"])
                    intervals.append((right-left,a,b))
            longest,start,end=max(intervals,default=(0,".","."))
            overlap.append(dict(**spec,**{k:len(v) for k,v in pieces.items()},intersections=len(intervals),
                                total_cm=rnd(sum(x[0] for x in intervals)),longest_cm=rnd(longest),
                                start=start,end=end))
    out("reported",rows)
    out("intersections",overlap)


def leave_out(d):
    six=[int(r["bp"]) for r in read(PARENT/"chr6_disagreements/outputs/six.tsv")]
    original=inside(d["bp"],FIRST)
    assert original.sum()==42
    rows=[]
    for label,remove in (("all",[]),("six",six),("block",list(d["bp"][original]))):
        keep=~np.isin(d["bp"],remove)
        case={k:d[k][keep] for k in ("bp","cm","af","gp","hap","ab","tv")}
        bp=case["bp"]
        ends,q=call(case,WORK/("mask_"+label))
        p,z=orientation(q)
        present,clear,same=masks(p,z,.90)
        block=inside(bp,FIRST)
        available=clear.all(0)&block
        row=dict(omit=label,sites=int(block.sum()),triple=int((present&block).sum()),
                 resolved=int(available.sum()),TE_different=int((available&~same[0]&~same[1]&same[2]).sum()))
        for k in PAIRS:
            lo,hi=ends[k][:2] if k in ends else (".",".")
            row[k+"_start"]=lo
            row[k+"_end"]=hi
        for side,j in (("left",np.searchsorted(bp,FIRST[0])-1),("right",np.searchsorted(bp,FIRST[1]+1))):
            row[side+"_bp"]=bp[j]
            row[side+"_min_sharing"]=rnd(min(x[j] for x in p.values()))
            row[side+"_min_copy"]=rnd(np.maximum(z[:,:,j],1-z[:,:,j]).min())
            row[side+"_different"]="".join(l for l,v in zip("TER",same[:,j]) if not v) or "."
        rows.append(row)
    out("masked",rows)
    counts=[]
    for label,span in (("first42",FIRST),("common","common"),("short","short"),
                       ("disputed","disputed"),("syrian","syrian")):
        for threshold in (0,.99,.999):
            sel=inside(d["bp"],span)&(d["gp"][:,:2].max(2).min(1)>=threshold)
            a,b=d["hap"][sel,:2].sum(2).T
            counts.append(dict(region=label,cutoff=threshold,sites=len(a),same_genotype=(a==b).sum(),
                      both_het=((a==1)&(b==1)).sum(),opposed=(np.abs(a.astype(int)-b)==2).sum()))
    out("diploid",counts)


if __name__=="__main__":
    data=load()
    _,q=call(data,WORK/"actual")
    sensitivity(data,q)
    leave_out(data)
