"""Check the fixed network interval and preserve the historical pair's original test."""
import numpy as np
from sources import BP, CM, MOM, SON, SIS, TARGET, PANEL, PEERS, require
from transmissions import CUTS, transmission

MODES=("imputed","direct")


def call(n,tv,out,out_tv,m,m_tv,ref,ref_tv):
    if min(n/30,tv/6,out/300,out_tv/60)<1 or min(ref,ref_tv)==0:
        return "sparse"
    return "pass" if 100*m*out<90*ref*n and m_tv*out_tv<ref_tv*tv else "fail"


def direct_pairs(x,t):
    zone=(x["ch"]==11)&(x["bp"]>=BP[0])&(x["bp"]<=BP[1])
    for i,name in enumerate(("check","audit"),1):
        old,=[r for r in t[name] if r["source_row"]=="678"]
        require(old["result"]=="pass" and old["a"]==TARGET and old["b"]==SON
                and (int(old["start_bp"]),int(old["end_bp"]))==BP, "registered interval")
        for person in (SON,MOM,SIS):
            x1,x2=x["direct"][person],x["direct"][TARGET]
            called=(x1<3)&(x2<3)&(x["part"]==i)
            diff=np.where((x1==1)|(x2==1),.5,x1!=x2)
            r=dict(person=person,against=TARGET,partition=name)
            for tag,keep in (("in",zone),("out",~zone)):
                mask=called&keep
                r[tag+"_n"]=int(mask.sum())
                r[tag+"_tv"]=int((mask&x["tv"]).sum())
                r[tag+"_diff"]=float(diff[mask].sum())
                r[tag+"_diff_tv"]=float(diff[mask&x["tv"]].sum())
            r["result"]=call(*(r[k] for k in ("in_n","in_tv","out_n","out_tv","in_diff",
                                               "in_diff_tv","out_diff","out_diff_tv")))
            if person==SON:
                require(all(float(v)==float(old[k]) for k,v in r.items()
                            if k.startswith(("in_","out_"))) and r["result"]==old["result"],
                        ("replication",name,r))
            yield r


def spans(d):
    u,v=CM
    part=np.floor(4*(d["cm"]-u)/(v-u)).astype(int).clip(0,3)
    yield "whole",np.ones(len(part),bool)
    yield "left",part<2
    yield "right",part>=2
    for k in range(4):
        yield f"quarter_{k+1}",part==k
        yield f"omit_{k+1}",part!=k


def votes(d,mode,panel,cut):
    if mode=="direct":
        calls=np.array([d["obs"][p] for p in panel])
        called=calls<3
        require(np.isin(calls[called],(0,2)).all(),"single observations")
    else:
        calls=np.array([d["dose"][p] for p in panel])
        called=np.array([d["prob"][p]>=cut for p in panel])
    # A third-party heterozygote allows either transmission.
    return np.where(called&np.isin(calls,(0,2)),calls//2,-1),called


def background(others,mat):
    n=(others>=0).sum(axis=0)
    count=(others==mat).sum(axis=0)
    return n>=2, count/np.maximum(1,n)


def contrast(obs,others,mask,mat):
    ready,mean=background(others,mat)
    used=mask&ready&(obs>=0)
    n=int(used.sum())
    hit=int((used&(obs==mat)).sum())
    expected=float(mean[used].sum())
    return dict(n=n,maternal=hit,paternal=n-hit,expected_maternal=f"{expected:.8f}",
                difference=f"{(hit-expected)/n:.8f}" if n else "NA")


def row(d,mask,label,group,state,mat,pat,mode,cut,obs,called):
    resolved=mask&(state>=2)
    diff=mask&(state==3)
    one=obs[0]
    allele=one>=0
    explicit=diff&allele
    opp=resolved&allele
    return dict(gp=cut,mode=mode,span=label,sites=group,resolved=resolved.sum(),
                comparable=opp.sum(),opposite_maternal=(opp&(one!=mat)).sum(),
                opposite_paternal=(opp&(one!=pat)).sum(),shared_conflicts=(opp&(state==2)&(one!=mat)).sum(),
                distinct=diff.sum(),missing=(diff&~called[0]).sum(),
                permits_either=(diff&called[0]&~allele).sum(),
                raw_maternal=(explicit&(one==mat)).sum(),raw_paternal=(explicit&(one==pat)).sum(),
                **contrast(one,obs[1:],diff,mat))


def observed(d,win,tables):
    state,mat,pat=transmission(d["dose"][SON],d["dose"][MOM],"mother")
    for cut in CUTS:
        zone=win&(d["prob"][SON]>=cut)&(d["prob"][MOM]>=cut)
        if cut==.99:
            primary=zone
        for mode in MODES:
            obs,called=votes(d,mode,PANEL,cut)
            for label,sub in spans(d):
                if cut!=.99 and label!="whole":
                    continue
                subset=zone&sub
                for group,mask in (("all",subset),("tv",subset&d["tv"])):
                    tables["direction"].append(row(d,mask,label,group,state,mat,pat,mode,cut,obs,called))
            if cut!=.99:
                continue
            sites=zone&(state==3)
            for group,mask in (("all",sites),("tv",sites&d["tv"])):
                for j,p in enumerate(PANEL):
                    ref=np.delete(obs,j,axis=0)
                    tables["comparators"].append(dict(mode=mode,sites=group,person=p,
                        **contrast(obs[j],ref,mask,mat)))
                    if j:
                        tables["reference_checks"].append(dict(mode=mode,sites=group,
                            test="omit",person=p,**contrast(obs[0],ref[1:],mask,mat)))
                tables["reference_checks"].append(dict(mode=mode,sites=group,
                    test="mixed_capture",person="both",**contrast(obs[0],obs[1:3],mask,mat)))
                if mode=="direct":
                    for k,name in ((1,"check"),(2,"audit"),(0,"remainder")):
                        tables["direct_subsets"].append(dict(sites=group,partition=name,
                            **contrast(obs[0],obs[1:],mask&(d["part"]==k),mat)))
    return primary&(state==3),mat,pat


def simulation(d,sites,mat,pat,tables):
    # Each donor supplies a background and two artificial shared copies. The
    # target stays out of these tests. Preserve the donor-specific call masks.
    rng=np.random.default_rng(14853)
    for mode in MODES:
        panel,called=votes(d,mode,PEERS,.99)
        for j,p in enumerate(PEERS):
            ready,freq=background(np.delete(panel,j,axis=0),mat)
            own=d["hap"][p]
            mask=sites&ready&called[j]&np.isin(own,(0,1)).all(axis=1)
            if mode=="imputed":
                mask &= own.sum(axis=1)==d["dose"][p]
            for group,sub in (("all",mask),("tv",mask&d["tv"])):
                m,f,gt=mat[sub],pat[sub],own[sub]
                avg=freq[sub]
                for label,copy in (("mother",m),("father",f),("background",None)):
                    if mode=="imputed":
                        if copy is None:
                            result=np.array([np.where(gt[:,0]==gt[:,1],gt[:,0],-1)])
                        else:
                            result=np.where(gt.T==copy,copy,-1)
                    else:
                        # Draw one of the two alleles at the observed positions.
                        # In the background use the two donor copies. For a
                        # shared copy use each possible other chromosome in turn.
                        if copy is None:
                            pairs=[(gt[:,0],gt[:,1])]
                        else:
                            pairs=[(copy,gt[:,0]),(copy,gt[:,1])]
                        result=np.vstack([np.where(rng.random((500,len(m)))<.5,a,b)
                                          for a,b in pairs])
                    n=(result>=0).sum(1)
                    excess=np.where(result>=0,(result==m)-avg,0.).sum(1)
                    eligible=n>=(30 if group=="all" else 6)
                    a=int((eligible&(excess>1e-8)).sum())
                    b=int((eligible&(excess< -1e-8)).sum())
                    tables["implants"].append(dict(mode=mode,donor=p,sites=group,truth=label,
                        positions=len(m),trials=len(result),maternal=a,paternal=b,
                        ties=int(eligible.sum())-a-b,sparse=int((~eligible).sum())))


def compare(x,d,t,tables,dest):
    tables["pairs"].extend(direct_pairs(x,t))
    require(d["c"]==11,"target chromosome")
    mask=(d["bp"]>=BP[0])&(d["bp"]<=BP[1])
    require(mask.sum()==4532,"fixed marker count")
    win=d["keep"]&mask
    sites,mat,pat=observed(d,win,tables)
    # The saved family product alone must recover the same informative sites.
    saved=np.load(dest/"A_11.npy",allow_pickle=False)
    take=(saved["bp37"]>=BP[0])&(saved["bp37"]<=BP[1])&(saved["state"]==3)
    for key,v in (("bp37",d["bp"]),("mother",mat),("father",pat)):
        require(np.array_equal(saved[key][take],v[sites]),("saved reconstruction",key))
    simulation(d,sites,mat,pat,tables)
    for r in tables["direction"]:
        if r["span"]=="whole" and r["gp"]==.99:
            print(r["mode"],r["sites"],"M P, n, expected M, excess",
                  r["maternal"],r["paternal"],r["n"],r["expected_maternal"],r["difference"])
