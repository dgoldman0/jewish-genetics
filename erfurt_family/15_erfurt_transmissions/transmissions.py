"""Recover the two transmitted alleles at identifiable sites. No statistical phase extension."""
import numpy as np
from sources import PAIRS, SON, MOM, SIS, IMPUTED, BP, require, sha

CUTS=(.95,.99,.999)
# Codes are from the child's perspective, 0=conflict, 1=ambiguous, 2=equal, 3=distinct.
STATE=("conflict","ambiguous","equal","distinct")
MARKER=np.dtype([
    ("chrom","u1"),("bp37","<i4"),("cm","<f8"),("ref","S1"),("alt","S1"),("tv","?"),
    ("child_dose","i1"),("sampled_dose","i1"),("child_gp","<f4"),("sampled_gp","<f4"),
    ("child_observed","?"),("sampled_observed","?"),
    ("state","i1"),("mother","i1"),("father","i1")
])


def make_lookup():
    lut=np.full((3,3,3),-1,dtype="i1")
    for child in range(3):
        for parent in range(3):
            choices={(x,y) for x in (0,1) for y in (0,1)
                     if x+y==child and parent-x in (0,1)}
            if len(choices)==1:
                x,y=choices.pop()
                lut[child,parent]=(2+int(x!=y),x,y)
            else:
                lut[child,parent,0]=int(bool(choices))
    return lut


LUT=make_lookup()


def transmission(child,parent,role):
    state,a,b=LUT[child,parent].T
    require(role in ("mother","father"),"parent role")
    return (state,a,b) if role=="mother" else (state,b,a)


def check_logic():
    for x in range(3):
        for y in range(3):
            state,a,b=map(int,LUT[x,y])
            if abs(x-y)==2:
                require((state,a,b)==(0,-1,-1),"opposite homozygotes")
            elif x==y==1:
                require((state,a,b)==(1,-1,-1),"both heterozygous")
            elif x==1:
                require((state,a,b)==(3,y//2,1-y//2),"distinguishing")
            else:
                require((state,a,b)==(2,x//2,x//2),"same")
            require(tuple(transmission(x,y,"father"))==(state,b,a),"reverse labels")


def audit_file(path,role,expected):
    z=np.load(path,allow_pickle=False)
    require(z.dtype==MARKER and (np.diff(z["bp37"])>0).all(),"transmission order")
    require((z["child_gp"]>=.99).all() and (z["sampled_gp"]>=.99).all(),"genotype floor")
    x,y=z["child_dose"],z["sampled_dose"]
    state=np.select([abs(x-y)==2,(x==1)&(y==1),x==1],[0,1,3],default=2)
    known=np.where(state<2,-1,np.where(x==1,y//2,x//2))
    other=np.where(state<2,-1,x-known)
    miss="father" if role=="mother" else "mother"
    require(np.array_equal(z["state"],state) and np.array_equal(z[role],known) and
            np.array_equal(z[miss],other),"independent reconstruction")
    require(len(z)==expected,"row count")
    return z


def sibling(d,state,son,mother,region,tag,subset):
    sis=d["obs"][SIS]
    mask=region&(sis<3)
    # Where the mother has two copies of the same allele, a different allele in
    # a direct observation of the sister can be assigned to the father.
    require(np.isin(sis[mask],(0,2)).all(),"single observation per sister site")
    diff=mask&(state==3)
    equal=mask&(state==2)&(mother!=1)
    return dict(chrom=d["c"],span=tag,sites=subset,distinct_seen=diff.sum(),
                other_than_mother=(diff&(sis!=mother)).sum(),equal_hom_seen=equal.sum(),
                opposite=(equal&(sis!=son)).sum())


def reconstruct(d,tables,dest):
    c=d["c"]
    check_logic()
    for p in IMPUTED:
        dose,prob,obs=d["dose"][p],d["prob"][p],d["obs"][p]
        calls=(prob>=.99)&d["keep"]&(obs<3)&(dose!=1)
        tables["polarity"].append(dict(sample=p,chrom=c,called=calls.sum(),
                                       agree=(calls&(dose==obs)).sum()))
    for family,child,parent,role in PAIRS:
        x,y=d["dose"][child],d["dose"][parent]
        state,mat,pat=transmission(x,y,role)
        for cut in CUTS:
            joint=(d["prob"][child]>=cut)&(d["prob"][parent]>=cut)
            take=joint&d["keep"]
            for subset,mask in (("all",np.ones(len(x),bool)),("tv",d["tv"])):
                part=take&mask
                n=np.bincount(state[part],minlength=4)
                direct=part&(state==3)&(d["obs"][child]<3)&(d["obs"][parent]<3)
                tables["transmissions"].append(dict(family=family,child=child,parent=parent,
                    sampled_role=role,chrom=c,gp=cut,sites=subset,before=(joint&mask).sum(),
                    usable=part.sum(),**dict(zip(STATE,n)),resolved=n[2]+n[3],
                    distinct_both_observed=direct.sum()))
                if child==SON and cut==.99:
                    tables["sister"].append(sibling(d,state,x,y,part,"chromosome",subset))
                    if c==11:
                        win=(d["bp"]>=BP[0])&(d["bp"]<=BP[1])
                        tables["sister"].append(sibling(d,state,x,y,part&win,"target",subset))
            if cut!=.99:
                continue
            z=np.empty(int(take.sum()),dtype=MARKER)
            z["chrom"]=c
            for k,v in (("bp37",d["bp"]),("cm",d["cm"]),("ref",d["ref"]),("alt",d["alt"]),
                        ("tv",d["tv"]),("child_dose",x),("sampled_dose",y),
                        ("child_gp",d["prob"][child]),("sampled_gp",d["prob"][parent]),
                        ("child_observed",d["obs"][child]<3),
                        ("sampled_observed",d["obs"][parent]<3),("state",state),
                        ("mother",mat),("father",pat)):
                z[k]=v[take]
            path=dest/f"{family}_{c:02}.npy"
            np.save(path,z,allow_pickle=False)
            audit_file(path,role,int(take.sum()))
            tables["products"].append(dict(family=family,child=child,parent=parent,sampled_role=role,
                chrom=c,file=path.name,records=len(z),size_bytes=path.stat().st_size,sha256=sha(path)))


def validate_totals(tables):
    for family,expected in (("A",470159),("B",545777)):
        rows=[r for r in tables["transmissions"] if r["family"]==family and r["gp"]==.99
              and r["sites"]=="all"]
        def total(field):
            return sum(r[field] for r in rows)
        require(total("before")==expected,(family,total("before"),expected))
        require(total("conflict")<=.02*total("usable"),"opposing homozygotes")
        print(family,"joint, usable, equal, distinct, ambiguous, conflict",
              *[total(k) for k in ("before","usable","equal","distinct","ambiguous","conflict")])
    for p in IMPUTED:
        rows=[r for r in tables["polarity"] if r["sample"]==p]
        n=sum(r["called"] for r in rows)
        ok=sum(r["agree"] for r in rows)
        require(n>0 and ok/n>=.98, ("observed dosage check",p,ok,n))
