"""Necessary allele checks, including the exact narrow regional comparison."""
import numpy as np

from materials import check, source, MID, PAIR, save


def calls(counts):
    x,y,_ = counts.astype(float).T
    depth = x+y
    high,low = np.log(.99),np.log(.01)
    likelihood = np.column_stack([high*y+low*x,depth*np.log(.5),high*x+low*y])
    gt = likelihood.argmax(1)
    likelihood.sort(axis=1)
    gt[(depth<6)|((likelihood[:,2]-likelihood[:,1])<np.log(20))] = -1
    return gt


def fixed(a,b):
    # Genotype dosage counts the first base of each ordered pair.
    x,y = calls(a),calls(b)
    ok = (x>=0)&(y>=0)&(a[:,2]==0)&(b[:,2]==0)&(abs(x-y)!=2)&~((x==1)&(y==1))
    return np.where(ok,((x==2)|(y==2)).astype("i1"),-1)


def score_original(raw,expected,p,left,tv):
    # Reproduce the exact likelihood expression and summation order from the regional study.
    q0 = .01+.98*p
    q1 = (.99+q0)/2
    miss = np.log((1-q1)/(1-q0))
    slope = np.log(q1/q0)-miss
    valid = raw<2
    hit = raw==expected
    score = np.where(valid,miss+slope*hit,0.)
    return dict(sites=valid.sum(1),match=hit.sum(1),tv_sites=valid[:,tv].sum(1),
                left_sites=valid[:,left].sum(1),right_sites=valid[:,~left].sum(1),
                ll=score.sum(1),left=score[:,left].sum(1),right=score[:,~left].sum(1),tv=score[:,tv].sum(1))


def original(g,d,modern,dest):
    original = fixed(*g.original)
    archival = source("regional")
    records,checks = [],[]
    codes = [r for r in source("anatolia") if r["role"]=="earlier"]
    for key in ("earlier","expanded"):
        ref = [r["id"] for r in codes if r[key]=="1"]
        raw = g.raw[[g.ids.index(k) for k in ref]]
        a,b = (raw==1).sum(0),(raw==0).sum(0)
        take = (original>=0)&(a+b>=14)&(a>=2)&(b>=2)
        expected = original[take]
        prob = (np.where(original==1,a,b)[take]+.5)/((a+b)[take]+1)
        tv = g.tv[take]
        old, = [r for r in source("known") if r["reference"]==key and r["part"]=="best"]
        check((int(take.sum()),int(tv.sum()),int((prob<=.2).sum()))==
              tuple(int(old[k]) for k in ("assigned","tv","rare")),key)
        obs = score_original(g.raw[:,take],expected,prob,g.cm[take]<MID,tv)
        earlier = [r for r in archival if r["reference"]==key and r["part"]=="best"]
        check(len(earlier)==39,"Prior comparisons")
        for r in earlier:
            i = g.ids.index(r["id"])
            check(all(abs(float(r[k])-v[i])<=5.01e-8 for k,v in obs.items()),r["id"])
        summary = dict(reference=key,assigned=int(take.sum()),tv=int(tv.sum()),
                       rare=int((prob<=.2).sum()),reference_n=len(ref),repeated=len(earlier))
        for j,name in enumerate(g.ids):
            if name.split(".")[0] in PAIR:
                continue
            values = {k:(int(v[j]) if k.endswith("sites") or k=="match" else round(float(v[j]),7))
                      for k,v in obs.items()}
            records.append(dict(reference=key,id=name,in_reference=int(name in ref),**values))
        # The array-specific diagnostic uses the reconstructed unambiguous reference coordinates.
        pairs = np.flatnonzero(take[d.y])
        check(len(pairs)==len(expected),"Original predictions represented on the reference grid")
        x,y = d.x[pairs],d.y[pairs]
        want = original[y]^(g.first[y]==d.ref[x])
        for tag in ("AA","BB"):
            z = d.arrays[tag][:,x]
            valid = z<3
            agree = valid & ((z==1)|(z==2*want))
            n = valid.sum(1)
            summary[tag+"_max"] = int(n.max())
            for j,name in enumerate(modern[tag][2]):
                records.append(dict(reference=key,id=name,in_reference=0,sites=int(n[j]),
                    match=int(agree[j].sum()),tv_sites=int(valid[j,d.tv[x]].sum()),
                    left_sites=int(valid[j,d.cm[x]<MID].sum()),right_sites=int(valid[j,d.cm[x]>=MID].sum()),
                    ll="NA",left="NA",right="NA",tv="NA"))
        print("Previous measurements",summary,flush=True)
        checks.append(summary)
    save(dest/"original.tsv",records)
    save(dest/"recovery.tsv",checks)
