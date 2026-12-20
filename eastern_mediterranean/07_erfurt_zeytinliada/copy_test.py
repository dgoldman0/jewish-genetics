"""Compare the held-out Zeytinliada alleles to a fixed two-person Erfurt reconstruction."""
import argparse
from pathlib import Path
from types import SimpleNamespace

import numpy as np

from prepare import ALL, CODES, INNER, OUT, WORK, PRIOR, check, rows, save, sha
from fixed import counts, load


def panels():
    family = {r["id"]:r["family"] for r in rows(PRIOR/"families.tsv")}
    ban = {family[k] for k in CODES}
    people = {r["id"]:r for r in rows(PRIOR/"history.tsv")}
    def panel(kind):
        ids = [r["id"] for r in rows(PRIOR/"east_short_references.tsv")
               if r["region"]=="Anatolia" and r["kind"]==kind and r["family"] not in ban]
        check(len({family[i] for i in ids})==len(ids) and
              all(people[i]["exclude"]=="none" and people[i]["release"].lower()=="pass" for i in ids),kind)
        return ids
    ref,peers = panel("mixed"),panel("regional")
    check(len(ban)==3 and (len(ref),len(peers))==(43,44),"Families")
    return family,ref,peers


def evaluate(t, valid, hit, q0, use, key, person, source, refs):
    q1 = (.99+q0)/2
    miss = np.log((1-q1)/(1-q0))
    slope = np.log(q1/q0)-miss
    quarter = np.searchsorted(np.linspace(*INNER,5)[1:-1],t.cm,side="right")
    keep = valid & use
    n = np.bincount(quarter[keep],minlength=4)
    covered = int(keep.sum()>=200 and (keep&t.tv).sum()>=40 and n.min()>=20)
    r = dict(template=key,id=person,source=source,refs=refs,covered=covered,
             **{"q"+str(i+1):v for i,v in enumerate(n)})
    for side,area in (("all",keep),("left",keep&(quarter<2)),("right",keep&(quarter>=2))):
        for category,sub in (("",area),("_ts",area&~t.tv),("_tv",area&t.tv)):
            prefix = side+category+"_"
            ll = (miss+slope*hit)[sub].sum()
            base = (miss+slope*q0)[sub].sum()
            delta = (slope*(q1-q0))[sub].sum()
            for k,v in (("sites",int(sub.sum())),("match",hit[sub].sum()),("ll",ll),("base",base),
                        ("delta",delta),("scaled",(ll-base)/delta if delta>0 else None)):
                r[prefix+k] = "NA" if v is None else round(float(v),9) if k!="sites" else v
    return r


def run(old,dest,archive_only):
    family,ref,peers = panels()
    check(sha(WORK/"template.npz")==rows(dest/"template.tsv")[0]["sha256"],"Allele digest")
    with np.load(WORK/"template.npz") as z:
        t = SimpleNamespace(**dict(z))
    p = counts.mapping()
    loc = p.take[t.index]
    check(np.array_equal(p.bp[loc],t.bp) and np.array_equal(p.tv[loc],t.tv),"Marker alignment")
    one = counts.archive_calls(old)[1]
    calls = {i:one(i)[t.index] for i in set(CODES).union(ref,peers)}
    masks = {"joint":np.ones(len(loc),bool)}
    masks["man_called"] = calls[CODES[0]]<2
    masks["man_missing"] = ~masks["man_called"]
    raw = {}
    if not archive_only:
        for k,person in zip(CODES,ALL,strict=True):
            x = counts.stats.profile(load(person)[loc],np.zeros(len(loc),bool))
            a = np.where(t.first,x.a,x.b)
            raw[k] = (x.depth>0,a/np.maximum(1,x.depth),x.depth,x.other)
        # Count a trainer only where its imputed homozygote fixed the allele.
        support, conflict = [], []
        details = []
        for j,k in enumerate((CODES[0],CODES[2])):
            _,rate,n,other = raw[k]
            use = t.homo[:,j] & (n>0) & (other==0)
            support.append(use & (rate==1))
            conflict.append(use & (rate==0))
            for minimum in (1,2,3,6):
                ok = use & (n>=minimum)
                details.append(dict(id=k,min_depth=minimum,sites=int(ok.sum()),
                                    agrees=int((ok&(rate==1)).sum()),opposite=int((ok&(rate==0)).sum()),
                                    mixed=int((ok&(rate>0)&(rate<1)).sum())))
        save(dest/"training_reads.tsv",details)
        masks["observed"] = (support[0]|support[1]) & ~(conflict[0]|conflict[1])
        masks["both_observed"] = support[0] & support[1]
        masks["missing_observed"] = masks["man_missing"] & masks["observed"]
    result = []
    for k in [*CODES,*peers]:
        pool = [i for i in ref if family[i]!=family[k]]
        data = np.array([calls[i] for i in pool])
        q0 = .01+.98*((data==t.first).sum(0)+10*t.freq)/((data<2).sum(0)+10)
        for key,mask in masks.items():
            def test(source,valid,hit):
                result.append(evaluate(t,valid,hit,q0,mask,key,k,source,len(pool)))
            test("archive",calls[k]<2,calls[k]==t.first)
            if k in raw:
                test("reads",*raw[k][:2])
    save(dest/"copy_scores.tsv",result)
    rank = []
    for key in masks:
        eligible = [v for v in result if v["template"]==key and v["id"] in peers and v["covered"]]
        for r in result:
            if r["template"]!=key or r["id"]!=CODES[1]:
                continue
            for part in ("all","all_ts","all_tv","left","right","left_tv","right_tv"):
                score = r[part+"_scaled"]
                higher = sum(p[part+"_scaled"]>=score for p in eligible) if score!="NA" else None
                rank.append(dict(template=key,source=r["source"],part=part,covered=r["covered"],
                                 sites=r[part+"_sites"],ll=r[part+"_ll"],scaled=score,eligible=len(eligible),
                                 rank=higher+1 if higher is not None and eligible and r["covered"] else "NA"))
    save(dest/"copy_rank.tsv",rank)
    for r in rank[:7]:
        print(*r.values())


if __name__=="__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("historical",type=Path)
    ap.add_argument("--out",type=Path,default=OUT)
    ap.add_argument("--archive-only",action="store_true")
    args = ap.parse_args()
    run(args.historical,args.out,args.archive_only)
