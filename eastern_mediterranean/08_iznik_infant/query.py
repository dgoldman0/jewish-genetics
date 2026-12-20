"""Hold the Erfurt allele assignments and regional comparison pool fixed for the infant."""
import argparse
from pathlib import Path
from types import SimpleNamespace

import numpy as np

from prepare import CODES, OUT, PRIOR, WORK, check, rows, save, setup, sha
from study import BABY, WOMAN, MAN, YOUNG, loader

setup()
from copy_test import panels, evaluate, counts


def run(old,previous,dest):
    family,refs,peers = panels()
    check(BABY in peers and BABY in refs,"Previous score pool")
    check(sha(dest/"template.tsv")==sha(PRIOR/"prev_template.tsv") and
          sha(WORK/"template.npz")==rows(dest/"template.tsv")[0]["sha256"],"Erfurt template")
    with np.load(WORK/"template.npz") as z:
        t = SimpleNamespace(**dict(z))
    p = counts.mapping()
    at = p.take[t.index]
    check(np.array_equal(p.bp[at],t.bp) and np.array_equal(p.tv[at],t.tv),"Marker alignment")
    one = counts.archive_calls(old)[1]
    calls = {k:one(k)[t.index] for k in set(CODES).union(peers,refs)}
    load = loader(previous,19)
    raw = {}
    for k in (*CODES,BABY):
        x = counts.stats.profile(load(k.split(".")[0])[at],np.zeros(len(at),bool))
        raw[k] = (x.depth>0,np.where(t.first,x.a,x.b)/np.maximum(1,x.depth),x.other)
    support,oppose = [],[]
    for j,k in enumerate((MAN,YOUNG)):
        covered,match,other = raw[k]
        good = covered & t.homo[:,j] & (other==0)
        support.append(good & (match==1))
        oppose.append(good & (match==0))
    observed = (support[0]|support[1]) & ~(oppose[0]|oppose[1])
    missing = calls[MAN]==2
    masks = dict(joint=np.ones(len(at),bool),man_called=~missing,man_missing=missing,
                 observed=observed,both_observed=support[0]&support[1],missing_observed=missing&observed)
    prior = {(r["template"],r["id"],r["source"]):r for r in rows(PRIOR/"prev_copy_scores.tsv")}
    scores = []
    for k in (*CODES,*peers):
        pool = [i for i in refs if family[i]!=family[k]]
        data = np.array([calls[i] for i in pool])
        q0 = .01+.98*((data==t.first).sum(0)+10*t.freq)/((data<2).sum(0)+10)
        for tag,mask in masks.items():
            def test(source,valid,hit):
                r = evaluate(t,valid,hit,q0,mask,tag,k,source,len(pool))
                if (tag,k,source) in prior:
                    check(all(str(v)==prior[tag,k,source][key] for key,v in r.items()),(k,tag,source))
                scores.append(r)
            test("archive",calls[k]<2,calls[k]==t.first)
            if k in raw:
                test("reads",*raw[k][:2])
    check(len(scores)==len(prior)+6,"Expected six additional rows")
    save(dest/"scores.tsv",(r for r in scores if r["id"]==BABY))
    compare = (set(peers)|{WOMAN})-{BABY}
    ranks = []
    for r in scores:
        if r["id"]!=BABY:
            continue
        eligible = [s for s in scores if s["template"]==r["template"] and s["source"]=="archive"
                    and s["id"] in compare and s["covered"]]
        for part in ("all","all_ts","all_tv","left","right","left_tv","right_tv"):
            score = r[part+"_scaled"]
            rank = "NA"
            if score!="NA" and r["covered"] and eligible:
                rank = 1+sum(s[part+"_scaled"]>=score for s in eligible)
            ranks.append(dict(template=r["template"],source=r["source"],part=part,sites=r[part+"_sites"],
                              ll=r[part+"_ll"],scaled=score,covered=r["covered"],eligible=len(eligible),rank=rank))
    save(dest/"ranks.tsv",ranks)
    for r in ranks:
        if r["template"]=="joint":
            print(*r.values())


if __name__=="__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("historical",type=Path)
    ap.add_argument("previous",type=Path)
    ap.add_argument("--out",type=Path,default=OUT)
    args = ap.parse_args()
    run(args.historical,args.previous,args.out)
