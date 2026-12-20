"""Screen all eligible records at the fixed Marmara locus and keep the three earlier entries in view."""
from types import SimpleNamespace as NS
import numpy as np

from alignment import genotypes
from predictions import original, fixed
from materials import PAIR, LO, MID, HI, check, save, source, overlap, rows
from model import group, score_rows, posterior
from calibrate import evaluate
import entries
import supplement
import network
from decisions import report


def template(d,dest):
    use = d.use
    h = NS(bp=d.bp[use],cm=d.cm[use],tv=d.tv[use],panel=d.panel[use],freq=d.af[use],
           world=d.global_af[use],phase=d.gt[:,:,use],haps=d.haps[:,use],tight=d.tight[use],
           reads=d.reads[:,use],post={},sure=[])
    audit = []
    for j,arm in enumerate(("primary","strict")):
        counts = h.reads[:,:,j,:]
        # fixed returns the dosage of the first column. Here it needs to be ALT.
        pred = fixed(*counts[:,:,[1,0,2]])
        h.sure.append(pred)
        h.post[arm] = posterior(counts[:,:,0],counts[:,:,1],h.freq)
        valid = h.tight if j else np.ones(len(h.bp),bool)
        sure = valid&(pred>=0)
        check(np.all(h.post[arm][sure & (pred==0)]<.5) and
              np.all(h.post[arm][sure & (pred==1)]>.5),"Prediction direction")
        audit.append(dict(arm=arm,n=int(valid.sum()),left=int((valid&(h.cm<MID)).sum()),
                          tv=int((valid&h.tv).sum()),outside=int((valid&~h.panel).sum()),
                          fixed=int(sure.sum()),fixed_tv=int((sure&h.tv).sum()),
                          fixed_outside=int((sure&~h.panel).sum())))
    h.post["global"] = posterior(h.reads[:,:,0,0],h.reads[:,:,0,1],h.world)
    save(dest/"template.tsv",audit)
    print("Conditional predictions",audit,flush=True)
    return h


def panels(g,d,h,people,modern,dest):
    def make(k,names,calls,include,clear,reviews):
        return group(k,names,calls,include,clear,h.bp,h.cm,h.tv,reviews)
    take = np.array([i for i,r in enumerate(people) if r["master"] not in PAIR])
    who = [people[i] for i in take]
    keep = [r["include"] for r in who]
    clear = [r["clear"] for r in who]
    review = [",".join(x for x in (r["review"] if r["review"]!="none" else "",
                                  "duplicate" if not r["include"] else "",
                                  "date" if r["time"]=="unresolved" else "") if x) or "none" for r in who]
    groups = {"direct":make("direct",[r["id"] for r in who],d.raw[:,d.use][take],keep,clear,review)}
    for k,(_,_,ids) in modern.items():
        groups[k] = make(k,ids,d.arrays[k][:,d.use],[1]*len(ids),[1]*len(ids),["none"]*len(ids))
    records = {p["person"]:p for p in source("network")}
    audit = []
    for i,name in enumerate(d.ids):
        duplicate = name=="I14852.AG"
        if duplicate:
            check("I14852.AG.TW" in d.ids,"Repeat Erfurt assay")
            audit.append(dict(person=name,direct="NA",role="duplicate",eligible=0,review="duplicate",
                              homozygotes="NA",disagreements="NA",tv_sites="NA",tv_disagreements="NA",
                              high_confidence=int((d.imp[i,d.use]<3).sum()),clear=0))
            continue
        p = records[name]
        raw = d.raw[g.ids.index(p["direct"])]
        eligible = (raw<2)&((d.imp[i]==0)|(d.imp[i]==2))
        wrong = eligible&(d.imp[i]!=raw*2)
        check(eligible.sum()>0 and wrong.sum()<.05*eligible.sum(),("Diploid orientation",name))
        check((p["eligible"]=="1")== (float(p["gp99"])>=.65),name)
        audit.append(dict(person=name,direct=p["direct"],role=p["role"],eligible=int(p["eligible"]),
                          review=p["review"],homozygotes=int(eligible.sum()),disagreements=int(wrong.sum()),
                          tv_sites=int((eligible&d.tv).sum()),tv_disagreements=int((wrong&d.tv).sum()),
                          high_confidence=int((d.imp[i,d.use]<3).sum()),
                          clear=int(p["eligible"]=="1" and p["review"]=="none")))
    save(dest/"imputation.tsv",audit)
    check(sum(r["eligible"] for r in audit)==26,"Core network")
    groups["imputed"] = make("imputed",d.ids,d.imp[:,d.use],[r["eligible"] for r in audit],
                             [r["clear"] for r in audit],
                             [r["review"] if r["eligible"] else r["role"] for r in audit])
    return groups


def run(paths,people,modern,dest):
    g,d = genotypes(paths,people,modern,dest)
    original(g,d,modern,dest)
    h = template(d,dest)
    # Check the physical extent against the separate map used by the historical network.
    begin,end = np.ceil(np.interp([LO,HI],g.all_cm,g.all_bp)).astype(int)
    check(h.bp.min()>=begin and h.bp.max()<end,"Interpolated endpoints")
    past = [r for r in source("intervals") if r["chrom"]=="18"]
    check(all(int(r["end_bp"])<begin or int(r["start_bp"])>=end for r in past),"Prior physical overlap")
    audit = []
    for r in overlap(source("entries")):
        cm = (h.cm>=float(r["lo"]))&(h.cm<float(r["hi"]))
        bp = (h.bp>=int(r["start_bp"]))&(h.bp<=int(r["end_bp"]))
        audit.append(dict(seed=r["seed"],start_bp=begin,end_bp_exclusive=end,prior_chr18=len(past),
                          prior_overlaps=0,first=h.bp[cm].min(),last=h.bp[cm].max(),
                          n_cm=int(cm.sum()),n_bp=int(bp.sum()),different=int((cm!=bp).sum())))
    save(dest/"coordinates.tsv",audit)
    groups = panels(g,d,h,people,modern,dest)
    for key,t in groups.items():
        save(dest/(key+".tsv"),score_rows(t,h))
        print(key,"records, adequate",len(t.ids),int((t.ok&t.keep).sum()),flush=True)
    matched = overlap(source("entries"))
    evaluate(groups,h,matched,dest)
    entries.evaluate(groups,h,matched,dest)
    supplement.evaluate(paths,g,d,h,dest)
    report(dest,source("network"),matched)
    archived = network.review(source,dest,rows(dest/"direct.tsv"))
    entries.families(groups,h,archived,dest)
    entries.pending(groups,h,dest)
