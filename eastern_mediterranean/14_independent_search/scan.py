"""Search the 21 autosomes outside the source signal on the public compute host."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import multiprocessing as mp
from pathlib import Path
import tempfile
import time

import numpy as np
from cohort import (STARTS, HVAR, CHECKS, registry, validate, require,
                    pools, inputs, holds, saved, save)
import discovery
from measure import Panel, calibrate, per_chromosome, ratios, drops
from ranking import rank_lists, matches, summarize

CLOCK = time.monotonic()


def at(*args):
    print(round(time.monotonic()-CLOCK,2), *args, flush=True)


def omit(panel):
    # In addition to excluding the slice, set calls missing for the allele and
    # inside/outside diagnostics which iterate over the complete grid.
    panel.slices = [s for s in panel.slices if s[0]!=18]
    panel.g[:,panel.ch==18] = 3
    require(len(panel.slices)==21 and (panel.g[:,panel.ch==18]==3).all(),"mask")


class Batch:
    def __init__(self, reg, panel, starts, cal):
        self.cal = cal
        self.reg = reg
        self.ch = np.array([c for c,_,_ in panel.slices])
        self.starts = sorted(starts)
        self.others = list(reg.people)
        self.left = {k:j for j,k in enumerate(self.starts)}
        self.right = {k:j for j,k in enumerate(self.others)}
        self.aa = np.array([reg.index[k] for k in self.starts])
        self.bb = np.array([reg.index[k] for k in self.others])
        self.data = per_chromosome(panel,self.aa,self.bb)
        self.whole = ratios(self.data.sum(0),cal,self.aa[:,None],self.bb)
        self.parts = {tag:ratios(self.data[self.ch%2==q].sum(0),cal,self.aa[:,None],self.bb)
                      for q,tag in enumerate(("even","odd"))}

    def ok(self,a,b):
        return self.whole["ok"][self.left[a],self.right[b]]

    def scores(self,a,b):
        ix = self.left[a],self.right[b]
        return {k:float(x[z][ix]) for k,x,z in (
            ("all",self.whole,"all_z"),("tv",self.whole,"tv_z"),
            ("odd",self.parts["odd"],"all_z"),("even",self.parts["even"],"all_z"))}

    def subset(self,pairs):
        i,j = np.array([(self.left[a],self.right[b]) for a,b in pairs]).T
        s = {k:v[i,j] for k,v in self.whole.items()}
        s["drop"] = drops(self.data[:,:,:,i,j])
        return s

    def without(self,a,b,c):
        i,j = self.left[a],self.right[b]
        stat = self.data[self.ch!=c,:,:,i,j].sum(0)
        s = ratios(stat,self.cal,self.aa[i],self.bb[j])
        return {k:round(float(s[k]),8) for k in ("all_z","tv_z","all_n","tv_n")}

    def check(self,panel,reg,out):
        tests = []
        for a,b in [reg.pairs[n] for n in np.linspace(0,len(reg.pairs)-1,24,dtype=int)]+CHECKS:
            i,j = self.left[a],self.right[b]
            x,y = panel.g[self.aa[i]],panel.g[self.bb[j]]
            ok = (x!=3)&(y!=3)&(panel.ch!=18)
            for half in ("odd","even","both"):
                which = np.ones(len(self.ch),bool) if half=="both" else self.ch%2==int(half=="odd")
                good = ok if half=="both" else ok & (panel.ch%2==int(half=="odd"))
                for tv,m in enumerate([good,good & panel.tv]):
                    u,v = .5*x[m],.5*y[m]
                    direct = (m.sum(),panel.h[m].sum(dtype="d"),(u+v-2*u*v).sum())
                    fast = self.data[which,tv,:,i,j].sum(0)
                    require(np.allclose(direct,fast,rtol=.00001,atol=.0001),(a,b,half,tv))
                    tests.append(dict(start=a,other=b,part=half,tv=tv,n=direct[0],mismatch=direct[2],
                                      expected=round(direct[1],6),fast=round(fast[1],6)))
        save(out,"arithmetic",tests)


def replicates(panel,reg,cal,out):
    rows = []
    for control in reg.tech:
        a,b = control["iid1"],control["iid2"]
        i,j = reg.index[a],reg.index[b]
        stat = per_chromosome(panel,np.array([i]),np.array([j])).sum(0)[:,:,0,0]
        s = ratios(stat,cal,i,j)
        require(max(s["all_r"],s["tv_r"]) < .62,a)
        rows.append(dict(first=a,second=b,**{k:round(float(s[k]),7)
                          for k in ("all_n","tv_n","all_r","tv_r")}))
    save(out,"duplicates",rows)


def longest(tracts):
    return max(((round(min(x["end_cm"],y["end_cm"])-max(x["start_cm"],y["start_cm"]),4),
                 int(x["chrom"])) for x in tracts if x["mode"]=="all" for y in tracts
                if y["mode"]=="tv" and x["chrom"]==y["chrom"]),default=(0,0))


def segment_tests(reg,panel,files,batch,common,out,positive):
    import stage4a_roman_mediterranean_screen as model
    require(files["model"].resolve()==Path(model.__file__).resolve(),"segment code")
    count = len(reg.pairs)
    meta = discovery.metadata(reg)
    scores = batch.subset(reg.pairs)
    chosen,mandatory = discovery.select(reg,meta,scores,scores)
    run = set(chosen) | mandatory
    initial = set(reg.starts)
    flags = holds(reg)
    if positive:
        reg.pairs.extend(CHECKS)
        meta.extend(discovery.metadata(reg)[count:])
        scores = batch.subset(reg.pairs)
        for m in meta[count:]:
            m.update(trigger="none",control="Hvar")
    inventory = []
    for i,(a,b) in enumerate(reg.pairs):
        force = []
        if b in initial:
            force.append("internal")
        if (a,b) in common:
            force.append("convergence")
        if i>=count:
            force.append("Hvar")
        if force and scores["ok"][i]:
            run.add(i)
        r = meta[i]
        inventory.append(dict(start=a,other=b,available=int(scores["ok"][i]),hold=flags[b],
                              annotated=r["annotated"],trigger=r["trigger"],audit=r["control"],
                              forced=",".join(force) or "none",tested=int(i in run),
                              **{k:int(scores[k][i]) for k in ("all_n","tv_n")},
                              **{k:round(float(scores[k][i]),8) for k in ("all_z","tv_z","all_r","tv_r","drop")}))
    save(out,"screen",inventory)
    at("Segment tests",len(run))
    audits,segments,leave = [],[],[]
    with tempfile.TemporaryDirectory(dir=out.parent) as temp:
        model.WORK = Path(temp)
        lib = model.compile_hmm()
        discovery.CONTEXT = panel,reg,meta,scores,scores,model,lib
        jobs = [(i,"full") for i in sorted(run)]
        with ProcessPoolExecutor(4,mp_context=mp.get_context("fork")) as pool:
            for n,(i,r,tracts) in enumerate(pool.map(discovery.fit,jobs,chunksize=4),1):
                a,b = reg.pairs[i]
                r.update(panel="no18",omitted="18")
                audits.append(r)
                for seg in tracts:
                    require(int(seg["chrom"])!=18,seg)
                    seg.update(panel="no18")
                    segments.append(seg)
                if r["support"]=="segment":
                    size,c = longest(tracts)
                    drop = batch.without(a,b,c)
                    leave.append(dict(start=a,other=b,chrom=c,overlap=max(0,size),**drop))
                if n%500==0:
                    at("Processed",n)
        discovery.CONTEXT = None
    save(out,"audits",audits,None if audits else ["start","other","support"])
    save(out,"segments",segments,None if segments else ["start","other","chrom","mode"])
    save(out,"leave",leave,"start other chrom overlap all_z tv_z all_n tv_n".split())
    at("Complete",len(audits),"fits",len(leave),"segment pairs")


def run(cache,out,starts):
    validate()
    out.mkdir(parents=True,exist_ok=False)
    first = tuple(starts)==STARTS
    reg = registry(starts)
    tables,files = inputs(cache,dated=True)
    at("Verified",len(reg.pairs),"dated comparisons")
    panel = Panel(reg,tables,files)
    omit(panel)
    at("Chromosome 18 excluded")
    cal = calibrate(panel,reg,files,out)
    rows = saved("calibration",out)
    for row in rows:
        row["sites"] = int(((panel.ch!=18) & (panel.tv if row["markers"]=="tv" else True)).sum())
    save(out,"calibration",rows)
    replicates(panel,reg,cal,out)
    group = pools(reg,out) if first else {}
    seeds = set(starts) | {x for v in group.values() for x in v} | {HVAR[0]}
    batch = Batch(reg,panel,seeds,cal)
    batch.check(panel,reg,out)
    at("Finished genome-wide scores")
    common = set()
    if first:
        rosters,leaders = rank_lists(reg,group,batch.ok,batch.scores,out)
        common = {(a,b) for _,b,people in matches(rosters,leaders) for a in people}
        summarize(group,reg.people,out,out)
    segment_tests(reg,panel,files,batch,common,out,first)
    if first:
        # Keep the registered search fixed. At the early limit take a subset
        # of the original rows. At the late limit score the additional rows.
        venus = registry(["VEN015.AG"])
        venus.pairs = [("VEN015.AG", b) for b,t in venus.people.items()
                       if 700 < float(t["mean_ce"]) <= 775]
        require(len(venus.pairs)==984,"additional layer comparisons")
        (out/"late").mkdir()
        segment_tests(venus,panel,files,batch,set(),out/"late",False)
        del batch
        import affinity
        affinity.run(panel,cal,out/"alternative",files,segment_tests,Batch)


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cache",type=Path)
    parser.add_argument("out",type=Path)
    parser.add_argument("--start",action="append")
    args = parser.parse_args()
    run(args.cache,args.out,args.start or STARTS)
