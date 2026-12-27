"""Count opposing observed genotypes and differences on existing phased copies."""
import gzip
from collections import Counter
from region import (ROOT, PRIOR,CARRIERS,EDGE_END,END,START,DISPUTED,H,M,STEP,
                    data,orig,read,digest,record,np,out)

LIMITS = [STEP,2*STEP,4*STEP,8*STEP,END-EDGE_END]


def cohorts(d):
    yield "Bray", d["g"], False
    for k, names in (("kg",("1000G","1000G_EUR")),("hg",("HGDP",))):
        for i,name in enumerate(names):
            h = d[k] if i==0 else d[k][d["kg_eur"]]
            x = h.reshape(len(h)//2,2,-1)
            g = np.where((x<2).all(1),x.sum(1),3)
            yield name,g,False
            yield name,h,True


def marker_bounds(bp, mask, side):
    if not mask.any():
        return "."
    return int(bp[mask][-1 if side=="left" else 0])


def main(d):
    bp,proxy = d["bp"], d["proxy"]
    ix = np.searchsorted(bp,DISPUTED)
    right = (bp>EDGE_END)&(bp<=END)&(proxy<2)
    left = (bp<=EDGE_END)&(proxy<2)
    rows,people,edges = [],[],[]
    for label,x,single in cohorts(d):
        unit = "copy" if single else "person"
        mul = 1 if single else 2
        available = x<=mul
        opposite = (x==mul*(1-proxy.astype(int))) & (proxy<2)
        complete = available[:,ix].all(1)
        modern = complete & ~opposite[:,ix].any(1)
        historical = complete & ~(x[:,ix]==mul*proxy[ix]).any(1)
        assert not single or not (modern&historical).any()
        full = (available[:,right].sum(1)>=.95*right.sum()) & ~opposite[:,right].any(1)
        for length in LIMITS:
            sites = right&(bp<=EDGE_END+length)
            n = available[:,sites].sum(1)
            bad = opposite[:,sites].sum(1)
            allowed = n>=.95*sites.sum()
            compatible = allowed & (bad==0)
            for version,ok in (("any",np.ones(len(x),bool)),("M",modern),("H",historical),
                               ("both",modern&historical)):
                use = ok & allowed
                rows.append(dict(panel=label,unit=unit,version=version,length_bp=length,
                                 sites=sites.sum(),total=len(x),six_called=complete.sum(),with_version=ok.sum(),
                                 eligible=use.sum(),compatible=(ok&compatible).sum(),
                                 still_full=(ok&compatible&full).sum(),
                                 best=int(bad[use].min()) if use.any() else "."))
            if length==STEP:
                # A boundary recurrence requires the same two observed bracketing positions.
                bounds = Counter()
                for j in np.flatnonzero(compatible):
                    good = available[j] & (proxy<2)
                    a = marker_bounds(bp,left&opposite[j],"left")
                    b = marker_bounds(bp,good & (bp>(a if a!="." else bp[0]-1)),"right")
                    c = marker_bounds(bp,(bp>EDGE_END)&opposite[j],"right")
                    key = ("both" if modern[j] and historical[j] else "M" if modern[j] else
                           "H" if historical[j] else "other" if complete[j] else "missing")
                    bounds[(key,a,b,c)] += 1
                for (version,a,b,c),nrows in bounds.items():
                    edges.append(dict(panel=label,unit=unit,version=version,last_left_opposition=a,
                                      first_compatible=b,first_right_opposition=c,observations=nrows))
        if label=="Bray":
            for j in range(len(x)):
                called = available[j]&right
                first = marker_bounds(bp,right&opposite[j],"right")
                last = marker_bounds(bp,left&opposite[j],"left")
                people.append(dict(sample=f"B{j:04}",six_complete=int(complete[j]),M=int(modern[j]),
                                   H=int(historical[j]),six_dosages="".join(str(v) for v in x[j,ix]),
                                   right=called.sum(),bad=(opposite[j]&right).sum(),
                                   right_tv=(called&d["tv"]).sum(),
                                   bad_tv=(opposite[j]&right&d["tv"]).sum(),compatible=int(full[j]),
                                   left_last=last,right_first=first))
    out("recurrence",rows)
    out("bray",people)
    out("brackets",edges)
    return people


def phased(d,people):
    """Decode the archived Beagle outputs. Preserve the order of actual and simulated subjects."""
    bp,proxy,g = d["bp"],d["proxy"],d["g"]
    ix = np.searchsorted(bp,DISPUTED)
    right = (bp>EDGE_END)&(bp<=END)&(proxy<2)
    selected = [j for j,r in enumerate(people) if r["compatible"] or j in (168,258,324,430)]
    rows,pins = [],[]
    for panel in ("prior","omit47"):
        led = (read(PRIOR/"outputs/phasing.tsv") if panel=="prior" else
               [r for r in read(CARRIERS/"outputs/refit_runs.tsv") if r["panel"]==panel])
        folder = PRIOR/"work" if panel=="prior" else CARRIERS/"work/omit47"
        omit = [324,418,462]+([47] if panel=="omit47" else [])
        background = np.delete(np.arange(467),omit)
        for r in led:
            if r["chrom"]!="6":
                continue
            side,seed = int(r["side"]),int(r["seed"])
            prefix = folder/f"run_6_{side}_{seed}"
            src = folder/f"chr6_{side}.vcf"
            verify = prefix.with_suffix(".npy")
            assert digest(verify)==r["calls_sha256"] and digest(src)==r["input_sha256"]
            calls = prefix.with_suffix(".vcf.gz")
            for p in (calls,verify,src):
                pins.append(record(p,str(p.relative_to(ROOT)),"GSE23636 and control genotypes, Beagle 5.5"))
            order = [418 if side==0 else 462]+[-1]*orig.REPS+list(background)
            assert len(order)==int(r["subjects"])
            with src.open() as f:
                header = next(s for s in f if s.startswith("#CHROM")).split()[9:]
                inputs = [s.rstrip().split("\t")[9:] for s in f]
            assert len(set(header))==len(order)
            assert len(inputs)==len(bp)
            codes = np.array(["0/0","0/1","1/1","./."])
            assert np.array_equal(np.asarray(inputs)[:,1+orig.REPS:],codes[g[background].T])
            lines = []
            with gzip.open(calls,"rb") as f:
                for line in f:
                    if line.startswith(b"#CHROM"):
                        assert line.decode().split()[9:]==header
                    if line.startswith(b"#"):
                        continue
                    parts = line.rstrip().split(b"\t",9)
                    i = len(lines)
                    assert int(parts[1])==bp[i] and (parts[4]+parts[3]).decode()==d["ab"][i]
                    v = np.frombuffer(parts[9]+b"\t",dtype="u1").reshape(len(order),4)
                    assert (v[:,1]==124).all()
                    lines.append(v[:,[0,2]]-48)
            all_h = np.stack(lines,axis=2)
            assert np.array_equal(all_h[:1+orig.REPS], np.load(verify))
            assert (all_h<2).all()
            indexes = np.flatnonzero(np.array(order)>=0)
            gt = g[np.array(order)[indexes]]
            assert ((gt==3)|(gt==all_h[indexes].sum(1))).all()
            for j in selected:
                if j not in order:
                    continue
                h = all_h[order.index(j)]
                ok = right & (g[j]<3)
                bad = ((h!=proxy)&ok).sum(1)
                for k in (0,1):
                    seq = "".join(d["ab"][i][1-h[k,i]] if g[j,i]<3 else "." for i in ix)
                    voted = "M" if seq==M else "H" if seq==H else "other" if "." not in seq else "missing"
                    rows.append(dict(panel=panel,side=side,seed=seed,sample=f"B{j:04}",copy=k,
                                     best=int(bad[k]==bad.min()),tie=int(bad[0]==bad[1]),sites=ok.sum(),
                                     bad=bad[k],tv_bad=((h[k]!=proxy)&ok&d["tv"]).sum(),
                                     version=voted,sequence=seq,
                                     first_bad=marker_bounds(bp,ok&(h[k]!=proxy),"right")))
    out("phase",rows)
    out("phase_sources",list({r["input"]:r for r in pins}.values()))
    summary = []
    for sample,panel in sorted(set((r["sample"],r["panel"]) for r in rows)):
        scores = [r for r in rows if r["sample"]==sample and r["panel"]==panel and r["best"]]
        summary.append(dict(sample=sample,panel=panel,runs=len({(r["side"],r["seed"]) for r in scores}),
                            tied=sum(r["tie"] for r in scores)//2,best_copies=len(scores),
                            M=sum(r["version"]=="M" for r in scores),
                            H=sum(r["version"]=="H" for r in scores),
                            min_bad=min(r["bad"] for r in scores),max_bad=max(r["bad"] for r in scores),
                            exact_M=sum(r["bad"]==0 and r["version"]=="M" for r in scores),
                            exact_H=sum(r["bad"]==0 and r["version"]=="H" for r in scores)))
    out("phase_summary",summary)


if __name__=="__main__":
    d = data()
    phased(d,main(d))
