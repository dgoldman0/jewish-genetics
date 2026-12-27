"""Repeat the existing Beagle 5.5 workflow after removing selected comparison people."""
import argparse
from common import np, orig, WORK, PREV, digest, previous, inp, out, REGIONS
from extensions import windows, calls
import compare
import phase


def stage(directory,excluded,chip,g,d):
    directory.mkdir(exist_ok=True)
    for name in ("chr6.npz","chr6.map"):
        dest = directory/name
        if not dest.exists():
            dest.symlink_to(PREV/"work"/name)
        assert dest.resolve()==PREV/"work"/name
    ledger = [r for r in previous("phasing") if r["chrom"]=="6"]
    assert digest(directory/"chr6.map")==ledger[0]["map_sha256"]
    background = np.delete(np.arange(len(g)),[418,462,324])
    cols = np.searchsorted(chip["bp"],d["bp"])
    assert np.array_equal(chip["bp"][cols],d["bp"])
    keep = ~np.isin(background,excluded)
    assert (~keep).sum()==len(excluded)
    fixed = 1+orig.REPS
    selected = np.flatnonzero(np.r_[np.ones(fixed,bool),keep])+9
    for side in (0,1):
        source = PREV/"work"/f"chr6_{side}.vcf"
        assert all(digest(source)==r["input_sha256"] for r in ledger if r["side"]==str(side))
        n = 0
        with source.open() as src,(directory/source.name).open("w") as dst:
            for line in src:
                if line.startswith("##"):
                    dst.write(line)
                    continue
                fields = line.rstrip("\n").split("\t")
                assert len(fields)==9+fixed+len(background)
                if line.startswith("#CHROM"):
                    assert fields[9:]==[f"s{i}" for i in range(fixed+len(background))]
                else:
                    assert int(fields[1])==d["bp"][n] and fields[4]+fields[3]==d["ab"][n]
                    codes = np.array(["0/0","0/1","1/1","./."])[g[background,cols[n]]]
                    assert codes.tolist()==fields[9+fixed:]
                    n += 1
                dst.write("\t".join(fields[:9]+[fields[j] for j in selected])+"\n")
        assert n==len(cols)


def direct(g,chip):
    start,stop = REGIONS["full"]
    bp = chip["bp"]
    inside = (bp>=start)&(bp<=stop)
    detail,raw,segments = [],[],[]
    carrier = g[47]
    for j in np.flatnonzero(inside&np.isin(carrier,[1,3])):
        raw.append(dict(bp=bp[j],rsid=chip["rs"][j],bases=chip["ab"][j],
                        status="missing" if carrier[j]==3 else "heterozygous"))
    out("unfixed",raw)
    for label,a,b in [("left",91095653,start-1),("original",start,stop),("right",stop+1,111392672)]:
        use = (bp>=a)&(bp<=b)
        segments.append(dict(region=label,lo=a,hi=b,sites=use.sum(),called=(carrier[use]<3).sum(),
                             heterozygous=(carrier[use]==1).sum(),missing=(carrier[use]==3).sum(),
                             median_heterozygous=np.median((g[:,use]==1).sum(1))))
    out("flanking_calls",segments)
    sample = [int(k[1:]) for k in inp("bray")[2]["ids"].split(",")]+[258,324]
    for tag in ("full","primary","trim250"):
        a,b = REGIONS[tag]
        for j in sorted(sample):
            keep = (bp>=a)&(bp<=b)&np.isin(carrier,[0,2])&(g[j]<3)
            err = keep&(g[j]==2-carrier)
            detail.append(dict(window=tag,sample=f"B{j:04}",called=keep.sum(),conflicts=err.sum(),
                       tv=(chip["trans"]&keep).sum(),tv_conflicts=(chip["trans"]&err).sum(),
                       first=bp[err][0] if err.any() else ".",last=bp[err][-1] if err.any() else "."))
    out("b0047",detail)


def recheck(verify_cached=False):
    cached = inp("refit_runs") if verify_cached else []
    pins = {r["input"]:r["sha256"] for r in previous("inputs")}
    for p in (orig.JAR,orig.SHARED/"phase.py"):
        assert digest(p)==pins[p.name]
    spans = windows()
    _,_,_,_,_,_,d,prior,g,chip = calls(spans,include_chip=True)
    direct(g,chip)
    more = set(int(k[1:]) for k in inp("bray")[2]["ids"].split(","))-{418,462}
    more.add(258)
    memo,orient,controls,details,alleles = [],[],[],[],[]
    for label,excluded in (("prior",[]),("omit47",[47]),("omit_leads",sorted(more))):
        if excluded:
            phase.WORK = WORK/label
            stage(phase.WORK,excluded,chip,g,d)
            runs = []
            for seeds in zip(*orig.SEEDS):
                pair = []
                for side,seed in enumerate(seeds):
                    if verify_cached:
                        previous_job, = [r for r in cached if r["panel"]==label and
                                         int(r["side"])==side and int(r["seed"])==seed]
                        assert previous_job["input_sha256"]==digest(phase.WORK/f"chr6_{side}.vcf")
                        assert previous_job["map_sha256"]==digest(phase.WORK/"chr6.map")
                        assert int(previous_job["subjects"])==615-len(excluded)
                        row = {k:v for k,v in previous_job.items() if k not in ("panel","omitted")}
                    else:
                        row = phase.phase((6,side,seed))
                    row["subjects"] = 615-len(excluded)
                    memo.append(dict(panel=label,omitted=",".join(f"B{i:04}" for i in excluded),**row))
                    p = phase.WORK/f"run_6_{side}_{seed}.npy"
                    assert digest(p)==row["calls_sha256"]
                    pair.append(np.load(p))
                runs.append(pair)
        else:
            runs = prior
        rows,results,proposal = compare.predictions(6,d,runs)
        orient += [dict(panel=label,**r) for r in rows]
        controls += [dict(panel=label,**r) for r in results]
        for r in previous("sequence"):
            tag = "open" if r["conditional_base"]=="." else (
                "disputed" if r["excludes_modern_phase"]!="." else "other")
            i = np.searchsorted(d["bp"],int(r["bp"]))
            pred = "." if proposal[i]<0 else d["ab"][i][1-proposal[i]]
            if tag!="other":
                alleles.append(dict(panel=label,site=tag,bp=r["bp"],rsid=r["rsid"],
                          prior=r["modern_phase"],estimate=pred))
                if label=="prior":
                    assert pred==r["modern_phase"]
        for trial,pair in enumerate(runs,1):
            x = next(r for r in rows if r["sites"]=="original" and r["run"]==trial)
            a,b = map(int,x["choice"])
            left,right = pair[0][0,a],pair[1][0,b]
            ix = np.searchsorted(chip["bp"],d["bp"])
            c = g[47,ix]
            use = d["valid"]&(d["modern"]<3).all(0)&(left==right)&np.isin(c,[0,2])
            adverse = use&(c!=2*left)
            details.append(dict(panel=label,run=trial,unique=x["unique"],called=use.sum(),
                         bad=adverse.sum(),tv=(use&d["trans"]).sum(),bad_tv=(adverse&d["trans"]).sum()))
    out("refit_runs",memo)
    out("refit_choices",orient)
    out("refit_controls",controls)
    out("refit_bases",alleles)
    out("refit_b0047",details)


if __name__=="__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--verify-cached",action="store_true",
                        help="Rebuild both inputs and verify their hashes and Beagle outputs before reuse")
    recheck(parser.parse_args().verify_cached)
