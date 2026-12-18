"""Evaluate the registered judgments and the split-sample recovery experiment."""
import numpy as np
from model import load, save, LABELS, simulations


def recovery():
    for mode in ("all","tv"):
        records = [r for r in load("noise") if r["mode"]==mode]
        assert [r["contrast"] for r in records]==LABELS
        means = np.array([[float(r[k]) for r in records] for k in ("P","H","J","H2","J2")])
        cov = np.array([[float(r[k]) for k in LABELS] for r in records])
        assert np.allclose(cov,cov.T) and np.linalg.eigvalsh(cov).min()>0
        yield from simulations(means,cov,mode,int(records[0]["sites"]))


def judge(trials):
    fits = [r for r in load("fits") if r["variant"]=="main" and r["train"]=="6"]
    paired = [r for r in load("paired") if r["train"]=="6"]
    main = [r for r in paired if r["variant"]=="main"]
    power = [r for r in trials if r["equivalent"]==.03]
    assert len(power)==4 and len(main)==2
    distinguish = all(r["sites"]>=20000 and
                        r["choose_europe" if r["truth"]=="European" else "choose_extra"]>=.8*r["trials"]
                        for r in power)
    for model,sign in [("European",1),("Additional",-1)]:
        fits_both = all(r["passes"]=="True" for r in fits if r["model"]==model)
        better = all(sign*float(r["z"])>=(3 if r["mode"]=="all" else 2) for r in main)
        halves = all(sign*float(r[k])>0 for r in main for k in ("predict_even","predict_odd"))
        checks = all(sign*float(r["difference"])>0 for r in paired)
        yield dict(model=model,residuals=fits_both,paired=better,chromosomes=halves,
                   sensitivity=checks,distinguishable=distinguish,
                   prefer=all((fits_both,better,halves,checks,distinguish)))


if __name__=="__main__":
    trials = list(recovery())
    save("recovery",trials)
    save("decisions",judge(trials))
