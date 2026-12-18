"""Offline checks from the tracked roster, block totals and calibration moments."""
import os
for variable in ("OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","OMP_NUM_THREADS"):
    os.environ[variable] = "1"
from collections import Counter
from math import isclose
import numpy as np
from scipy.optimize import minimize
from assess import recovery,judge
from center import blocks
from model import HERE,PREV,NAMES,LABELS,read,load,digest,evaluate


def check(row,ref):
    assert row.keys()==ref.keys()
    for key,value in ref.items():
        if row[key]!=str(value):
            assert isclose(float(row[key]),float(value),rel_tol=1e-8,abs_tol=1e-11),(key,row[key],value)


def inputs():
    old = {x["source"]:x for x in read(PREV/"outputs/inputs.tsv")}
    assert len(load("inputs"))==8
    for x in load("inputs"):
        p = HERE.parent / x["source"]
        if "/outputs/" in x["source"]:
            assert digest(p)==x["sha256"] and p.stat().st_size==int(x["size_bytes"])
        else:
            assert old[p.name]["sha256"]==x["sha256"] and old[p.name]["size_bytes"]==x["size_bytes"]
    earlier = {x["id"]:x for x in read(PREV/"outputs/aadr.tsv")}
    counts = Counter()
    for r in load("roster"):
        include = r.pop("selected")=="True"
        assert r==earlier[r["id"]]
        assert include==(r["person"] not in ("PCA0405","SHK001","SHE008","SHE009","DA128","DA94"))
        if include:
            counts[r["group"]]+=1
    assert [counts[k] for k in ["Poland","Ivanovo","Jinan","Erfurt_EU","Erfurt_ME","paired_SG"]]==[29,5,12,11,12,3]
    for group in ("Jinan","Ivanovo"):
        a,b = [set(r["people"].split(",")) for r in load("split") if r["group"]==group]
        assert not a&b and len(a|b)==counts[group]


def predictions():
    fits = load("fits")
    tests = load("contrasts")
    assert len(fits)==114 and len(tests)==len(fits)*16 and len(load("paired"))==38
    for r in fits:
        assert abs(sum(float(r[k]) for k in ("polish","core","extra"))-1)<1e-9
        assert min(float(r[k]) for k in ("polish","core","extra"))>=-1.e-10
        v = [x for x in tests if all(r[k]==x[k] for k in ("variant","mode","model","train"))]
        assert [x["contrast"] for x in v]==LABELS
        diff = np.array([float(x["observed"])-float(x["predicted"]) for x in v])
        z = diff / [float(x["se"]) for x in v]
        np.testing.assert_allclose(z,[float(x["z"]) for x in v],rtol=1e-8,atol=1e-10)
        assert (max(abs(z[5:]))<3 and int(r["sites"])>=20000)==(r["passes"]=="True")
        assert isclose(np.linalg.norm(diff[9:])/np.sqrt(7),float(r["error"]),rel_tol=1e-9)
    for mode in ("all","tv"):
        n,b,c = blocks(mode)
        assert n.sum()=={"all":731306,"tv":134535}[mode]
        y,p,h,j = b.sum(axis=0)/n.sum()
        for t in (5,6):
            def subset(name):
                return [r for r in load(name) if r["mode"]==mode and r["variant"]=="main" and int(r["train"])==t]
            a,d,e,f = evaluate(n,b,c,dict(variant="main",mode=mode),t,t==6)
            for records,values in [(subset("fits"),a),(subset("contrasts"),d),(subset("paired"),[e])]:
                for r,out in zip(records,values,strict=True):
                    check(r,out)
            # Independently solve the constrained fit using SLSQP.
            for donor,row in zip([h,j],a[1:]):
                design = 1000*np.stack([p[:t],donor[:t]],axis=1)
                fit = minimize(lambda w: np.sum((design@w-1000*y[:t])**2),[.25,.05],
                               bounds=[(0,1)]*2,constraints={"type":"ineq","fun":lambda w:1-sum(w)},
                               method="SLSQP",tol=1e-12)
                assert fit.success
                np.testing.assert_allclose(fit.x,[row["polish"],row["extra"]],atol=2e-5)
            if t==6:
                for x,r in zip([q for q in load("profile") if q["mode"]==mode],f,strict=True):
                    check(x,r)
            center, = [r for r in load("centered") if r["mode"]==mode and int(r["train"])==t]
            for key,v in zip(("europe","extra"),a[1:]):
                offset = float(center[key+"_offset"])
                err = float(center[key+"_error"])
                assert isclose(v["error"]**2,offset**2+err**2,rel_tol=1e-9)
                assert isclose(offset**2/v["error"]**2,float(center[key+"_fraction"]),rel_tol=1e-9)
            assert isclose(float(center["difference"]),float(center["z"])*float(center["se"]),rel_tol=1e-9)
    ok = Counter(float(x["jinan"]) for x in load("profile") if x["passes"]=="True")
    assert {k for k,v in ok.items() if v==2}=={i/400 for i in range(13)}


def calibrate():
    trials = list(recovery())
    assert len(trials)==14
    for r,v in zip(load("recovery"),trials,strict=True):
        assert v["choose_europe"]+v["choose_extra"]+v["tied"]==10000
        check(r,v)
    for r,v in zip(load("decisions"),judge(trials),strict=True):
        check(r,v)
        assert v["residuals"] and not any(v[k] for k in ["paired","prefer","distinguishable","sensitivity","chromosomes"])
    for suffix in ["pdf","png"]:
        assert (HERE/"figures"/("routes."+suffix)).stat().st_size>5000


if __name__=="__main__":
    inputs()
    predictions()
    calibrate()
    print("Verified sources, 114 fits, primary block refits, 66 fixed weights, 140,000 simulations and decisions.")
