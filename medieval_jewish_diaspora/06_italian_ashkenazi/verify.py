"""Verify the public comparison from compact tables, without a genotype archive or network."""
import os
for env in ("OMP_NUM_THREADS","MKL_NUM_THREADS","OPENBLAS_NUM_THREADS"):
    os.environ[env] = "1"
from collections import Counter
from math import isclose, comb
import numpy as np
from common import OLD,BASE,HERE,PANELS,ASH,CONTROL,LENGTHS,people,read,rows,sha,prior
from summary import table,describe,permutations,technical,calibration,sensitivity
from histories import simulate,decisions
from counts import predictions,leverage
from overlap import overlaps


def compare(name,values):
    for r,v in zip(rows(name),values,strict=True):
        assert v.keys()==r.keys()
        for k,x in v.items():
            if str(x)!=r[k]:
                assert isclose(float(x),float(r[k]),rel_tol=1e-10,abs_tol=1e-11),(name,k,x,r[k])


def sources():
    manifest = rows("inputs")
    assert len(manifest)==len({x["source"] for x in manifest})==25
    compare("inputs",rows("search_inputs")+rows("reference_inputs")+prior())
    before = {r["source"]:r for r in read(OLD/"outputs/inputs.tsv")}
    for r in manifest:
        assert len(bytes.fromhex(r["sha256"]))==32 and int(r["size_bytes"])>0
        key = r["source"]
        if "/" in key and "/work/" not in key:
            path = BASE/key
            assert sha(path)==r["sha256"] and path.stat().st_size==int(r["size_bytes"])
        if key in before:
            assert r==before[key]
    assert [sum(v[0]==k for v in people().values()) for k in PANELS+(ASH,)+CONTROL]==[10,15,10,18,19,24]
    maps = rows("map")
    assert [int(x["chrom"]) for x in maps]==list(range(1,23))
    assert sum(int(x["discovery"]) for x in maps)==94891
    assert sum(int(x["check"]) for x in maps)==97897
    ref = rows("reference")
    assert {int(x["chrom"]) for x in ref}=={1,6,12,22}
    for r in ref:
        m = maps[int(r["chrom"])-1]
        assert all(r[k]==m[k] for k in ("discovery","check"))
        assert int(r["usable"])==int(r["discovery"]) and int(r["check_usable"])>.95*int(r["check"])


def observed():
    roster = people()
    hits = rows("segments")
    assert len(hits)==342
    for r in hits:
        assert 1<=int(r["chrom"])<=22 and int(r["end_bp"])>int(r["start_bp"])
        assert float(r["cm"])>=8
        assert roster[int(r["left"])][0]==r["panel"] and roster[int(r["right"])]==(ASH,r["side"])
        assert (r["passes"]=="True")== (int(r["unused"])>=75 and 100*int(r["opposite"])<=int(r["unused"]))
    a,b = list(table()),list(table("regularized"))
    compare("pairs",a+b)
    compare("totals",list(describe(a))+list(describe(b)))
    for z in (a,b):
        assert len(z)==len({(r["left"],r["right"]) for r in z})==1557
        assert sum(r["panel"] in PANELS for r in z)==630
        assert sum(r["panel"] in CONTROL for r in z)==774
        assert sum(r["panel"]==ASH for r in z)==153
        assert sum(r["n8"] for r in z)==sum(r["method"]==z[0]["method"] and r["passes"]=="True" for r in hits)
    for k,total,n,t,mlen in zip(PANELS+(ASH,),[180,270,180,153],[56,3,18,99],
                               [6,0,4,16],[552.695,27.045,188.111,1009.335]):
        x = [r for r in a if r["panel"]==k]
        assert len(x)==total and sum(r["n8"] for r in x)==n and sum(r["n12"] for r in x)==t
        assert isclose(sum(r["cm"] for r in x),mlen)
    compare("sensitivity",sensitivity(a))
    compare("tests",permutations(a))
    for r in rows("tests"):
        assert isclose((int(r["ge"])+1)/(int(r["valid"])+1),float(r["p"]))
    compare("overlap",overlaps())
    compare("leverage",leverage())
    assert all(float(x["Italy_mean"])>float(x["Turkey_mean"])>float(x["Morocco_mean"]) for x in rows("leverage"))
    assert [int(r["segments"]) for r in rows("overlap") if r["excluded"]=="both"]==[38,3,16]
    assert len({(r["panel"],r["width"],r["trial"]) for r in rows("shuffles")})==594
    compare("continuity",technical(a))
    compare("capture",calibration())
    assert len(rows("calibration"))==88
    for r in rows("capture"):
        a,b,c,d,e = [int(r[k]) for k in ("trials","n8","n12","n16","n20")]
        assert 1000==a>=b>=c>=d>=e>=0


def scenarios():
    sims = list(simulate())
    assert len(sims)==180
    compare("scenarios",sims)
    compare("decisions",[decisions(sims)])
    assert not decisions(sims)["support_later"] and not decisions(sims)["power_at_15pct_20_gen"]
    compare("absolute",predictions())
    for r in sims:
        p = r["expected_tail"]
        # Direct binomial sum independent of the survival function in histories.py.
        def tail(k):
            return sum(comb(56,j)*p**j*(1-p)**(56-j) for j in range(k,57))
        assert isclose(tail(6),r["exact_observed_or_more"],abs_tol=1e-10)
        assert isclose(tail(r["cutoff"]),r["exact_power"],abs_tol=1e-10)
        assert abs(r["power"]-r["exact_power"])<.025
        if not r["entry"]:
            assert tail(r["cutoff"])<=.05<tail(r["cutoff"]-1)
    # Sum over individual chromosomes and ages using the unbinned reference model.
    chrom = [float(r["cm"])/100 for r in rows("map")]
    for r in rows("absolute")[:180:10]:
        q = 1/(2*int(r["ancestral"]))
        for limit in (8,12):
            v = sum((1-q)**j*q*np.exp(-2*(j+int(r["split"]))*limit/100)*
                    sum(1+2*(j+int(r["split"]))*(c-limit/100) for c in chrom if c>=limit/100)
                    for j in range(400))
            assert isclose(v*720,float(r["italy_ideal"+str(limit)]),rel_tol=1e-9)


if __name__=="__main__":
    sources()
    observed()
    scenarios()
    for suffix in ("pdf","png"):
        assert (HERE/"figures"/("sharing."+suffix)).stat().st_size>5000
    print("Verified 630 primary pairs, 774 regional controls, 153 Ashkenazi pairs, 594 shuffles,")
    print("11,000 insertions and matched backgrounds, 180 simulated histories and 288 count predictions.")
