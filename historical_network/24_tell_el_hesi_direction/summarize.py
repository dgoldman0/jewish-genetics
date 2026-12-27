"""Apply registered tests to the small result tables. No genotype access needed."""
from collections import defaultdict
from pathlib import Path

from roster import rows, save

OUT = Path(__file__).resolve().parent/"outputs"


def group(name,keys):
    groups = defaultdict(list)
    for r in rows(OUT/(name+".tsv")):
        groups[tuple(r[k] for k in keys.split())].append(r)
    return groups


def number(x,default=-float("inf")):
    return float(x) if x!="NA" else default


def core_pass(records):
    if len(records)!=4:
        raise ValueError("Need both marker classes in each reference")
    return all(number(r["difference"])>0 and (r["markers"]=="ts" or
               (int(r["n"])>=20 and min(number(r["drop"+str(k)]) for k in range(1,5))>0))
               for r in records)


def extensions():
    tests = group("copy_checks","window a b third part")
    tags = {k:v[0] for k,v in group("panel_tags","window a b third part").items()}
    assert set(tags)==set(tests)
    controls = all((number(x["difference"])>0 if key[0]=="positive" else number(x["difference"])<0)
                   for key,items in tests.items() if key[0] in ("positive","opposite") for x in items)
    out = []
    for (win,a,b,c,part),s in tags.items():
        if part!="core" or win in ("positive","opposite"):
            continue
        key = win,a,b,c
        passed = core_pass(tests[key+("core",)])
        for side in ("left","right"):
            t = tags[key+(side,)]
            flank = core_pass(tests[key+(side,)])
            consistent = s["best"]!="tie" and s["best"]==t["best"]
            rare = number(s["compatible_tv"])>=1 and number(t["compatible_tv"])>=1
            ok = passed and flank and consistent and rare
            out.append(dict(window=win,a=a,b=b,third=c,flank=side,core_pass=int(passed),
                            flank_pass=int(flank),same_best=int(consistent),rare_both=int(rare),
                            raw_and_phase=int(ok),control_ok=int(controls) if c!="-" else "NA",
                            eligible=int(ok and (controls or c=="-"))))
    return out


def pairs(ext):
    tests = group("read_tests","window a b")
    flagged = {r["person"] for r in rows(OUT/"identity.tsv") if r["passes"]=="0"}
    out = []
    for (win,a,b),data in tests.items():
        m = {(s["trim"],s["markers"],s["ref"]):s for s in data}
        assert len(m)==len(data)==8
        def result(panel,markers="all",trim="standard"):
            return m[trim,markers,panel]
        eur,world = result("eur"),result("all")
        tv,tvw = result("eur","tv"),result("all","tv")
        strict = result("eur","all","strict")
        checks = {
            "likelihood":all(number(s["llr"])>0 for s in (eur,world)),
            "tail":all(number(s["p_bg"],1)<.05 for s in (eur,world)),
            "transversions":all(number(s["llr"])>=0 for s in (tv,tvw)),
            "mismatch":number(eur["rand_mm"],1)<number(eur["median_mismatch"]),
            "trim":number(strict["llr"])>0,
            "identity":eur["identity_ok"]=="1"
        }
        passed = all(checks.values())
        clean = not flagged.intersection((a,b))
        e = [r for r in ext if (r["window"],r["a"],r["b"],r["third"])==(win,a,b,"-")]
        assert len(e)==2
        out.append(dict(window=win,a=a,b=b,n=eur["n_sites"],tv_n=tv["n_sites"],
                        eur=eur["llr"],world=world["llr"],p_eur=eur["p_bg"],p_world=world["p_bg"],
                        tv_eur=tv["llr"],tv_world=tvw["llr"],strict_eur=strict["llr"],
                        mismatch=eur["rand_mm"],median=eur["median_mismatch"],rank=eur["rank"],
                        ranked=1+int(eur["n_controls"]),primary_screen=int(passed),
                        identity_all_regions_trims=int(clean),read_support=int(passed and clean),
                        failed_primary=",".join(k for k,v in checks.items() if not v) or "none",
                        panel_core=e[0]["core_pass"],panel_extension=max(r["eligible"] for r in e),
                        direction="undetermined"))
    return out


if __name__=="__main__":
    e = extensions()
    save("extensions",e)
    save("pair_summary",pairs(e))
