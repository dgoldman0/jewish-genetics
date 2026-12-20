"""Build the four-pair comparison from the registered primary and control tables."""
import argparse
from pathlib import Path
from prepare import OUT, rows, save, check
from study import CASES


def report(dest):
    for case,(a,b,c,lo,hi) in CASES.items():
        def table(k):
            return rows(dest/case/(k+".tsv"))
        by = {r["arm"]:r for r in table("scans")}
        off = {r["region"]:r for r in table("off_panel") if r["group"]=="both"}
        marker = {r["markers"]:r for r in table("markers") if r["region"]=="core" and r["arm"]=="opposite"}
        power = {(r["arm"],r["inserted"]):r for r in table("power") if r["group"]=="mixed"}
        primary = by["reads"]
        controls = {r["group"] for r in table("matched") if r["compatible"]=="1"}
        bg = [r for r in table("single") if r["group"]=="background"]
        fits = [r for r in table("fits") if r["arm"]=="reads" and r["compatible"]=="1"]
        counts = {r["model"]:r["zero"] for r in table("recovery") if r["arm"]=="reads"}
        check(len(counts)==31,case)
        yield dict(case=case,id1=a,id2=b,chromosome=c,archive=by["single"]["intervals"],
                   reads=primary["intervals"],tv=by["tv"]["intervals"],target_overlap_cm=primary["overlap_cm"],
                   target_ll=primary["target_ll"],left_ll=primary["first_ll"],right_ll=primary["second_ll"],
                   target_tv_ll=by["tv"]["target_ll"],four_ll=by["four"]["target_ll"],
                   four_tv_ll=by["four_tv"]["target_ll"],regional_ll=by["regional"]["target_ll"],
                   callable=sum(int(marker[k]["sites"]) for k in ("grid","extra")),opposite=len(table("conflicts")),
                   off_sites=off["core"]["sites"],tv_per_million=off["core"]["between_tv_per_million"],
                   exterior_tv_per_million=off["exterior"]["between_tv_per_million"],
                   recovery_trials=power["reads","1"]["runs"],intact_8=power["reads","1"]["at_least_8"],
                   intact_full=power["reads","1"]["full"],intact_tv_8=power["tv","1"]["at_least_8"],
                   background_le=power["reads","0"]["at_or_below"],intact_le=power["reads","1"]["at_or_below"],
                   background_pairs=len(bg),background_called=sum(float(r["total8"])>0 for r in bg),
                   matched_families=len(controls),compatible=",".join(r["model"] for r in fits) or "none",
                   background_zero=counts["background"],trials_per_model=8192)


if __name__=="__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out",type=Path,default=OUT)
    dest = ap.parse_args().out
    save(dest/"comparisons.tsv",report(dest))
