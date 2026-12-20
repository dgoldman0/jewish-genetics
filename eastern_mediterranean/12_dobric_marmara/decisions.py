"""Apply the predeclared follow-up criteria to the compact observations."""
from registry import rows,save,check

REGIONS = ("right","left","full")
TABLES = ("imputed","orientation","predictions","phase_check","direct","simulations","calibration",
          "coverage","pairs","controls","contrary","decisions","calls","conflicts","reference","quarters")


def decide(dest):
    def table(k):
        return rows(dest/(k+".tsv"))
    direct = {(r["region"],r["arm"]):r for r in table("direct") if r["subset"]=="all"}
    calibration = {r["region"]:r for r in table("calibration")}
    off = {(r["region"],r["pair"],r["arm"],r["kind"]):r for r in table("pairs")}
    decisions = []
    for name in REGIONS:
        raw = direct[name,"primary"]
        c = calibration[name]
        gates = dict(common_sites=int(raw["n"])>=40 and int(raw["tv_n"])>=8,
                     above_null=float(raw["score"])>float(c["null95"]),
                     above_conditional=float(raw["score"])>float(c["fixed95"]),
                     direct_strict=float(direct[name,"strict"]["score"])>0,
                     direct_tv=float(raw["tv"])>0)
        for target in ("woman","infant"):
            def take(arm="primary",kind="all"):
                return off[name,target,arm,kind]
            v = take()
            gates[target+"_coverage"] = int(v["matched"])>=1000 and int(v["controls"])>=20
            gates[target+"_rank"] = float(v["rank_fraction"])<=.1
            gates[target+"_strict"] = float(take("strict")["delta"])<0
            gates[target+"_tv"] = float(take("primary","tv")["delta"])<0
        check(int(c["over_both"])==(gates["above_null"] and gates["above_conditional"]),name)
        decisions.append(dict(region=name,**{k:int(v) for k,v in gates.items()},passed=int(all(gates.values())),
                              missing=",".join(k for k,v in gates.items() if not v) or "none"))
    return decisions
