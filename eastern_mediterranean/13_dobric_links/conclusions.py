"""Apply the frozen criteria to compact evidence. Exploratory results cannot admit a network edge."""
from register import rows, save, OUT, F, check


def conclusions(folder):
    def table(name):
        return rows(folder/(name+".tsv"))
    def find(name,**kwargs):
        r, = [x for x in table(name) if all(x[k]==str(v) for k,v in kwargs.items())]
        return r
    def yes(v):
        return int(float(v)>0)
    def copy(label,part,arm="primary"):
        return find("copies",assay=F,arm=arm,copy=label,subset=part)
    out = []
    def result(question,gates,conclusion,otherwise):
        failures = [k for k,v in gates.items() if not v]
        out.append(dict(test=question,criteria_met=len(gates)-len(failures),criteria=len(gates),
                        failed=",".join(failures) or "none",decision=otherwise if failures else conclusion))
    for name,other in (("shared","other"),("other","shared")):
        v = copy(name,"all")
        result("chr1_"+name,dict(
            positive=yes(v["score"]),left=yes(copy(name,"left")["score"]),
            right=yes(copy(name,"right")["score"]),tv=yes(v["tv"]),
            strict=yes(copy(name,"all","strict")["score"]),
            pair=yes(find("pair",region="all",arm="primary")["score"]),
            anchors=float(copy(name,"anchor")["score"])>float(copy(other,"anchor")["score"]),
            above=int(find("copy_controls",copy=name)["above"])),
            "nominate_copy","no_nomination")
    result("chr18_selection",{k:int(find("retest",strategy=k)["above"]) for k in ("winner_half","any_half")},
           "exceeds_both_choice_controls","sensitive_to_selection")
    controls = [r for r in table("sharing_controls") if r["model"]!="common"]
    gates = {arm+"_"+key:all(float(r["common_minus"])>0 for r in table("sharing")
                           if r["arm"]==arm and r["region"]==key and r["model"]!="common")
             for arm in ("primary","strict") for key in ("right","tv")}
    gates["controls"] = len(controls)==8 and all(int(r["above"]) for r in controls)
    result("chr18_common",gates,"best_conditional_model","unresolved")
    result("chr18_search",dict(qualified=any(int(r["follow"]) for r in table("summary"))),
           "nominate_for_validation","no_qualified_fourth")
    def ven(arm="primary",subset="all"):
        return find("venosa_reads",arm=arm,region="q4",subset=subset)
    result("chr18_VEN015_exploratory",
           dict(primary=yes(ven()["score"]),strict=yes(ven("strict")["score"]),
                tv=yes(ven()["tv"]),outside=yes(ven(subset="outside")["score"]),
                control=int(find("venosa_control",region="q4")["above"])),
           "short_read_supported_lead","incomplete_support")
    return out


if __name__=="__main__":
    save(OUT/"decisions.tsv",conclusions(OUT))
