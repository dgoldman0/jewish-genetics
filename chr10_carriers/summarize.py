"""Create short review tables from the saved query results."""
from registry import SURVEY, read, write


def summaries(out, repo):
    def table(name):
        return read(out / (name + ".tsv"))

    screen = {r["master_id"]: r for r in table("screen")}
    withheld = {r["master_id"]: r for r in table("withheld")}
    areas = {r["master_id"]: r["area"] for r in read(repo / SURVEY / "people.tsv")}
    review = []
    for extra in table("extra"):
        key, kind = extra["master_id"], extra["group"]
        x = withheld[key] if kind == "withheld" else screen[key]
        label = areas[key]
        side = kind if kind in ("left", "right") else "all"
        ts, tv = ("ts", "tv") if side == "all" else (side + "_ts", side + "_tv")
        rec = dict(person=key, group=kind, area=label, interval=side, primary_sites=x["n_"+side],
                   primary_tv=x["n_"+tv], eligible=x["eligible"], full_pass=x["whole"],
                   primary_ll=x["ll_"+side], transition_ll=x["ll_"+ts], transversion_ll=x["ll_"+tv],
                   stronger_ts=x.get("strong_ll_"+ts, "NA"), stronger_tv=x.get("strong_ll_"+tv, "NA"),
                   extra_sites=extra["n_"+side], extra_tv=extra["n_"+tv], extra_ll=extra["ll_"+side],
                   extra_ts_ll=extra["ll_"+ts], extra_tv_ll=extra["ll_"+tv])
        review.append(rec)

    recovery = []
    insertions = table("insertions")
    for a, b in [(0, 200), (200, 500), (500, 1000), (1000, 1500), (1500, 2000), (2000, 2500)]:
        sub = [r for r in insertions if a <= int(r["markers"]) < b]
        good = [r for r in sub if r["eligible"] == "1"]
        recovery.append(dict(test="inserted", markers=f"{a}-{b-1}", people=len(sub),
                             trials=20*len(sub), eligible=20*len(good),
                             recovered=sum(int(r["recoveries"]) for r in good)))
    data = table("thinning")
    for depth in ("250", "500", "1000", "1500"):
        sub = [r for r in data if r["depth"] == depth]
        recovery.append(dict(test="withheld", markers=depth, people=len(sub),
                             trials=sum(int(r["trials"]) for r in sub),
                             eligible=sum(int(r["eligible"]) for r in sub),
                             recovered=sum(int(r["recovered"]) for r in sub)))
    return {"review": review, "recovery": recovery}


def save(out, repo):
    for name, data in summaries(out, repo).items():
        write(out, name, data)


if __name__ == "__main__":
    from registry import ROOT
    save(ROOT / "outputs", ROOT.parent)
