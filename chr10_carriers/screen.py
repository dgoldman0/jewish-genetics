"""Study sequence. The omitted person's observations enter only as a query."""
from itertools import combinations

from matching import membership
from registry import SURVEY, TRIO, KNOWN, check, master, read, write
from scoring import Scores, decimal, PARTS


def prior_pairs(repo, people):
    ids = [p["master_id"] for p in people]
    status = {r["a"]: r["later"] for r in read(repo / SURVEY / "status.tsv")}
    joint = {tuple(sorted([p["a"], p["b"]])) for p in read(repo / SURVEY / "evidence.tsv")
             if p["joint"] == "1"}
    recurring = {tuple(sorted([p["a"], p["b"]])) for p in read(repo / SURVEY / "recurring.tsv")}
    for a, b in combinations(sorted(KNOWN), 2):
        code = status[a][ids.index(b) - ids.index(a) - 1]
        check(code in "swt", "unmeasured original comparison")
        yield dict(a=a, b=b, measured=1, joint=int((a, b) in joint), recurring=int((a, b) in recurring))


def withheld(repo, out, region, people, roots):
    ids = [p["master_id"] for p in people]
    write(out, "prior_pairs", list(prior_pairs(repo, people)))
    tests, templates = [], []
    for omit in TRIO:
        training = [name for name in TRIO if name != omit]
        i = ids.index(master(omit))
        fixed, allele, info = region.reconstruct(training)
        templates.append(info)
        # The same two-person template calibrates every background score.
        query = Scores(region, people, roots, fixed, allele).row(i)
        dip = region.diploid(omit, fixed, allele)
        tests.append(dict(trainers=info["trainers"], **query, **dip))
        print("Withheld", omit, "using", query["genetic_id"], "n", query["n_all"],
              "transition rank", query["rank_ts"], "/", query["compared"],
              "tv rank", query["rank_tv"], "overall", query["rank_all"],
              "pass", query["whole"], "opposite", dip["incompatible"], "/", dip["n"])
    write(out, "withheld", tests)
    write(out, "templates", templates)
    return templates, all(t["whole"] for t in tests)


def search(repo, out, region, people, complete):
    roots = membership(repo, len(people))
    templates, valid = withheld(repo, out, region, people, roots)
    if not complete:
        return
    fixed, allele, info = region.reconstruct(TRIO)
    templates.append(info)
    scores = Scores(region, people, roots, fixed, allele)
    rows = [scores.row(i) for i in range(len(people))]
    write(out, "insertions", scores.simulate())
    del scores
    fixed, allele, info = region.reconstruct(TRIO, require=2)
    templates.append(info)
    strong = Scores(region, people, roots, fixed, allele)
    for i, row in enumerate(rows):
        for k in PARTS:
            row["strong_n_"+k] = strong.size[k][i]
            row["strong_ll_"+k] = decimal(strong.ll[k][i])
        row["strong_s_all"] = decimal(strong.scaled["all"][i])
        row["status"] = ("trainer" if row["group"] == "carrier" else
                         "diagnostic" if not valid else
                         "unassessed" if not row["eligible"] else
                         "whole" if row["whole"] else
                         "partial" if row["left_only_test"] or row["right_only_test"] else "none")
    write(out, "templates", templates)
    write(out, "screen", rows)
    for group in ("earlier", "additional"):
        sub = [r for r in rows if r["group"] == group]
        print(group, len(sub), "validated", valid,
              {k: sum(r[k] for r in sub) for k in ("coverage", "eligible", "discovery",
                                                   "whole", "left_only_test", "right_only_test")})
