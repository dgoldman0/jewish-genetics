"""Run every one-person query and compare independent one-against-panel searches."""
from contextlib import closing
from statistics import median

from fileset import OUT, PRIOR, WORK, TOTAL, digest, log, participant, read, require, sample, save
from seed import Network, materialize, open_index, query, valid

EXAMPLES = ("B0010", "B0400", "A0000", "A1356", "B0194", "A0008")


def compare(db, who):
    records = list(query(db, who))
    path = WORK/"focal"/who
    if records:
        for i, table in [(1, "hits"), (2, "paths")]:
            actual = read(path/(table+".tsv"))
            expected = [v for record in records for v in record[i]]
            require(actual == expected, (who, table))
    return dict(person=who, comparisons=TOTAL-1, intervals=len(records),
                observed=sum(len(x[1]) for x in records), earlier=sum(len(x[2]) for x in records),
                grid=",".join(sorted({x[0]["grid"] for x in records})) or "none")


def groups(people):
    for label in ("both", "A", "B"):
        group = [p for p in people if label == "both" or p["person"].startswith(label)]
        yield dict(panel=label, people=len(group),
                   partners=sum(p["intervals"]>0 for p in group),
                   previous=sum(p["previous"]>0 for p in group),
                   hits=sum(p["hits"]>0 for p in group),
                   with_older=sum(p["earlier_paths"]>0 for p in group),
                   prior_entry=sum(p["prior_entry"]>0 for p in group),
                   with_entry=sum(p["anchors"]>0 for p in group),
                   through_entry=sum(p["via_anchor"]>0 for p in group),
                   with_replicated=sum(p["replicated_paths"]>0 for p in group),
                   same_interval=sum(p["same_interval"]>0 for p in group),
                   typical_partners=median(p["partners"] for p in group),
                   max_partners=max(p["partners"] for p in group))


def breadth(people):
    for lo, hi in ((0,0), (1,4), (5,19), (20,49), (50,1915)):
        group = [p for p in people if lo <= p["partners"] <= hi]
        yield dict(min_partners=lo, max_partners=hi, people=len(group),
                   intervals=sum(p["intervals"] for p in group),
                   entered=sum(p["anchors"]>0 for p in group),
                   via_anchor=sum(p["via_anchor"]>0 for p in group),
                   same_interval=sum(p["same_interval"]>0 for p in group))


def run():
    t = sample()
    net = Network()
    quality = {r["id"]: r for r in read(PRIOR/"outputs/quality.tsv") if r["exclude"] == "none"}
    with closing(open_index()) as db:
        controls = [compare(db, name) for name in EXAMPLES]
        require(controls[-1]["intervals"] == 0, "known zero")
        save(OUT/"individual_tests.tsv", controls)
        people = []
        for i in range(TOTAL):
            who = participant(i)
            tables = materialize(db, who, net, "expand", quality)
            old = {s["seed"] for s in tables["partners"][0] if s["previous"] != "none"}
            summary, = tables["summary"][0]
            summary["prior_entry"] = sum(h["seed"] in old and h["id"] in net.names and valid(h)
                                         for h in tables["hits"][0])
            summary["via_anchor"] = sum(x["recent"] in net.names for x in tables["earlier"][0])
            people.append(summary)
            if who in EXAMPLES:
                for key, (rows, cols) in tables.items():
                    if key == "summary":
                        continue
                    file = WORK/"queries"/who/(key+".tsv")
                    require(read(file) == [{k: str(r[k]) for k in cols} for r in rows],
                            ("query output", who, key))
    save(OUT/"participants.tsv", people)
    save(OUT/"reach.tsv", list(groups(people)))
    save(OUT/"breadth.tsv", list(breadth(people)))
    for file in sorted((WORK/"queries"/"B0010").glob("*.tsv")):
        dest = OUT/("example_"+file.name)
        dest.write_bytes(file.read_bytes())
    log("survey", t)
    times = [read(p)[0] for p in sorted((WORK/"clock").glob("*.tsv")) if
             not p.stem.startswith("query_") or p.stem[6:] in EXAMPLES + ("measured", "fixed", "combined", "closed")]
    save(OUT/"timing.tsv", times)
    print(list(groups(people))[0])


if __name__ == "__main__":
    run()
