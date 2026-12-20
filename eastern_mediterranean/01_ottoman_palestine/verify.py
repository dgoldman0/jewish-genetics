"""Audit compact tables without loading a genotype matrix or touching a live network."""
import argparse
from collections import Counter, defaultdict
from decimal import Decimal
import hashlib
from itertools import combinations
from pathlib import Path
from tempfile import TemporaryDirectory

from prepare import HERE, HESI, OLD, OUT, REV, audit, blob, check, read, sha
from results import source, write

LOCK = "43f997e1c5c40f6270af5b57269409dabc77955579da65199f175b6f7cf17a70"
D = OUT/"diaspora"
S = OUT/"stability"


def provenance(method, anno):
    pins = {x["key"]: x for x in source(OLD+"outputs/inputs.tsv")}
    records = read(OUT/"inputs.tsv")
    extended = read(D/"inputs.tsv")
    check(records == extended[:-3], "Shared sources")
    for r in extended:
        if r["repository"] == "public":
            pin, = (v for v in pins.values() if Path(v["source"]).name == r["file"])
            check(pin["sha256"] == r["sha256"] and pin["size_bytes"] == r["size_bytes"], r["file"])
            continue
        repo = HERE if r["repository"] == "jewish-genetics" else method
        if repo is not None:
            data = blob(repo, r["revision"], r["file"])
            check(hashlib.sha256(data).hexdigest() == r["sha256"] and len(data) == int(r["size_bytes"]),
                  r["file"])
            if r["accession"] == "design":
                check((HERE/Path(r["file"]).name).read_bytes() == data, "Changed design")
    if anno:
        check(sha(anno) == pins["anno"]["sha256"], "AADR digest")
        rows = audit(anno, source(pins["roster"]["source"]), source(OLD+"outputs/quality.tsv"),
                     source(pins["burials"]["source"]))
        check(read(OUT/"people.tsv") == rows, "Quality register")
    for row in read(OUT/"replay.tsv"):
        check(row["forward"] == row["reverse"] == sha(S/row["file"]), row["file"])


def spans(text):
    for s in text.split(","):
        if s != "none":
            chrom, a, b = s.split(":")
            yield int(chrom), Decimal(a), Decimal(b)


def covers(text, window):
    c, start, end = window
    return any(k == c and a <= start and end <= b for k, a, b in spans(text))


def historical():
    rows = read(OUT/"people.tsv")
    keep = [x for x in rows if x["exclude"] == "none"]
    check(len(keep) == len({r["master_id"] for r in keep}) == 95, "Unique identities")
    check(sum(x["area"] == "east" for x in keep) == 54, "Eastern panel")
    valid = {x["id"]: x for x in keep}
    data = read(OUT/"screen.tsv")
    check(len(data) == 4465 and {(x["a"], x["b"]) for x in data} == set(combinations(valid, 2)),
          "Historical inventory")
    check(Counter(x["status"] for x in data) == {"scored":4279, "damage":91, "low_overlap":95}, "Scores")
    for r in data:
        a, b = valid[r["a"]], valid[r["b"]]
        scope = "east_west" if a["area"] != b["area"] else a["area"]+(
                "_within" if a["site"] == b["site"] else "_between")
        check(scope == r["scope"], "Scope")
        flag = r["status"] == "scored" and float(r["z"]) >= 4.43 and float(r["z_tv"]) >= 2 and float(r["ratio"]) <= .95
        check(flag == (r["selected"] == "1"), "Genome-wide threshold")
    flagged = {(r["a"], r["b"]) for r in data if r["selected"] == "1"}
    contacts = {(r["id1"], r["id2"]): r for r in read(S/"pairs.tsv")}
    check(flagged == contacts.keys() and len(flagged) == 13, "Trigger inventory")
    markers = read(OUT/"markers.tsv")
    check(len(markers) == 22 and sum(int(r["markers"]) for r in markers) == 598326 and
          sum(int(r["transversions"]) for r in markers) == 100363, "Marker counts")
    draws = defaultdict(dict)
    for r in read(S/"draws.tsv"):
        k = (r["id1"], r["id2"]), r["arm"]
        i = int(r["draw"])
        check(i not in draws[k], "Repeated draw")
        draws[k][i] = r
    check(len(draws) == 24, "Draw inventory")
    for p, row in contacts.items():
        if row["joint"] == "0":
            check(row["evidence"] == "check_identity" and p == ("SB606.SG", "SB671.SG"), "Identity review")
            continue
        for arm in ("priority", "density"):
            window, = spans(row[arm+"_window"])
            check(window[2]-window[1] == 12 and covers(row["baseline"], window), "Reference window")
            trials = draws[p, arm]
            check(set(trials) == set(range(1, 21)), "Incomplete trial set")
            votes = sum(covers(r["intervals"], window) for r in trials.values())
            check(votes == int(row[arm+"_votes"]), "Recurrent interval")
            if arm == "priority":
                check((votes >= 11) == (row["evidence"] == "stable"), "Stability decision")
    for p in (HESI, ("I13869.AG", "I14904.AG"), ("I14850.AG", "I14853.AG"), ("I14852.AG.TW", "ROQ7")):
        check(contacts[p]["priority_votes"] == "20", p)
    check(not any(r["scope"] in ("east_west","east_between") and r["selected"] == "1" for r in data),
          "Eastern cross-site count")
    return valid


def prior():
    starts = source(OLD+"outputs/seeds.tsv")
    selected = {x["seed"] for x in starts if (x["a"],x["b"]) == ("A0006","A0454")}
    hits = {(x["seed"],x["id"]): x for x in source(OLD+"outputs/hits.tsv") if x["seed"] in selected}
    check(len(selected) == 27 and len(hits) == 17 and
          hits.keys() == {(r["seed"],r["id"]) for r in read(OUT/"matches.tsv")}, "Old matches")
    observations = read(OUT/"sisters.tsv")
    check(len(observations) == 54 and
          {(r["seed"],r["id"]) for r in observations} == {(k,n) for k in selected for n in HESI},
          "Missing sister checks")
    for r in observations:
        key = r["seed"], r["id"]
        check((key in hits) == (r["passed"] == "1"), "Wrong sister match")
        if key in hits:
            check(all(abs(float(v)-float(r[k])) <= 1e-7 for k,v in hits[key].items()
                      if k not in ("id","seed")), "Old score changed")
    check(sum(int(x["pairs"])*int(x["starts"]) for x in read(OUT/"opportunities.tsv")) == 5120,
          "Modern opportunities")


def diaspora(valid):
    check(sha(D/"lock.tsv") == LOCK, "Modern lock")
    for r in read(D/"lock.tsv"):
        check(sha(D/r["file"]) == r["sha256"], r["file"])
    members = {r["id"]: r["group"] for r in read(D/"panel.tsv")}
    check(Counter(members.values()) == {"eastern":78,"other_jewish":70,"regional":157}, "Source panels")
    counts = Counter("+".join(sorted(p)) for p in combinations(members.values(), 2))
    starts = read(D/"starts.tsv")
    index = {r["seed"]:r for r in starts}
    check(len(index) == len(starts) == 8158, "Modern starts")
    nonoverlap = defaultdict(list)
    for r in starts:
        check(r["group"] == "+".join(sorted(members[r[k]] for k in ("a","b"))), "Group label")
        t = int(r["start_cm"])
        seen = nonoverlap[r["a"],r["b"],r["chrom"]]
        check(int(r["end_cm"])-t == 12 and all(abs(t-k)>=12 for k in seen), "Overlapping interval")
        seen.append(t)
    primary = [r for r in starts if r["group"] == "eastern+eastern"]
    people = {r["id"]: r for r in read(D/"panel.tsv")}
    origins = [tuple(people[r[k]] for k in ("a","b")) for r in primary]
    check(len(primary) == 370 and sum(any(x["panel"] == "Turkey" for x in p) for p in origins) == 14
          and sum({x["panel"] for x in p} == {"Turkey", "Bulgaria"} for p in origins) == 11
          and sum(any(x["population"].startswith("SyriaJew") for x in p) for p in origins) == 1,
          "Modern coverage by community")
    for r in read(D/"selection.tsv"):
        check(counts[r["group"]] == int(r["eligible"])+int(r["excluded"]) and
              sum(x["group"] == r["group"] for x in starts) == int(r["starts"]), "Pair selection")
    hits = read(D/"hits.tsv")
    check(len(hits) == len({(x["seed"],x["id"]) for x in hits}) == 289, "Match inventory")
    observed = defaultdict(Counter)
    for x in hits:
        r = valid[x["id"]]
        check("_d." not in r["id"] and index[x["seed"]]["group"] == x["group"], "Wrong historical test")
        name = "Tell el-Hesi" if r["id"] in HESI else "other_east" if r["area"] == "east" else "medieval_jewish"
        both = x["half_a"] == x["half_b"] == "1"
        priority = x["priority"] == x["balanced"] == "1"
        check((x["replicated"] == "1") == (both and priority), "Split decision")
        observed[x["group"], name].update(hits=1, priority_balanced=int(priority),
                                           split_hits=int(both), replicated=int(priority and both))
    summary = read(D/"summary.tsv")
    check(len(summary) == 18 and sum(int(x["eligible"]) for x in summary) == 641633, "Historical tests")
    for r in summary:
        n = {"Tell el-Hesi":2, "other_east":51, "medieval_jewish":41}[r["recipients"]]
        check(int(r["trials"]) == n*sum(x["group"] == r["group"] for x in starts), "Trial count")
        for k in ("hits","priority_balanced","split_hits","replicated"):
            check(observed[r["group"],r["recipients"]][k] == int(r[k]), k)
        check(int(r["injected_split"]) <= int(r["split_eligible"]) <= int(r["eligible"]) <= int(r["trials"]),
              "Split eligibility")
    check(sum(int(r["replicated"]) for r in summary) == 0, "Unexpected replication")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--method", type=Path, help="Local cross-site repository to verify the pinned software")
    parser.add_argument("--anno", type=Path, help="Public v66.p1 annotation file to recheck quality records")
    args = parser.parse_args()
    provenance(args.method, args.anno)
    valid = historical()
    prior()
    diaspora(valid)
    with TemporaryDirectory() as temp:
        write(Path(temp))
        for f in Path(temp).glob("*.tsv"):
            check(f.read_bytes() == (OUT/f.name).read_bytes(), f.name)
    print("Verified 4,465 historical pairs, 480 marker draws, 27 earlier starts and 8,158 modern intervals.")
