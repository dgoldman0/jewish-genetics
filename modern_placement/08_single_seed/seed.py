"""Query the public backward search with one Behar or Bray row."""
import argparse
from collections import defaultdict
from contextlib import closing
import json
from pathlib import Path
import sqlite3
from tempfile import TemporaryDirectory
import zlib

from fileset import WORK, OUT, PRIOR, TOTAL, digest, log, participant, read, require, sample, save
from routes import Network, POLICIES

INDEX = WORK/"participants.sqlite"
CODES = {participant(i) for i in range(TOTAL)}
START = "seed window grid a b left_lr right_lr chrom start_cm end_cm start_bp end_bp previous partner".split()
HIT = ["seed", "id"] + [side+"_"+k for side in ("left","right")
                         for k in "n tv z ztv ratio zero one".split()] + \
      "gain tv_gain post_left post_right priority balanced".split()
PATH = "seed recent earlier already n tv z ztv ratio left_z right_z gain tv_gain peers usable as_strong tail status".split()
NETWORK = ("seed entry policy cycle slot origin target depth score partner check path replicated_path "
           "common_cm common_spans destination_match same_interval_candidate").split()
QUEUE = ("recent earlier chrom start_bp end_bp start_cm end_cm recent_assay earlier_assay "
         "recent_date earlier_date seeds partners status").split()


def valid(r):
    return r["priority"] == r["balanced"] == "1"


def query(db, who):
    require(who in CODES, "Give one registered public participant code")
    rows = db.execute("SELECT payload FROM intervals JOIN members USING(seed) "
                      "WHERE person=? ORDER BY seed", (who,))
    for blob, in rows:
        start, hits, paths = json.loads(zlib.decompress(blob))
        require(who in (start["a"], start["b"]), "wrong endpoint")
        yield start, hits, paths


def follow(network, entry, hits, policy):
    matched = {h["id"] for h in hits}
    for h in hits:
        if valid(h) and h["id"] in network.names:
            yield from network.follow(entry, h["id"], matched, policy)


def requests(starts, paths, people):
    # Different supporting partners can generate the same proposed assay pair
    # and interval. Keep one review task and every supporting start.
    by = {s["seed"]: s for s in starts}
    groups = defaultdict(list)
    for r in paths:
        s = by[r["seed"]]
        groups[r["recent"], r["earlier"], s["window"]].append(s)
    result = []
    for (a, b, _), rows in sorted(groups.items()):
        x, y = people[a], people[b]
        require(float(x["mean_ce"]) > float(y["mean_ce"]), "earlier date band")
        info = {k: rows[0][k] for k in ("chrom", "start_bp", "end_bp", "start_cm", "end_cm")}
        result.append(dict(recent=a, earlier=b, **info, recent_assay=x["assay"], earlier_assay=y["assay"],
                           recent_date=x["full_date"], earlier_date=y["full_date"],
                           seeds=",".join(s["seed"] for s in rows),
                           partners=",".join(sorted({s["partner"] for s in rows})), status="pending"))
    return result


def materialize(db, who, network, policy, people, records=None):
    starts, hits, paths, branches = [], [], [], []
    for start, observed, older in (query(db, who) if records is None else records):
        other = start["a"] if start["b"] == who else start["b"]
        starts.append(dict(start, partner=other))
        hits.extend(observed)
        paths.extend(older)
        branches.extend(follow(network, start, observed, policy))
    queue = requests(starts, paths, people)
    summary = dict(person=who, policy=policy, partners=len({r["partner"] for r in starts}),
                   intervals=len(starts), previous=sum(r["previous"] != "none" for r in starts),
                   hits=len(hits), qualified=sum(valid(h) for h in hits),
                   anchors=len({h["id"] for h in hits if valid(h) and h["id"] in network.names}),
                   earlier_paths=len(paths), people_earlier=len({r["earlier"] for r in paths}),
                   pending=len(queue), network_requests=len(branches),
                   replicated_paths=sum(r["replicated_path"] for r in branches),
                   same_interval=sum(r["same_interval_candidate"] for r in branches))
    involved = {r["id"] for r in hits} | {r["earlier"] for r in paths}
    involved |= {r["target"] for r in branches}
    return {"summary": ([summary], list(summary)), "partners": (starts, START), "hits": (hits, HIT),
            "earlier": (paths, PATH), "network": (branches, NETWORK), "queue": (queue, QUEUE),
            "people": ([people[k] for k in sorted(involved)], list(next(iter(people.values()))))}


def check_sources():
    lock, = read(OUT/"index.tsv")
    for name, ref in (("decision_lock", OUT/"decision_lock.tsv"), ("quality", PRIOR/"outputs/quality.tsv"),
                      ("anchors", PRIOR.parent/"06_replay/outputs/people.tsv"),
                      ("segments", PRIOR.parent/"06_replay/outputs/check.tsv")):
        require(digest(ref) == lock[name], name)
    return lock


def open_index(path=INDEX):
    require(digest(path) == check_sources()["sha256"], "index integrity")
    return sqlite3.connect(path.resolve().as_uri()+"?mode=ro", uri=True)


def report(who, policy, directory, rescan=False):
    require(who in CODES and policy in POLICIES, "unknown row or policy")
    require(not directory.exists(), "choose a new output directory")
    people = {r["id"]: r for r in read(PRIOR/"outputs/quality.tsv") if r["exclude"] == "none"}
    if rescan:
        from focal import rescan as measure_one
        check_sources()
        tables = materialize(None, who, Network(), policy, people, measure_one(who))
    else:
        with closing(open_index()) as db:
            tables = materialize(db, who, Network(), policy, people)
    directory.parent.mkdir(exist_ok=True, parents=True)
    with TemporaryDirectory(dir=directory.parent) as tmp:
        folder = Path(tmp)/"result"
        for name, (rows, fields) in tables.items():
            save(folder/(name+".tsv"), rows, fields)
        folder.rename(directory)
    return tables["summary"][0][0]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("person", help="One A0000–A1448 or B0000–B0466 public row")
    parser.add_argument("--rescan", action="store_true",
                        help="recalculate this person's partners and historical matches from public calls")
    parser.add_argument("--policy", choices=POLICIES, default="expand")
    parser.add_argument("--out", help="new directory name under work/queries/")
    args = parser.parse_args()
    name = args.out or f"{args.person}_{args.policy}"
    require(name and name[0].isalnum() and all(c.isalnum() or c in "-_." for c in name), "run name")
    t = sample()
    result = report(args.person, args.policy, WORK/"queries"/name, args.rescan)
    print(f"{result['person']} found {result['partners']} supporting partners on {result['intervals']} intervals.")
    print(f"{result['anchors']} medieval entries. {result['pending']} earlier comparisons await review.")
    print(f"Results in work/queries/{name}/")
    log("query_"+name, t)
