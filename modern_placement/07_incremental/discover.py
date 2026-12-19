"""Build, extend and query the public historical discovery cache."""
import argparse
from pathlib import Path
import os
from tempfile import TemporaryDirectory

import numpy as np

import engine
from engine import ARCHIVE, HERE, study, require, digest, direct, read
import ledger
import queue_checks
from reuse import audit, checks, exchange, paths, replay, results, shared, trios, update, window_hash
from shared_run import activity, load

WORK = HERE/"work"
WINDOWS = "5a14642dbe023725ef44d88e060fd6984d87cc2de6c4f7e11e344de93afb7be2"
LOG = "root retained model available cycle slot origin target depth partner score window check".split()


def complete(panel, db, rows, local, flags, out):
    require(window_hash(local, flags) == WINDOWS, "reference window digest")
    study.save(out, "forecast_fixed", direct.forecast(rows, panel.old, panel.wins))
    study.freeze(direct.SCREEN, out, "screen_lock")
    require(digest(out/"screen_lock.tsv") == audit.DIRECT, "screen before checks")
    work = out.parent/"work"
    (work/"reserved.npz").write_bytes(db.get("reserved", ""))
    np.savez(work/"scores.npz", local=local, flags=flags)
    checks.measure(out, "check")
    update.updates(out)
    replay.run(out)
    require(digest(out/"replay_lock.tsv") == audit.REPLAY, "replay before audit")
    audit.run(out)
    for module in (exchange, results, shared, paths, trios):
        module.run(out)
    expected = {p.name for p in ARCHIVE.glob("*.tsv")} - {"inputs.tsv"}
    require(len(expected) == 33 and expected == {p.name for p in out.glob("*.tsv")}, "result inventory")
    for filename in expected:
        require(digest(out/filename) == digest(ARCHIVE/filename), filename)
    return len(expected)


def candidates(panel, args):
    roots = panel.med if args.roots == ["all"] else args.roots
    targets = args.targets or panel.med
    panel.validate(roots)
    panel.validate(targets)
    names = list(dict.fromkeys(roots + targets))
    panel.validate(names)
    # Keep the archived orientation for full-depth medieval pairs. Comparisons
    # with a new root keep that root first. Date restrictions apply at selection.
    priority = dict.fromkeys([n for n in names if n not in panel.med] + panel.med)
    order = {k: i for i, k in enumerate(priority)}
    tasks = {}
    for a in roots:
        for b in targets:
            if a != b:
                x, y = sorted((a, b), key=order.get)
                tasks[x, y, 100] = None
    if args.policy == "expand" and args.checks == "archive" and set(roots).intersection(panel.med):
        # Only these targets can open a new search under current coverage.
        for a in targets:
            if a not in panel.med:
                continue
            for b in targets:
                if a != b:
                    x, y = sorted((a, b), key=order.get)
                    tasks[x, y, 100] = None
    require(tasks, "A search requires at least one comparison")
    return names, list(tasks), roots, targets


def checker(panel, source):
    if source == "none":
        return lambda a, b: "pending"
    # Only already checked medieval pairs are covered. The authenticated check
    # file has no row for a covered pair with no eligible tract.
    require(digest(ARCHIVE/"replay_lock.tsv") == audit.REPLAY, "check provenance")
    locked = {r["table"]: r["sha256"] for r in read(ARCHIVE/"replay_lock.tsv")}
    require(digest(ARCHIVE/"check.tsv") == locked["check"], "archived check")
    query = replay.oracle(read(ARCHIVE/"check.tsv"))
    covered = set(panel.med)
    return lambda a, b: query(a, b) if a in covered and b in covered else "pending"


class Search(replay.Engine):
    def __init__(self, panel, rows, targets):
        self.med = targets
        self.year = {n: float(r["mean_ce"]) for n, r in panel.people.items()}
        self.direct = {}
        self.change = {}
        for r in rows:
            if r["score"] != "NA":
                a, b = r["origin"], r["target"]
                self.direct[a, b, 100] = self.direct[b, a, 100] = (
                    float(r["score"]), int(r["window"]), float(r["local"]), "")


def search(panel, rows, roots, targets, args, out):
    study.save(out, "selection", [dict(person=n, root=int(n in roots), target=int(n in targets),
                                        row_sha256=panel.people_hash[n])
                                  for n in dict.fromkeys(roots+targets)])
    study.save(out, "people", [panel.people[n] for n in dict.fromkeys(roots+targets)])
    study.freeze(["selection", "people", "windows", "calibration", "partition", "direct"], out, "screen_lock")
    check = checker(panel, args.checks)
    model = Search(panel, rows, targets)
    log = [r for root in roots for r in model.search(root, 100, args.policy, check)]
    study.save(out, "requests", log, LOG)
    study.save(out, "pending", [r for r in log if r["check"] == "pending"], LOG)
    study.freeze(["screen_lock", "requests", "pending"], out, "replay_lock")
    queue_checks.write(out, out)
    return log


def run(args):
    for k in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
        require(os.getenv(k) == "1", k)
    require(os.getpriority(os.PRIO_PROCESS, 0) >= 15, "Use nice -n 19")
    for name in (args.db, args.out):
        require(name and name[0].isalnum() and all(c.isalnum() or c in "-_." for c in name), "local run name")
    start = activity()
    WORK.mkdir(exist_ok=True)
    database, dest = WORK/(args.db+".sqlite"), WORK/args.out
    require(not dest.exists() and dest != database, "Choose a new output name")
    panel = engine.Panel()
    token = engine.version()
    if args.action == "search":
        names, tasks, roots, targets = candidates(panel, args)
    else:
        names, tasks = [], panel.original(args.action == "seed")
    with TemporaryDirectory(dir=WORK) as tmp:
        out = Path(tmp)/"outputs"
        out.mkdir()
        work = Path(tmp)/"work"
        work.mkdir()
        with ledger.transaction(database, token) as db:
            panel.prepare(db, out, names, args.build)
            records = panel.score(db, tasks, work)
            rows, values, bonus = zip(*records, strict=True)
            local, flags = np.stack(values), np.stack(bonus)
            study.save(out, "direct", rows)
            matched, log = 0, []
            if args.action == "replay":
                matched = complete(panel, db, rows, local, flags, out)
            if args.action == "search":
                log = search(panel, rows, roots, targets, args, out)
        metrics = dict(run=args.out, action=args.action, policy=getattr(args, "policy", "NA"),
                       checks=getattr(args, "checks", "NA"), **panel.stats, matched=matched,
                       chosen=len(log), pending=sum(r["check"] == "pending" for r in log),
                       direct=digest(out/"direct.tsv"), windows=window_hash(local, flags),
                       cache_bytes=database.stat().st_size, context=token, **load(start))
        study.save(out, "run", [metrics])
        out.rename(dest)
        print(metrics, flush=True)


def parse():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--db", default="discovery", help="cache name under work/")
    parser.add_argument("--out", required=True, help="unique snapshot name under work/")
    parser.add_argument("--build", choices=("cpu", "npu", "radeon"), help="fresh database only, default CPU")
    commands = parser.add_subparsers(dest="action", required=True)
    commands.add_parser("seed", help="pilot subset with 78 comparisons held back")
    commands.add_parser("replay", help="reproduce all frozen decisions and verify every table")
    sub = commands.add_parser("search", help="order dated requests for named public people")
    sub.add_argument("--roots", nargs="+", required=True, help="public identifiers, or all for 26 anchors")
    sub.add_argument("--targets", nargs="+", help="defaults to the 26 medieval anchors")
    sub.add_argument("--policy", choices=("fixed", "expand"), default="expand")
    sub.add_argument("--checks", choices=("archive", "none"), default="archive")
    return parser.parse_args()


if __name__ == "__main__":
    run(parse())
