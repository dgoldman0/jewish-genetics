"""Recompute the dated choices once per entry point. Audit only after freezing them."""
from collections import defaultdict
import sys
from types import SimpleNamespace

from fileset import HERE, NETWORK, OUT, digest, read, require, save, log, sample

ARCHIVE = NETWORK/"outputs"
SEGMENT_AUDIT = "dba86c6cf404bee33dcc0463628d7b0a4b85be5801af80a89a373c501f8f8f7e"
POLICIES = ("fixed", "expand", "combined", "closed")


def anchors():
    rows = [r for r in read(ARCHIVE/"people.tsv") if r["panel"] == "medieval"]
    result = {r["direct"]: r["person"] for r in rows}
    require(len(result) == len(set(result.values())) == 26, "direct assay aliases")
    return result


def plan(folder):
    # Keep the backward and replay imports in separate interpreters because each
    # has its own module named study.
    sys.path.insert(0, str(NETWORK.parent/"07_incremental"))
    import discover
    from reuse import audit
    require(digest(ARCHIVE/"screen_lock.tsv") == audit.DIRECT and
            digest(ARCHIVE/"replay_lock.tsv") == audit.REPLAY, "archive identity")
    locks = {r["table"]: r["sha256"] for t in ("screen_lock", "replay_lock")
             for r in read(ARCHIVE/(t+".tsv"))}
    for t in ("people", "direct", "check", "updates"):
        require(digest(ARCHIVE/(t+".tsv")) == locks[t], t)
    panel = SimpleNamespace(med=list(anchors().values()), people={
        r["person"]: r for r in read(ARCHIVE/"people.tsv") if r["panel"] == "medieval"})
    rows = [r for r in read(ARCHIVE/"direct.tsv")
            if r["retained"] == "100" and r["target"] in panel.med]
    require(len(rows) == 325, "medieval measurements")
    engine = discover.Search(panel, rows, panel.med)
    for r in read(ARCHIVE/"updates.tsv"):
        if r["depth_a"] == r["depth_b"] == "100" and r["target"] in panel.med:
            b = r["partner"]
            engine.change[r["origin"], b, r["target"], 100, 100] = (
                float(r["score"]), int(r["window"]), float(r["local"]), b)
    decisions = []
    for policy in POLICIES:
        closed = policy == "closed"
        check = discover.checker(panel, "none" if closed else "archive")
        for root in panel.med:
            for r in engine.search(root, 100, "expand" if closed else policy, check):
                if closed:
                    require(r["check"] == "pending" and r["origin"] == root, "closed branch")
                decisions.append(dict(r, model=policy))
    save(folder/"decisions.tsv", decisions)
    frozen = digest(folder/"decisions.tsv")
    save(folder/"decision_lock.tsv", [dict(table="decisions", sha256=frozen)])
    require(digest(ARCHIVE/"requests.tsv") == locks["requests"], "request identity")
    reference = read(ARCHIVE/"requests.tsv")
    output = read(folder/"decisions.tsv")
    for policy in POLICIES[:-1]:
        observed = [r for r in output if r["model"] == policy]
        expected = [r for r in reference if r["model"] == policy and r["retained"] == "100"]
        require(observed == expected and len(observed) == 150, policy)
    require(digest(folder/"decisions.tsv") == frozen and
            digest(ARCHIVE/"audit.tsv") == SEGMENT_AUDIT, "audit after freeze")


def segments():
    check = read(ARCHIVE/"check.tsv")
    audit = read(ARCHIVE/"audit.tsv")
    both = defaultdict(list)
    for x, y in zip(check, audit, strict=True):
        require(all(x[k] == y[k] for k in ("a", "b", "source_row", "chrom", "start_cm", "end_cm")),
                "paired segment")
        if x["result"] == y["result"] == "pass":
            both[x["a"], x["b"]].append((x["chrom"], float(x["start_cm"]), float(x["end_cm"])))
    require(len(both) == 69, "replicated medieval pairs")
    return both


def intersect(spans, edge):
    return sorted({(c, max(l, a), min(h, b)) for c, l, h in spans for d, a, b in edge
                   if c == d and min(h, b)-max(l, a) >= 4})


class Network:
    def __init__(self, folder=OUT):
        lock, = read(folder/"decision_lock.tsv")
        require(lock["sha256"] == digest(folder/"decisions.tsv") and
                digest(ARCHIVE/"audit.tsv") == SEGMENT_AUDIT, "checked decisions")
        self.names = anchors()
        self.assay = {v: k for k, v in self.names.items()}
        self.plans = defaultdict(list)
        for r in read(folder/"decisions.tsv"):
            self.plans[r["root"], r["model"]].append(r)
        self.edges = segments()

    def follow(self, start, entry, matched, policy):
        root = self.names[entry]
        chain = {root: (True, [(start["chrom"], float(start["start_cm"]), float(start["end_cm"]))],
                        [root], 0)}
        for r in self.plans[root, policy]:
            a, b = r["origin"], r["target"]
            prior, spans, path, when = chain[a]
            require(when < int(r["cycle"]) and len(path) == int(r["depth"]), "chronological opening")
            accepted = r["check"] == "pass"
            edge = self.edges.get(tuple(sorted((a, b))), []) if accepted else []
            replicated = prior and bool(edge)
            common = intersect(spans, edge)
            if accepted:
                chain[b] = replicated, common, path+[b], int(r["cycle"])
            recipient = self.assay[b]
            yield dict(seed=start["seed"], entry=entry, policy=policy, cycle=r["cycle"], slot=r["slot"],
                       origin=self.assay[a], target=recipient, depth=r["depth"], score=r["score"],
                       partner=self.assay.get(r["partner"], "none"), check=r["check"],
                       path=">".join(self.assay[x] for x in path+[b]),
                       replicated_path=int(replicated), common_cm=round(max((y-x for _, x, y in common), default=0.), 5),
                       common_spans=",".join(f"{c}/{x:g}-{y:g}" for c, x, y in common) or "none",
                       destination_match=int(recipient in matched),
                       same_interval_candidate=int(bool(common) and recipient in matched))


if __name__ == "__main__":
    start = sample()
    plan(OUT)
    Network()
    print("Three reference policies matched, withheld checks blocked expansion")
    log("decisions", start)
