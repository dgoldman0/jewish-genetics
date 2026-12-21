"""Iterate on checked edges without consulting audit calls or control identities."""
from collections import defaultdict
from pathlib import Path
from study import OUT, DEPTH, freeze, groups, key, locked, read, require, save

MODELS = ("fixed", "expand", "interval", "combined", "unchecked")
CYCLES = (1, 2, 3)


class Engine:
    def __init__(self, out):
        locked(out, "screen_lock")
        people = read(out/"people.tsv")
        self.med, self.old = groups(people)
        self.year = {r["person"]: float(r["mean_ce"]) for r in people}
        self.windows = read(out/"windows.tsv")
        self.direct = {}
        for r in read(out/"direct.tsv"):
            if r["score"] == "NA":
                continue
            a, b, f = r["origin"], r["target"], int(r["retained"])
            v = (float(r["score"]), int(r["window"]), float(r["local"]), "")
            self.direct[a, b, f] = v
            if f == 100:
                self.direct[b, a, f] = v
        self.change = {}
        for r in read(out/"updates.tsv"):
            self.change[r["origin"], r["partner"], r["target"], int(r["depth_a"]), int(r["depth_b"])] = (
                float(r["score"]), int(r["window"]), float(r["local"]), r["partner"])

    def priority(self, root, depth, a, c, neighbors=()):
        # The eligible neighbor set comes only from earlier rounds.
        da = depth if root == a else 100
        base = self.direct.get((a, c, da))
        if not base or not neighbors:
            return base
        choices = [base]
        for b in neighbors:
            db = depth if root == b else 100
            if b != c and (v := self.change.get((a, b, c, da, db))):
                choices.append(v)
        return min(choices, key=lambda v: (-v[2], v[1], v[3]))

    def search(self, root, depth, model, check, exclude=None):
        allowed = [c for c in self.med if c != exclude and c != root and self.year[c] <= self.year[root]]
        opened, reached, tried = {root: 0}, {root}, set()
        neighbors = defaultdict(set)
        log = []
        for cycle in CYCLES:
            options = []
            for a in sorted(opened):
                for c in allowed:
                    if c in reached or self.year[c] > self.year[a] or key(a, c) in tried:
                        continue
                    score = self.priority(root, depth, a, c, neighbors[a])
                    if score:
                        s, w, local, b = score
                        options.append((-s, w, a, c, b))
            chosen = []
            for record in sorted(options):
                if all(prev[3] != record[3] for prev in chosen):
                    chosen.append(record)
                    if len(chosen) == 2:
                        break
            for slot, (cost, window, a, c, b) in enumerate(chosen, 1):
                tried.add(key(a, c))
                result = check(a, c)
                accepted = result == "pass"
                distance = opened[a] + 1
                log.append(dict(root=root, retained=depth, model=model, available=len(allowed),
                                cycle=cycle, slot=slot, origin=a, target=c, depth=distance,
                                partner=b or "none", score=-cost, window=window, check=result))
                if accepted or model == "unchecked":
                    reached.add(c)
                    if model in ("expand", "combined", "unchecked"):
                        opened[c] = distance
                if accepted and model in ("interval", "combined"):
                    neighbors[a].add(c)
                    neighbors[c].add(a)
        return log


def oracle(rows):
    status = defaultdict(set)
    for r in rows:
        status[r["a"], r["b"]].add(r["result"])
    def query(a, b):
        vals = status.get(key(a, b), set())
        return next((v for v in ("pass", "fail", "sparse") if v in vals), "no_tract")
    return query


def forecast(engine, check, out):
    prior = {}
    for a in engine.med:
        order = sorted((-s[0], s[1], c) for c in engine.med
                       if c != a and engine.year[c] <= engine.year[a]
                       and (s := engine.priority(a, 100, a, c)))
        prior[a] = [c for _, _, c in order[:2] if check(a, c) == "pass"]
    pred = []
    for c in engine.old:
        items = []
        for a in engine.med:
            v = engine.priority(a, 100, a, c, prior[a])
            if v:
                score, w, _, partner = v
                items.append((-score, w, a, partner))
            else:
                items.append((float("inf"), -1, a, ""))
        for k, (cost, w, a, b) in enumerate(sorted(items), 1):
            r = engine.windows[w] if w >= 0 else {}
            pred.append(dict(older=c, medieval=a, rank=k if r else "NA", score=-cost if r else "NA",
                             window=w if r else "NA", chrom=r.get("chrom", "NA"),
                             start_cm=r.get("start_cm", "NA"), end_cm=r.get("end_cm", "NA"),
                             partner=b or "none", checked_neighbors=",".join(prior[a]) or "none"))
    require(len(pred) == 442, "forecast size")
    save(out, "forecast_updated", pred)


def run(out=OUT):
    engine = Engine(out)
    check = oracle(read(out/"check.tsv"))
    forecast(engine, check, out)
    log = []
    for a in engine.med:
        for d in DEPTH:
            for model in MODELS:
                log.extend(engine.search(a, d, model, check))
    save(out, "requests", log)
    freeze(["screen_lock", "forecast_fixed", "check", "updates", "forecast_updated", "requests"],
           out, "replay_lock")
    print("Frozen", len(log), "requests and 442 updated forecasts")


if __name__ == "__main__":
    run()
