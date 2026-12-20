"""Choose background individuals without consulting the template alleles."""
import hashlib
import numpy as np

from registry import check, read, SURVEY


def membership(repo, size):
    fit, = [r for r in read(repo / SURVEY / "fit.tsv") if r["held"] == "0" and r["markers"] == "all"]
    check((fit["train"], fit["validate"], fit["stable"]) == ("1", "2", "1"), "fit rotation")
    rows = [r for r in read(repo / SURVEY / "members.tsv") if r["held"] == "0"]
    paths = sorted({r["path"] for r in rows})
    check(len(paths) == int(fit["leaves"]), "fitted groups")
    weights = np.zeros((size, len(paths)))
    for r in rows:
        weights[int(r["idx"]), paths.index(r["path"])] = float(r["weight"])
    check(np.allclose(weights.sum(axis=1), 1, atol=1e-7, rtol=0), "membership totals")
    return np.sqrt(weights)


def cover(n, tv, quarters):
    return n >= 200 and tv >= 40 and min(quarters) >= 20


def neighbors(people, roots, n, covered, indices=None):
    usable = np.array([p["issues"] == "ok" and p["group"] != "carrier" for p in people]) & covered
    tech = np.array([p["technology"] for p in people])
    families = [p["family"] for p in people]
    depth = np.log2(np.maximum(n, 1))
    peers = []
    for i in range(len(people)) if indices is None else indices:
        candidates = np.flatnonzero(usable & (tech == tech[i]))
        difference = roots[candidates] - roots[i]
        dist = .5*(difference**2).sum(axis=1) + .25*(depth[i]-depth[candidates])**2
        choices = []
        seen = {families[i]}
        for k in np.argsort(dist, kind="stable"):
            j = int(candidates[k])
            if families[j] in seen:
                continue
            seen.add(families[j])
            choices.append(j)
            if len(choices) == 100:
                break
        peers.append(np.array(choices, dtype=int))
    return peers


def fingerprint(people, peers):
    ids = "\n".join(people[j]["master_id"] for j in peers)
    return hashlib.sha256(ids.encode()).hexdigest()
