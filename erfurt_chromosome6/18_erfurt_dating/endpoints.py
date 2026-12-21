"""Read frozen public phase panels, score both flanks, and compare ideal tree constraints."""
import hashlib
import itertools as it
import sys
import shutil
import numpy as np
from ledger import CACHE, WORK, PRIOR, check, read, save
from extend import FIRST, SECOND, QUARTET, SEEDS, label, verify, phase

CODES = ("A", "B", "C", "D", "E")
NAMES = tuple(map(label, QUARTET)) + ("paternal",)


def lr(p):
    q = 1-p
    return np.log(.008 + .992*np.stack((1/q, .5/q, p*0, .5/q, .25/(p*q), .5/p, 0*p, .5/p, 1/p), 1))


def selection(d, out):
    reg = {r["seed"]: r for r in read(PRIOR/"outputs/register.tsv")}
    results = []
    for seed in ("S14879", "S14880", "S14925"):
        r = reg[seed]
        start = int(r["start_cm"])
        total = 0
        for j, half in enumerate(("left", "right")):
            lo = start + 6*j
            z = d["original"] & (d["cm"] >= lo) & (d["cm"] < lo+6)
            x, y = d["bray"][[int(r[k][1:]) for k in ("a", "b")]][:, z]
            valid = (x < 3) & (y < 3)
            a, b = x[valid], y[valid]
            tv = int(d["btv"][z][valid].sum())
            score = lr(d["p"][z][valid])[np.arange(len(a)), 3*a+b].sum()
            bad = int((np.abs(a-b) == 2).sum())
            total += bad
            check(len(a) >= 50 and 10*len(a) >= 9*len(x) and tv >= 5 and (a+b != 2).sum() >= 32
                  and score >= 6 and abs(score-float(r[half+"_lr"])) < 1e-5, (seed, half, score, r[half+"_lr"]))
            results.append(dict(seed=seed, first=r["a"], second=r["b"], start=lo, end=lo+6,
                                sites=len(x), n=len(a), tv=tv, opposing=bad,
                                score=f"{score:.6f}", archived=r[half+"_lr"]))
        check(total <= 1, seed)
    save(out/"selection.tsv", results)


def load_panel(path, c, selection, seed):
    p = path / phase.name(c, selection, seed) / "phase.npz"
    with np.load(p) as x:
        ids, h = x["ids"], x["h"]
    row, = [r for r in read(path / "phasing.tsv") if r["chrom"] == str(c)
            and r["panel"] == selection and r["seed"] == str(seed)]
    check(hashlib.sha256(h.tobytes()).hexdigest() == row["calls"], "phase hash")
    return ids, h


def panels(d, wide, dest):
    from extend import SIX
    choices = []
    original = d["shared"]
    for panel in ("wide", "prior", "separate"):
        for seed in SEEDS:
            result = []
            for i in QUARTET:
                if i == QUARTET[0] or panel == "separate":
                    p = wide if panel == "wide" else CACHE / "phases1"
                    who = label(i) if panel == "separate" else "all"
                    ids, h = load_panel(p, 6, who, seed)
                    if panel == "wide" and seed == SEEDS[0]:
                        bg = h[~np.isin(ids, SIX)].reshape(-1, h.shape[2])
                        check(len(bg)==922, "background donors")
                        np.save(dest/"donors.npy", bg)
                x = h[list(ids).index(i)]
                if panel != "wide":
                    z = np.full((2,len(d["bp"])), 3, "i1")
                    flip = d["prior_flip"] & (x < 3)
                    z[:,d["prior_index"]] = np.where(flip, 1-x, x)
                    x = z
                    compare = d["prior_index"]
                else:
                    compare = slice(None)
                g = d["bray"][i,compare]
                check(np.array_equal(x[:,compare].sum(0), np.where(g == 3, 6, g)), "called dosages")
                bad = ((x != d["pat"]) & original).sum(1)
                check(bad[0] != bad[1] and np.all(x[:, original] < 3), "ambiguous side")
                chosen = int(np.argmin(bad))
                choices.append(dict(panel=panel, seed=seed, person=label(i), chosen=chosen,
                                    selected=int(bad[chosen]), other=int(bad[1-chosen])))
                result.append(x[chosen])
            yield panel, seed, np.array(result)
    save(dest/"choices.tsv", choices)


def distance(cm, use, mismatch, left, order):
    ix = np.flatnonzero(use & ((cm < 33) if left else (cm >= 41)))
    if left:
        ix = ix[::-1]
    if not len(ix):
        return (0., None, 0)
    u = np.maximum((33-cm[ix]) if left else (cm[ix]-41), 0.)
    diff = np.flatnonzero(mismatch[ix])
    j = diff[order-1] if len(diff) >= order else len(ix)
    agree = np.flatnonzero(~mismatch[ix[:j]])
    return (float(u[agree[-1]]) if len(agree) else 0., float(u[j]) if j < len(ix) else None, len(diff))


def bounds(base, cm, tv, valid, difference):
    core = (cm >= 33) & (cm < 41)
    for mode, vec, order in (("first",valid,1), ("third",valid,3), ("tv",valid & tv,1)):
        hits = core & vec
        r = dict(**base, test=mode, n=int(hits.sum()), core_conflicts=int(difference[hits].sum()))
        for side, left in (("left", True), ("right", False)):
            a, b, n = distance(cm, vec, difference, left, order)
            sign, edge = (-1, 33) if left else (1, 41)
            r[side+"_inside"] = round(edge + sign*a, 6)
            r[side+"_outside"] = round(edge + sign*b, 6) if b is not None else "censored"
            r[side+"_conflicts"] = n
        yield r


def measure(d, wide, dest):
    cm, tv = d["cm"], d["btv"]
    check(np.array_equal((cm>=33)&(cm<41),d["bfocus"]), "preserve fixed interval")
    ok = cm >= 21
    g = d["bray"][list(QUARTET)]
    rows = []
    def add(panel, seed, x, y, valid, diff, map_cm=cm, is_tv=tv):
        meta = dict(panel=panel, seed=seed, a=x, b=y)
        rows.extend(bounds(meta, map_cm, is_tv, valid, diff))
    for panel, seed, h in panels(d, wide, dest):
        five = np.vstack([h, d["pat"]])
        for i,j in it.combinations(range(5),2):
            x, y = five[i], five[j]
            add(panel,seed,NAMES[i],NAMES[j], ok & (x < 3) & (y < 3), x != y)
        for size in (4,5):
            s = five[:size]
            add(panel,seed,"all_four","paternal" if size == 5 else "joint",
                ok & (s < 3).all(0), (s != s[0]).any(0))
        if panel == "wide" and seed == SEEDS[0]:
            np.save(dest/"selected.npy", h)
        if panel == "wide":
            for i in range(4):
                add(panel,seed,NAMES[i],"maternal", ok & (h[i] < 3) & (d["mat"] < 3),h[i] != d["mat"])
    for i,j in it.combinations(range(4),2):
        add("genotype",0,NAMES[i],NAMES[j],ok & (g[i] < 3) & (g[j] < 3),np.abs(g[i]-g[j])==2)
    add("genotype",0,"all_four","joint",ok & (g < 3).all(0), (g==0).any(0) & (g==2).any(0))
    for who, col in ((FIRST,2),(SECOND,3)):
        y = d["g"][:,col]
        for tag, p in (("paternal", d["f"]), ("maternal", d["m"])):
            add("imputed",0,who,tag,d["ok"] & (d["hcm"]>=21) & (y<3),y == 2*(1-p),d["hcm"],d["tv"])
    return rows


def trees(names):
    if len(names) == 1:
        yield names
        return
    for m in range(1, len(names)):
        for rest in it.combinations(names[1:], m-1):
            left = names[0]+''.join(rest)
            right = ''.join(c for c in names if c not in left)
            for a in trees(left):
                for b in trees(right):
                    yield (a,b)


def notation(t):
    return t if isinstance(t,str) else "("+notation(t[0])+","+notation(t[1])+")"


def clades(t):
    if isinstance(t,str):
        return []
    return [set(c for c in notation(child) if c.isalpha()) for child in t] + clades(t[0])+clades(t[1])


def paths(t, n):
    parts = clades(t)
    return np.array([[(x in s) != (y in s) for s in parts]
                     for x,y in it.combinations(CODES[:n],2)],bool)


def margin(path, lo, hi):
    # The componentwise smallest allowable edge lengths maximize feasibility.
    reach = np.where(path,lo[:,None],0.).max(axis=0)
    shortest = np.where(path, reach, np.inf).min(axis=1)
    return max(0., float(np.max(shortest-hi))) / 2


def synthetic():
    test_cm = np.array([41.25, 41.5, 41.75, 42.])
    observed = np.ones(4, dtype=bool)
    conflict = np.array([False, True, True, True])
    check(distance(test_cm, observed, conflict, False, 3) == (.25, 1., 3), "last agreement")
    check(distance(test_cm, observed, ~conflict, False, 3) == (1., None, 1), "censoring")
    # Pair order is AB, AC, AD, BC, BD, CD. A short central edge separates AB from CD.
    distances = np.array([1.4, .25, .25, .25, .25, 1.4])
    feasible = [notation(t) for t in trees("ABCD") if margin(paths(t,4), distances, distances)==0]
    check(len(feasible) == 5 and "((A,B),(C,D))" in feasible and "((A,C),(B,D))" not in feasible,
          "four-tip split and arbitrary root")
    for n in (4,5):
        items = list(trees("".join(CODES[:n])))
        check(len(set(map(notation,items))) == (15 if n==4 else 105), "unique trees")
        for t in items:
            p = paths(t,n)
            exact = np.where(p, np.arange(1,2*n-1), np.inf).min(axis=1)
            check(margin(p, exact, exact)==0, "known labelled tree")


def topology(rows):
    for n in (4,5):
        candidates = list(trees("".join(CODES[:n])))
        check(len(candidates)==(15 if n==4 else 105),"tree inventory")
        for panel, seed, test in it.product(("wide","prior","separate"),SEEDS,("first","third","tv")):
            pairs = [r for r in rows if (r["panel"],r["seed"],r["test"])==(panel,seed,test)
                     and r["a"] in NAMES[:n] and r["b"] in NAMES[:n]]
            check(len(pairs)==n*(n-1)//2, "paired distances")
            if any(r["core_conflicts"] for r in pairs):
                yield dict(panel=panel,seed=seed,test=test,tips=n,tree="core_conflict",split="-",
                           left_slack="NA",right_slack="NA",slack="NA")
                continue
            bounds_by_side = []
            for key, sign, edge in (("left",-1,33),("right",1,41)):
                low = np.array([sign*(r[key+"_inside"]-edge) for r in pairs])
                high = np.array([np.inf if r[key+"_outside"]=="censored" else sign*(r[key+"_outside"]-edge)
                                 for r in pairs])
                bounds_by_side.append((low,high))
            for t in candidates:
                path = paths(t,n)
                scores = [margin(path,*b) for b in bounds_by_side]
                splits = {frozenset(s & set("ABCD")) for s in clades(t) if len(s & set("ABCD"))==2}
                split = next("A"+c+"|"+"".join(x for x in "BCD" if x!=c) for c in "BCD"
                             if {frozenset("A"+c),frozenset(set("BCD")-{c})} & splits)
                yield dict(panel=panel,seed=seed,test=test,tips=n,tree=notation(t),split=split,
                           left_slack=round(scores[0],6),right_slack=round(scores[1],6),slack=round(max(scores),6))


def main(src, wide, dest):
    verify()
    synthetic()
    dest.mkdir()
    with np.load(src/"aligned6.npz") as loaded:
        d = dict(loaded)
    for p in (src/"alignment.tsv",src/"burials.tsv",wide/"phasing.tsv"):
        shutil.copyfile(p,dest/p.name)
    selection(d,dest)
    rows = measure(d,wide,dest)
    save(dest/"endpoints.tsv",rows)
    treeset = list(topology(rows))
    save(dest/"trees.tsv",treeset)
    print("Endpoint rows",len(rows),"tree rows",len(treeset))


if __name__ == "__main__":
    main(*(WORK / x for x in sys.argv[1:]))
