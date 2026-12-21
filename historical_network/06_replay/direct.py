"""Score direct observations without admission tests, archived calls or family labels."""
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from itertools import combinations
from multiprocessing import get_context
from pathlib import Path
import sys
import tempfile
import time
import numpy as np

from study import (HERE, OUT, DEPTH, freeze, groups, rank_score, registry, require,
                   save, sources)

SCREEN = ["people", "partition", "calibration", "windows", "direct", "forecast_fixed"]


def chop(p, test, indices, work):
    # Store only the compact medieval records for validation on disjoint sites.
    np.savez(work/"reserved.npz", g=p.g[indices][:, test > 0], part=test[test > 0],
             bp=p.bp[test > 0], ch=p.ch[test > 0], tv=p.tv[test > 0])
    ix = np.flatnonzero(test == 0)
    g = np.empty((len(p.g), len(ix)), "u1")
    for i, row in enumerate(p.g):
        g[i] = row[ix]
    p.g = g
    for name in ("bp", "ch", "cm", "tv", "h", "f", "blk"):
        setattr(p, name, getattr(p, name)[ix])
    p.slices = [(c, int(np.searchsorted(p.ch, c)), int(np.searchsorted(p.ch, c+1))) for c in range(1, 23)]


def windows(p):
    rows = []
    for c, lo, hi in p.slices:
        axis = p.cm[lo:hi]
        for start in range(int(np.ceil(axis[0])), int(np.floor(axis[-1]))-7, 4):
            left, right = lo + np.searchsorted(axis, [start, start+8])
            if left >= right:
                continue
            x, y = int(p.bp[left]), int(p.bp[right-1])
            if any(c == k and x <= b and y >= a for k, a, b in
                   [(6, 25000000, 35000000), (8, 7000000, 13000000)]):
                continue
            rows.append(dict(window=len(rows), chrom=c, start_cm=start, end_cm=start+8,
                             start_bp=x, end_bp=y, left=int(left), right=int(right)))
    return rows


def sums(x, left, right):
    prefix = np.empty(len(x)+1, "d")
    prefix[0] = 0
    np.cumsum(x, dtype="d", out=prefix[1:])
    return prefix[right] - prefix[left]


def local_score(gi, gj, p, calib, i, j, left, right):
    valid = (gi < 3) & (gj < 3)
    diff = (1-(gi.astype("f")-1)*(gj.astype("f")-1))*.5
    ok = np.ones(len(left), bool)
    scores, stats = [], {}
    for name, mask, floor, (base, median, center, noise, scale) in zip(
            ("all", "tv"), (valid, valid & p.tv), (40, 8), calib, strict=True):
        factor = base[i] * base[j] / median
        expected = np.where(mask, p.h.astype("d") * factor, 0.)
        observed = np.where(mask, diff, 0.)
        require(expected.max() < 1, "invalid marker expectation")
        total = expected.sum()
        ratio = observed.sum(dtype="d") / max(total, 1e-9)
        z = (center - ratio/factor) / (scale*np.sqrt(factor/max(total, 1e-9) + noise))
        stats[name+"_n"] = int(mask.sum())
        stats[name+"_z"] = round(float(z), 8)
        stats[name+"_factor"] = factor
        count = sums(mask, left, right)
        delta = sums(expected-observed, left, right)
        var = sums(expected*(1-expected), left, right)
        ok &= (count >= floor) & (var > 0)
        scores.append(delta/np.sqrt(np.maximum(var, 1e-9)))
    local = np.where(ok, (scores[0]+scores[1])*.5, -np.inf)
    if stats["all_n"] < 3000 or stats["tv_n"] < 600:
        local[:] = -np.inf
    return stats, local


def score(task):
    a, b, fraction = task
    p, ids, thin, calib, arrays, hmm, lib = SHARED
    left, right, ch, lo = arrays
    i, j = ids[a], ids[b]
    x, y = p.g[i], p.g[j]
    if fraction != 100:
        x = np.where(thin[a] < fraction/100, x, np.uint8(3))
    s, local = local_score(x, y, p, calib, i, j, left, right)
    bonus = np.zeros(len(left), "f")
    row = dict(origin=a, target=b, retained=fraction, all_n=s["all_n"], tv_n=s["tv_n"],
               all_z=s["all_z"], tv_z=s["tv_z"], windows=int(np.isfinite(local).sum()))
    if row["windows"]:
        result, tracts = hmm.run_pair_hmm_with_raw_audit(
            lib, x, y, p.slices, p.ch, p.cm, p.bp, p.blk, p.f, p.h, p.tv,
            s["all_factor"], s["tv_factor"], s["tv_n"])
        for mode in ("all", "tv"):
            hit = np.zeros(len(left), bool)
            for t in tracts:
                if t["mode"] == mode:
                    hit |= (ch == t["chrom"]) & (np.minimum(lo+8, t["end_cm"]) -
                                                  np.maximum(lo, t["start_cm"]) >= 4)
            bonus[hit] += .5
        k = int(np.argmax(local))
        row.update(llr=result["llr_all"], llr_tv=result["llr_tv"], window=k,
                   local=round(float(local[k]), 8), bonus=float(bonus[k]))
        row["score"] = rank_score(row["local"], row["all_z"], row["tv_z"], row["bonus"])
    else:
        row.update(llr="NA", llr_tv="NA", window="NA", local="NA", bonus="NA", score="NA")
    return row, local, bonus


def forecast(rows, old, wins):
    out = []
    for b in old:
        items = [r for r in rows if r["target"] == b]
        items.sort(key=lambda r: (-float(r["score"]) if r["score"] != "NA" else np.inf, r["origin"]))
        for i, r in enumerate(items):
            valid = r["score"] != "NA"
            win = wins[int(r["window"])] if valid else {}
            out.append(dict(older=b, medieval=r["origin"], rank=i+1 if valid else "NA", score=r["score"],
                            window=r["window"], chrom=win.get("chrom", "NA"),
                            start_cm=win.get("start_cm", "NA"), end_cm=win.get("end_cm", "NA")))
    require(len(out) == 442, "prospective grid")
    return out


def run(cache, out=OUT):
    global SHARED
    start = time.monotonic()
    work = out.parent/"work"
    work.mkdir(exist_ok=True)
    t, files = sources("screen", cache)
    reg = registry(t)
    med, old = groups(reg.people)
    save(out, "people", reg.people)
    ids = {r["person"]: int(r["idx"]) for r in reg.people if r["panel"] != "low_gp"}
    sys.path.insert(0, str(files["measure"].parent))
    import measure
    import records
    require(Path(measure.__file__).resolve() == files["measure"] and
            Path(records.__file__).resolve() == files["records"], "screen imports")
    p = measure.Panel(reg, t, files)
    u = np.random.default_rng(1348).random(len(p.h))
    part = np.select([u < .6, u < .8], [0, 1], default=2).astype("u1")
    save(out, "partition", [dict(role=label, sites=int((part == k).sum()), tv=int(p.tv[part == k].sum()))
                            for k, label in enumerate(("search", "check", "audit"))])
    chop(p, part, [ids[m] for m in med], work)
    calib = measure.calibrate(p, reg, files, out)
    wins = windows(p)
    save(out, "windows", wins)
    arrays = [np.array([r[name] for r in wins]) for name in ("left", "right", "chrom", "start_cm")]
    rng = np.random.default_rng(1190)
    thin = {a: rng.random(len(p.h)) for a in med}
    tasks = [(a, b, 100) for a, b in combinations(med, 2)]
    tasks += [(a, b, f) for f in DEPTH[1:] for a in med for b in med if a != b]
    tasks += [(a, b, 100) for a in med for b in old]
    import stage4a_roman_mediterranean_screen as hmm
    require(Path(hmm.__file__).resolve() == files["model"], "model import")
    print("Scoring", len(tasks), "pairs and masks", len(wins), "windows", flush=True)
    with tempfile.TemporaryDirectory(dir=work) as d:
        hmm.WORK = Path(d)
        SHARED = (p, ids, thin, calib, arrays, hmm, hmm.compile_hmm())
        rows, local, flags = [], [], []
        with ProcessPoolExecutor(4, mp_context=get_context("fork")) as pool:
            for i, (r, v, q) in enumerate(pool.map(score, tasks, chunksize=4), 1):
                rows.append(r)
                local.append(v)
                flags.append(q)
                if i % 500 == 0:
                    print(i, round(time.monotonic()-start, 2), flush=True)
        SHARED = None
    np.savez(work/"scores.npz", local=np.array(local), flags=np.array(flags))
    save(out, "direct", rows)
    save(out, "forecast_fixed", forecast(rows, old, wins))
    freeze(SCREEN, out, "screen_lock")
    print("Assessed", Counter(r["retained"] for r in rows if r["windows"]), flush=True)


if __name__ == "__main__":
    run(Path(sys.argv[1]))
