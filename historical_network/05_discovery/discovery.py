"""Select and audit pairs without using the original position as a target."""
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from multiprocessing import get_context
from pathlib import Path
import tempfile
import time
import sys
import numpy as np

from measure import Panel, calibrate, screens
from records import OUT, Registry, inputs, pair, require, restricted, save


def metadata(reg):
    rows = []
    for a, b in reg.pairs:
        geo, km = reg.geography(a, b)
        x, y = reg.people[a], reg.people[b]
        key = pair(a, b)
        flags = []
        if reg.gap(a, b) > 200:
            flags.append("time")
        if geo == "unknown":
            flags.append("distance")
        if any(r["role"] == "FOCAL_NORWICH" for r in (x, y)):
            flags.append("Norwich")
        if restricted(a) or restricted(b):
            flags.append("damage")
        rows.append(dict(start=a, other=b, scope=reg.scope(a, b), geo=geo, km=round(km, 2),
                         years=reg.gap(a, b), prior_pair=int(key in reg.audited),
                         annotated=int(key in reg.known), original=int(key in reg.original),
                         flags=",".join(flags) or "none"))
    return rows


def select(reg, rows, full, masked):
    z, t, r, v, d = (full[k] for k in ("all_z", "tv_z", "all_r", "tv_r", "drop"))
    ok = full["ok"]
    triggers = {
        "score": (z >= 4) | (t >= 4),
        "low_tv": (v <= .90) & (t >= 2.5),
        "combined": (z >= 3) & (t >= 1.8) & (v <= .945),
        "low_both": (r <= .92) & (v <= .93),
    }
    idx = np.flatnonzero(ok & (d >= 5.5) & (v <= .985))
    take = idx[np.argsort(-d[idx], kind="stable")[:1200]]
    triggers["drop"] = np.zeros(len(z), bool)
    triggers["drop"][take] = True
    groups = {"nearby": [], "distant_high": [], "distant_low": []}
    for i, row in enumerate(rows):
        row["trigger"] = ",".join(k for k, m in triggers.items() if ok[i] and m[i]) or "none"
        row["control"] = "none"
        if not ok[i] or row["annotated"] or row["original"] or row["geo"] != "cross":
            continue
        a, b = reg.pairs[i]
        same = reg.people[a]["country"] == reg.people[b]["country"]
        km = reg.geography(a, b)[1]
        high = full["all_n"][i] >= 10000
        if same and km >= 20 and high:
            groups["nearby"].append(i)
        if not same and km >= 1000:
            groups["distant_high" if high else "distant_low"].append(i)
    rng = np.random.default_rng(1348)
    for tag, idx in groups.items():
        for i in rng.choice(idx, min(200, len(idx)), replace=False):
            rows[i]["control"] = tag
    initial = [i for i, r in enumerate(rows) if ok[i] and
               (r["trigger"] != "none" or r["annotated"] or r["original"] or r["control"] != "none")]
    second = np.flatnonzero(masked["ok"] & (masked["all_z"] >= 4.43) & (masked["tv_z"] >= 2))
    print("Additional screen", len(initial), "withheld score pairs", len(second),
          "eligible", int(ok.sum()), Counter(r["control"] for r in rows), flush=True)
    return initial, set(second)


def classify(s, h):
    good = (s["all_z"] >= 4.43 and s["tv_z"] >= 2 and
            all(h["k1_"+allele+"_gw_"+m] > 0 for m in ("all", "tv") for allele in ("alt", "ref"))
            and not any(restricted(s[k]) for k in ("start", "other")))
    if not good:
        return "none"
    x, y = h["ibd_cm_all"], h["ibd_cm_tv"]
    a, b = h["llr_all"], h["llr_tv"]
    if min(h["tract_k1_alt_all"], h["tract_k1_ref_all"]) >= .15 and (
            (x >= 80 and y >= 25 and a >= 10 and b >= 3.5) or
            (x >= 50 and h["max_tract_all"] >= 20 and h["max_tract_tv"] >= 15 and a >= 8 and b >= 3.5)
            or (x >= 25 and y >= 50 and a >= 5.5 and b >= 8)):
        return "segment"
    return "score"


def fit(task):
    i, mode = task
    p, reg, meta, full, masked, model, lib = CONTEXT
    a, b = reg.pairs[i]
    x, y = p.g[reg.index[a]], p.g[reg.index[b]]
    s = full if mode == "full" else masked
    omitted = set() if mode == "full" else reg.omitted(a, b)
    sections = [sl for sl in p.slices if sl[0] not in omitted]
    if omitted:
        # Global allele and raw inside/outside calculations also use m_all.
        x = x.copy()
        x[np.isin(p.ch, sorted(omitted))] = 3
    row = dict(**meta[i], panel=mode, omitted=",".join(map(str, sorted(omitted))) or "none")
    for k in ("all_n", "tv_n", "all_z", "tv_z", "all_r", "tv_r"):
        row[k] = int(s[k][i]) if k.endswith("_n") else float(s[k][i])
    h, tr = model.run_pair_hmm_with_raw_audit(
        lib, x, y, sections, p.ch, p.cm, p.bp, p.blk, p.f, p.h, p.tv,
        float(s["all_factor"][i]), float(s["tv_factor"][i]), row["tv_n"])
    row["support"] = classify(row, h)
    if row["tv_r"] < .62:
        row["flags"] = ("" if row["flags"] == "none" else row["flags"]+",") + "duplicate"
    for k in ("all_z", "tv_z", "all_r", "tv_r"):
        row[k] = round(row[k], 8)
    row.update(h)
    keep = row["support"] != "none" or row["original"]
    tracts = [dict(start=a, other=b, panel=mode, **t) for t in tr] if keep else []
    require(all(int(t["chrom"]) not in omitted for t in tr), (a, b, "leakage"))
    return i, row, tracts


def discover(reg, panel, files, meta, full, masked, out):
    global CONTEXT
    import stage4a_roman_mediterranean_screen as model
    require(files["model"].resolve() == Path(model.__file__).resolve(), "segment model")
    initial, reduced = select(reg, meta, full, masked)
    scored, tracts = [], []
    with tempfile.TemporaryDirectory(dir=out.parent / "work") as tmp:
        model.WORK = Path(tmp)
        lib = model.compile_hmm()
        CONTEXT = panel, reg, meta, full, masked, model, lib
        with ProcessPoolExecutor(4, mp_context=get_context("fork")) as pool:
            for name in (("full", "held") if any(reg.chroms.values()) else ("full",)):
                indices = initial if name == "full" else sorted(reduced)
                jobs = [(i, name) for i in indices]
                for n, (i, row, ts) in enumerate(pool.map(fit, jobs, chunksize=4), 1):
                    scored.append(row)
                    tracts.extend(ts)
                    if name == "full" and (row["support"] == "segment" or row["original"]) and masked["ok"][i]:
                        reduced.add(i)
                    if n % 400 == 0 or n == len(jobs):
                        print(name, n, "/", len(jobs), round(time.monotonic()-START, 1), flush=True)
        CONTEXT = None
    save(out, "audits", scored, None if scored else ["start", "other", "panel", "support"])
    save(out, "tracts", tracts, None if tracts else ["start", "other", "panel", "mode", "chrom"])
    return scored


def main(cache, out=OUT, starts=None):
    global START
    START = time.monotonic()
    (out.parent / "work").mkdir(exist_ok=True)
    t, files = inputs(cache, dated=starts is not None)
    reg = Registry(t, starts)
    require(reg.pairs, "no same-date or earlier comparisons")
    panel = Panel(reg, t, files)
    calibration = calibrate(panel, reg, files, out)
    search(reg, panel, files, calibration, out)
    return panel, files, calibration


def search(reg, panel, files, calibration, out):
    full, masked = screens(panel, reg, calibration, out)
    meta = metadata(reg)
    print("Global screen complete", round(time.monotonic()-START, 1), flush=True)
    scored = discover(reg, panel, files, meta, full, masked, out)
    print(Counter((r["panel"], r["support"], r["geo"]) for r in scored), flush=True)
    if reg.paths:
        from prediction import evaluate
        evaluate(reg, panel, meta, full, masked, scored, out)
    else:
        from backward import export
        export(reg, meta, full, masked, scored, out)


if __name__ == "__main__":
    main(Path(sys.argv[1]))
