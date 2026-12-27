"""Run the toolkit's aligned partner scan and one backward step."""
import csv
import json
from collections import Counter
from multiprocessing import get_context
import re
import shutil
import subprocess
import sys

import numpy as np

from prepare import HIST, MODERN, GRIDS
from register import WORK, OUT, PREP, GND, digest, read, record, save, table
from profile_inputs import unpack
from profile_scores import Grid

ROOT = WORK/"backward"
BUNDLE, REF, READY = ROOT/"bundle", ROOT/"reference", ROOT/"prepared"
TOOL = GND/"tools/experimental/profile_scan.py"
PROTOCOL = ROOT/"protocol.json"
PANEL = OUT/"strata.tsv"
PILOT = dict(profile="B0127", partner="B0159", seed="S13202", grid="BB", window="W0253")


def toolkit(action, out, *params):
    cmd = [sys.executable, "-B", TOOL, action, "--out", out]
    if action != "prepare":
        cmd += ["--prepared", READY]
    print(action, out.name, flush=True)
    subprocess.run(cmd+list(params), check=True)


def strata(samples, g):
    result = []
    for s, x in zip(samples, g):
        name = s["sample"]
        years = re.match(r"(\d+)(?:-(\d+))?", s["full_date"])
        a, b = int(years[1]), int(years[2] or years[1])
        assert a <= b and "CE" in s["full_date"]
        mid = (a+b)/2
        cat = ("early" if mid < 1000 else "late" if mid < 1400 else "ottoman")
        place = s["site"].split(" (")[0]
        place = "Tarrega" if name.startswith("ROQ") else place
        country = {"Erfurt": "Germany", "Norwich": "England", "Tarrega": "Spain",
                   "Zaflah": "Yemen", "Kulubnarti 21-S-46": "Sudan", "Sidon": "Lebanon",
                   "Chhim": "Lebanon", "Ej-Jaouze Tombs": "Lebanon", "Tell Masaikh": "Syria",
                   "TellQarassa": "Syria", "Tell el-Hesi": "Palestine"}[place]
        group = {"western": "Medieval_Jewish", "eastern": "Levant", "focal": "Levant"}.get(s["role"], s["role"])
        result.append(dict(genetic_id=s["graph_id"], master_id=name.split(".")[0], group=group,
                           period=cat, country=country, assay=s["assay"], site=place,
                           coverage="high" if (x < 3).mean() >= .4 else "low",
                           early_ce=a, late_ce=b, called=(x < 3).sum(),
                           heterozygotes=(x == 1).sum()))
    return result


def build():
    BUNDLE.mkdir(parents=True, exist_ok=True)
    REF.mkdir(exist_ok=True)
    params = json.loads(TOOL.with_name("backward-snowball-v1.json").read_text())
    params["chronology"] = "strict"
    PROTOCOL.write_text(json.dumps(params, sort_keys=True)+"\n")
    samples = read(OUT/"samples.tsv")
    d = dict(np.load(HIST))
    assert d["ids"].tolist() == [s["sample"] for s in samples]
    g = d["g"]
    panel = strata(samples, g)
    save(PANEL, panel)
    shutil.copyfile(PANEL, BUNDLE/"panel.tsv")
    snp = BUNDLE/"markers.snp"
    with snp.open("w") as f:
        for i, (c, cm, bp, a, b) in enumerate(zip(d["chrom"], d["cm"], d["bp"], d["a1"], d["a2"])):
            f.write(f"m{i} {c} {float(cm)/100:.11f} {bp} {chr(a)} {chr(b)}\n")
    h = digest(snp)
    padded = np.pad(g, ((0, 0), (0, -g.shape[1] % 4)), constant_values=3)
    packed = np.bitwise_or.reduce(padded.reshape(len(g), -1, 4) << np.array([6, 4, 2, 0], "u1"), axis=2)
    assert np.array_equal(g, unpack(packed, np.arange(g.shape[1])))
    np.savez(BUNDLE/"panel.npz", snp_sha256=h, genetic_id=[r["genetic_id"] for r in panel], packed_mat=packed)
    model = dict(np.load(PREP/"map.npz"))
    sites = np.load(PREP/"both_arrays.npy")
    np.savez(REF/"map.npz", snp_sha256=h, array_sites=sites, **model)
    modern = dict(np.load(MODERN))
    assert np.isin(modern["AA_loc"], sites).all() and np.isin(modern["BB_loc"], sites).all()
    people = read(OUT/"modern.tsv")
    for grid in GRIDS:
        prev = np.load(PREP/("BB.npz" if grid == "BB" else "AA.npz"))
        loc, i, j = np.intersect1d(prev["loc"], modern[grid+"_loc"], return_indices=True, assume_unique=True)
        ids = [r["id"] for r in people if r["grid"] == grid]
        calls = modern[grid][:, j]
        print(grid, calls.shape, "coverage", round((calls < 3).mean(), 4), flush=True)
        np.savez(REF/(grid+".npz"), snp_sha256=h, ids=ids, loc=loc, p=prev["p"][i], g=calls)
    shutil.copyfile(PREP/"windows.tsv", REF/"windows.tsv")
    toolkit("prepare", READY, "--reference", REF, "--bundle", BUNDLE, "--build", "GRCh37")
    save(OUT/"backward_inputs.tsv", [record(p, p.name, src) for p, src in [
        (snp, "Study map derived from the AADR allele and historical network 18 genetic maps"),
        (PREP/"all.tsv", "Historical network 18 modern starts, BB only"),
        (PROTOCOL, "backward-snowball-v1 using strict chronology")]])


def queries(folder, starts):
    profiles = sorted(set(r["profile"] for r in starts))
    save(folder/"profiles.tsv", [dict(profile=i, person=i, kind="observed") for i in profiles])
    save(folder/"starts.tsv", starts, ["profile", "seed", "grid", "partner", "window"])
    arr = np.full((len(profiles), len(np.load(REF/"map.npz")["q"])), 3, "u1")
    lookup = {p: i for i, p in enumerate(profiles)}
    for grid in GRIDS:
        data = np.load(REF/(grid+".npz"))
        calls, loc = data["g"], data["loc"]
        for j, who in enumerate(data["ids"]):
            if who in lookup:
                arr[lookup[who], loc] = calls[j]
    np.savez(folder/"calls.npz", snp_sha256=digest(BUNDLE/"markers.snp"), profile=profiles, calls=arr)


def windows():
    return {r["window"]: r for r in read(READY/"windows.tsv")}


def pilot():
    d = dict(np.load(HIST))
    w = windows()
    model = np.load(READY/"model.npz")
    tv, q = model["tv"], model["q"]
    assert len(w) == 813
    people = read(OUT/"modern.tsv")
    coverage, per_row = [], []
    for grid in GRIDS:
        obj = Grid(READY, json.loads((READY/"manifest.json").read_text())["grids"][grid], w)
        loc = obj.loc
        if grid == "BB":
            x = np.full(len(q), 3, "u1")
            x[loc] = obj.g[obj.index[PILOT["profile"]]]
            nominated = list(obj.nominate(x, w, tv))
            assert any(r["window"] == PILOT["window"] and r["partner"] == PILOT["partner"] for r in nominated)
        masks = (d["g"][:, loc] < 3) & (q[loc] >= .05) & (q[loc] <= .95)
        # Individual window coverage before resolving the modern pair.
        def count(calls, least):
            ok = np.zeros(len(calls), int)
            for l, m, h in obj.bounds.values():
                both = np.ones(len(calls), bool)
                for sl in (slice(l, m), slice(m, h)):
                    both &= (calls[:, sl].sum(1) >= least) & (calls[:, sl][:, tv[loc[sl]]].sum(1) >= 5)
                ok += both
            return ok
        for label, names, hits in (
            ("history", [r["genetic_id"] for r in read(PANEL)], count(masks, 25)),
            ("modern", obj.ids, count(obj.g < 3, 50))):
            main = {r["genetic_id"] for r in read(PANEL) if r["group"] in ("Medieval_Jewish", "Levant")}
            for name, n in zip(names, hits):
                if label == "history":
                    per_row.append(dict(grid=grid, sample=name, adequate_windows=n))
                if label == "modern" or name in main:
                    assert n > 0, (grid, label, name)
            print(grid, label, "zero coverage", [n for n, h in zip(names, hits) if not h])
            coverage.append(dict(grid=grid, sample=label, participants=len(names), markers=len(loc),
                                 min_windows=min(hits), median_windows=np.median(hits), max_windows=max(hits)))
        assert len(obj.ids) == sum(p["grid"] == grid for p in people)
    save(OUT/"feasibility.tsv", coverage)
    save(OUT/"historical_coverage.tsv", per_row)
    queries(ROOT/"pilot", [PILOT])
    toolkit("scan", ROOT/"positive", "--queries", ROOT/"pilot", "--protocol", PROTOCOL)
    entries = read(ROOT/"positive/entries.tsv")
    save(OUT/"control.tsv", entries)
    found = {r["person"] for r in entries if int(r["kept"])}
    assert {"SB604.SG", "SB676.SG"} <= found, found
    print("Feasibility passed", sorted(found), flush=True)


if __name__ == "__main__":
    for action in sys.argv[1:]:
        {"build": build, "pilot": pilot}[action]()
