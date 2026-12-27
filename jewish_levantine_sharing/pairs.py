"""Resolve historical pairs at the same modern start, with array-independent controls."""
from collections import defaultdict
from itertools import product
import shutil
import subprocess
import sys

import numpy as np
from backward import BUNDLE, PANEL, ROOT, TOOL
from prepare import old
from register import OUT, PREP, read, save, digest, table, record

CHECK = ROOT/"pairs"
COUNTRIES = {"Italy", "Spain", "Portugal", "France", "Germany", "Albania", "Montenegro",
             "Croatia", "Greece", "North Macedonia", "Bulgaria", "Serbia", "Turkey",
             "Armenia", "Lebanon", "Syria", "Tunisia", "Algeria"}


def compare():
    group = {r["genetic_id"]: r["group"] for r in read(PANEL)}
    hits = defaultdict(lambda: defaultdict(list))
    info = {}
    for r in read(OUT/"entries.tsv"):
        if int(r["kept"]):
            hits[r["seed"]][group[r["person"]]].append(r["person"])
            info[r["seed"]] = r
    tests = []
    def add(seed, category, a, b):
        r = info[seed]
        tests.append(dict(category=category, seed=seed, first=a, second=b,
                          **{k: r[k] for k in ("profile", "partner", "window", "grid", "chrom",
                                               "start_bp", "end_bp", "start_cm", "end_cm")}))
    for k, groups in hits.items():
        for a, b in product(groups["Medieval_Jewish"], groups["Levant"]):
            add(k, "primary", a, b)
        if info[k]["window"] == "W0253" and info[k]["profile"] == "B0127" and info[k]["partner"] == "B0159":
            add(k, "Norwich", "SB604.SG", "SB676.SG")
    seen = set()
    for r in read(OUT/"extensions.tsv"):
        if r["already"] == "0":
            add(r["seed"], "new", r["origin"], r["target"])
        if (r["origin"], r["target"]) == ("ROQ2", "SB676.SG") and r["window"] not in seen:
            seen.add(r["window"])
            add(r["seed"], "Tarrega_Norwich", r["origin"], r["target"])
    save(OUT/"comparisons.tsv", tests)
    return tests


def validation_bundle():
    CHECK.mkdir(exist_ok=True)
    participants = read(PANEL)
    keep = {r["id"]: r["individual"] for r in table("unlinked")}
    excluded = {r["master_id"] for r in participants}
    candidates = []
    for r in read(PREP/"quality.tsv"):
        name = r["id"]
        if (name in keep and keep[name] not in excluded and name.split(".")[0] not in excluded
            and r["exclude"] == "none" and r["role"] == "BG_HISTORICAL"
            and r["country"] in COUNTRIES and int(r["snps1240k"]) >= 400000):
            candidates.append(dict(r, individual=keep[name]))
            excluded.add(keep[name])
    assert all(r["build"] == "GRCh37" and r["release"].lower() == "pass" for r in candidates)
    print("Peer candidates", len(candidates), flush=True)
    assert len(candidates) > 50
    with np.load(old.MJ_PACKED_2M) as data:
        lookup = data["genetic_id"].astype(str).tolist()
        ix = [int(r["idx"]) for r in candidates]
        assert [lookup[i] for i in ix] == [r["id"] for r in candidates]
        background = data["packed_mat"][ix]
    with np.load(BUNDLE/"panel.npz") as z:
        full = np.vstack((z["packed_mat"], background))
    snp = CHECK/"markers.snp"
    shutil.copyfile(BUNDLE/"markers.snp", snp)
    roster = [dict(genetic_id=r["genetic_id"], master_id=r["master_id"], focal=1) for r in participants]
    roster += [dict(genetic_id=r["id"], master_id=r["individual"], focal=0) for r in candidates]
    save(CHECK/"panel.tsv", roster)
    np.savez(CHECK/"panel.npz", packed_mat=full, genetic_id=[r["genetic_id"] for r in roster],
             snp_sha256=digest(snp))
    save(OUT/"peer_candidates.tsv", candidates)
    save(OUT/"peer_inputs.tsv", [record(PREP/"quality.tsv", "quality.tsv", "Historical network 18, AADR v66.p1")])


def validate():
    tests = compare()
    validation_bundle()
    targets, spans = set(), set()
    for r in tests:
        a, b = sorted([r["first"], r["second"]])
        targets.add((a, b))
        spans.add((a, b, r["chrom"], r["start_cm"], r["end_cm"]))
    save(CHECK/"targets.tsv", [dict(a=a, b=b) for a, b in sorted(targets)])
    fields = ["a", "b", "chrom", "start_cm", "end_cm"]
    save(CHECK/"spans.tsv", [dict(zip(fields, s)) for s in sorted(spans)])
    subprocess.run([sys.executable, "-B", TOOL.with_name("stage2_validate.py"),
                    "--bundle", CHECK, "--out", CHECK/"audit", "--pairs-tsv", CHECK/"targets.tsv",
                    "--pair-windows", CHECK/"spans.tsv", "--workers", "6",
                    "--peer-exclude-col", "focal=1", "--het-policy", "reject"], check=True)
    for name in ("peers", "validation_summary", "tracts", "substitutions"):
        shutil.copyfile(CHECK/"audit"/(name+".tsv"), OUT/(name+".tsv"))


if __name__ == "__main__":
    validate()
