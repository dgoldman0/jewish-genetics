"""Replay the registered Erfurt tests from tracked block sums with the standard library."""
from collections import Counter, defaultdict
from hashlib import sha256
from math import fsum, isclose, sqrt
import sys

from tables import D, DATES, EU, FILES, HERE, ME, OUT, PL, Q, REFS, SIZES, read


def close(a, b, tolerance=1e-12):
    assert isclose(float(a), float(b), abs_tol=tolerance), (a, b)


def check_inputs():
    manifest = {r["source"]: r for r in read(OUT / "inputs.tsv")}
    for p in FILES:
        r = manifest[str(p.relative_to(HERE.parents[1]))]
        assert sha256(p.read_bytes()).hexdigest() == r["sha256"] and p.stat().st_size == int(r["size_bytes"])
    old = {r["input_id"]: r["sha256"] for r in read(D / "outputs/inputs.tsv")}
    for k in ("2M_snp_manifest","2M_ind","1240K_anno"):
        assert manifest[k]["sha256"] == old["AADR_v66p1_"+k]
    assert manifest["13059_2023_3013_MOESM2_ESM.xlsx"]["sha256"] == \
        "f281d680c8ac54afe7cacaba3a1969150e474ba226b65a129949ce2d41a11e9d"
    assert manifest["115 public rows in roster order, uint8/3 missing"]["sha256"] == \
        "929328a973480af588bcf748c4bd4a0f5306331c99ccd8cf647740da0ecde175"
    roster = read(OUT / "roster.tsv")
    assert Counter(r["group"] for r in roster) == dict(SIZES, paired_SG=3)
    assert len({r["person"] for r in roster}) == 112
    assert len({r["genetic_id"] for r in roster}) == 115
    assert len({r["row_index"] for r in roster}) == 115
    assert {r["person"] for r in roster if r["group"] == "paired_SG"} == {"I14738","I14740","I14847"}
    assert all(r["person"] != "I14852" and r["assessment"] == "Pass" for r in roster
               if r["group"] in (EU,ME,PL,"paired_SG"))
    assert sum(r["restricted_poland"] == "True" for r in roster) == 17
    assert [r["dated"] for r in roster if r["person"] == "PCA0426"] == ["1028-1184 AD (95.4%)"]
    return roster


def check_models():
    old = {r["job_id"]: r for r in read(Q / "qpadm_models.tsv")}
    source_dates = {r["run_id"]: r for r in read(DATES)}
    for row in read(OUT / "conditional_dates.tsv"):
        assert all(v == source_dates[row["run_id"]][k] for k,v in row.items())
    pairs = read(OUT / "model_pairs.tsv")
    assert len(pairs) == 180
    jobs = set()
    for r in pairs:
        passed = []
        for m in ("all","tv"):
            job = r[m+"_job_id"]
            x = old[job]
            assert x["snp_mode"] == m and job not in jobs
            jobs.add(job)
            assert all(r[k] == x[k] for k in ("target","sources","allsnps","n_right"))
            assert all(r[m+"_"+k] == x[k] for k in ("p_value","feasible","weights","ses"))
            passed.append(x["feasible"]=="True" and float(x["p_value"]) >= .05)
            assert r[m+"_passes"] == str(passed[-1])
        assert r["both_pass"] == str(all(passed))
    for r in read(OUT / "model_counts.tsv"):
        selected = [x for x in pairs if x["target"] == r["target"] and x["uses_han"] == r["uses_han"]]
        assert int(r["designs"]) == len(selected)
        for k in ("all_passes","tv_passes","both_pass"):
            assert int(r[k]) == sum(x[k]=="True" for x in selected)
    assert [r["model"] for r in pairs if r["target"]=="Erfurt_EU" and r["both_pass"]=="True"] == [
        "HAN_4way_LevItaSlaHan"]


def jackknife(groups, row, summand):
    counts, totals = [], []
    for group in groups.values():
        counts.append(sum(int(b["sites"]) for b in group))
        totals.append(fsum(summand(b) for b in group))
    size, total = sum(counts), fsum(totals)
    assert (int(row["sites"]), int(row["blocks"])) == (size, len(counts))
    estimate = total / size
    # Independent delete-one calculation, including covariance of the two f4 components.
    var = fsum((size/n - 1) * ((total-x)/(size-n) - estimate)**2
               for n,x in zip(counts,totals)) / len(counts)
    close(estimate,row["f4"])
    close(sqrt(var),row["se"])
    close(estimate/sqrt(var),row["z"],1e-6)


def check_statistics():
    sums = read(OUT / "primary_blocks.tsv")
    rows = read(OUT / "affinities.tsv")
    controls = read(OUT / "polish_control.tsv")
    decisions = read(OUT / "decisions.tsv")
    assert len(rows) == 31*4*2*5 and len(controls) == 62 and len(decisions) == 8
    for mode, n in (("all",830485),("tv",151500)):
        groups = defaultdict(list)
        for b in sums:
            if mode == "all" or b["kind"] == "transversion":
                groups[b["chromosome"], b["start_cm"]].append(b)
        pos, = [r for r in controls if r["variant"] == "primary" and r["mode"] == mode]
        jackknife(groups, pos, lambda b: float(b["polish_control"]))
        assert all(float(r["f4"]) > 0 for r in controls if r["mode"] == mode)
        for ref in REFS:
            sub = [r for r in rows if r["mode"] == mode and r["reference"] == ref]
            variants = {r["variant"] for r in sub}
            assert len(variants) == 31
            for v in variants:
                group = [r for r in sub if r["variant"] == v]
                assert len(group) == 5 and {int(r["sites"]) for r in group} == {n}
                x, = [r for r in group if r["test"] == "EU_ME"]
                y, = [r for r in group if r["test"] == "PL_ME"]
                assert {r["weight"] for r in group if r["test"]=="residual"} == {"0.2","0.31","0.4"}
                for r in group:
                    if r["test"] == "residual":
                        close(float(x["f4"])-float(r["weight"])*float(y["f4"]), r["f4"])
                    close(float(r["f4"])/float(r["se"]),r["z"],1e-6)
                    if v == "primary":
                        if r["test"] == "PL_ME":
                            jackknife(groups, r, lambda b: float(b["pl_me_"+ref]))
                        else:
                            jackknife(groups, r, lambda b: float(b["eu_me_"+ref]) -
                                      float(r["weight"])*float(b["pl_me_"+ref]))
            tests = [r for r in sub if r["test"] == "residual"]
            primary, = [r for r in tests if r["variant"] == "primary" and r["weight"] == "0.31"]
            decision, = [r for r in decisions if r["mode"] == mode and r["reference"] == ref]
            low = min(float(r["z"]) for r in tests)
            cutoff = 0 if ref == "Yoruba" else (2 if mode == "tv" else 3)
            close(low, decision["min_z"])
            close(primary["z"], decision["z"])
            assert str(low > 0 and float(primary["z"]) >= cutoff) == decision["passed"]
    assert {(r["reference"], r["mode"]) for r in decisions if r["passed"] == "False"} == {
        ("Karitiana","all"), ("Karitiana","tv"), ("Papuan","all")}
    assert max(abs(float(r["z"])) for r in read(OUT / "assay_pairs.tsv")) < 1.58


def direct_check(roster):
    """Recompute the primary statistics site by site with a separate allele-count implementation."""
    import numpy as np
    with np.load(HERE / "work/public.npz") as f:
        g, tv = f["g"], f["tv"]
    assert sha256(g.tobytes()).hexdigest() == read(OUT / "inputs.tsv")[-2]["sha256"]
    def freq(group, typed_only=False):
        rows = [i for i,r in enumerate(roster) if r["group"] == group
                and (not typed_only or r["restricted_poland"]=="True")]
        return np.nanmean(np.array([np.where(g[i]==3,np.nan,g[i]*.5) for i in rows]),axis=0)
    import warnings
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", message="Mean of empty slice")
        p = {k:freq(k) for k in SIZES}
        # Each omission must leave at least one call. Evaluate that rule directly by person.
        called = {r["genetic_id"]: g[i]!=3 for i,r in enumerate(roster)}
        groups = {k:{r["genetic_id"] for r in roster if r["group"]==k} for k in (EU,ME)}
        def any_called(keys):
            return np.logical_or.reduce([called[k] for k in keys])
        mask = np.isfinite(freq(PL, True)) & np.logical_and.reduce([np.isfinite(x) for x in p.values()])
        for keys in groups.values():
            mask &= np.sum([called[k] for k in keys],axis=0) >= 2
            mask &= any_called({k for k in keys if not k.endswith(".TW")})
        for a in ("I13869.AG","I14904.AG"):
            for b in ("I14850.AG","I14853.AG"):
                mask &= any_called(groups[EU] - {a,b})
        mask &= any_called({k.replace(".AG",".SG") if k[:-3] in ("I14738","I14740","I14847")
                             else k for k in groups[EU]})
    for r in read(OUT / "affinities.tsv"):
        if r["variant"] != "primary" or r["weight"] != "0.31":
            continue
        keep = mask & tv if r["mode"] == "tv" else mask
        assert keep.sum() == int(r["sites"])
        v = (p[EU] - (.69*p[ME]+.31*p[PL]))*(p["Han"]-p[r["reference"]])
        close(v[keep].mean(), r["f4"])
    print("Independent genotype-level checks passed for all eight primary residuals.")


if __name__ == "__main__":
    roster = check_inputs()
    check_models()
    check_statistics()
    if "--direct" in sys.argv:
        direct_check(roster)
    for ext in ("pdf","png"):
        assert (HERE / "figures" / ("erfurt."+ext)).stat().st_size > 5000
    print("Verified 360 model records, 31 sample sets, 42 block estimates and registered decisions.")
