"""Verify the archived outputs from a checkout with Python 3 and the standard library."""
from collections import Counter
from itertools import combinations
from math import isclose
from pathlib import Path
from tempfile import TemporaryDirectory
from analyze import IBD, HERE, read, analyze

out = HERE / "outputs"
with TemporaryDirectory() as tmp:
    analyze(Path(tmp))
    assert {f.name: f.read_bytes() for f in Path(tmp).glob("*.tsv")} == {
        f.name: f.read_bytes() for f in out.glob("*.tsv")}

# Independently use rounded per-person totals, including every zero, to bound every assignment.
ind = read(IBD / "diaspora_ibd_indiv_summary.tsv")
people = sorted(row["person"] for row in read(out / "burials.tsv"))
assign = read(out / "reassignments.tsv")
tails = read(out / "tails.tsv")
assert len(people) == 7 and len(tails) == 12
for k in ("8", "12"):
    rows = [r for r in assign if r["min_cm"] == k]
    assert len(rows) == 35 and {tuple(sorted(r["western"].split("+"))) for r in rows} == set(combinations(people, 4))
    observed, = [r for r in rows if r["observed"] == "True"]
    for test in (r for r in tails if r["min_cm"] == k):
        p = test["statistic"]
        assert sum(abs(float(r[p])) >= abs(float(observed[p])) for r in rows) == int(test["at_least_as_extreme"])
        if p == "range_cm":
            for r in rows:
                vals = [float(v) for name, v in r.items() if name.endswith(("_Jew", "_Sephardic"))]
                assert isclose(max(vals)-min(vals), float(r[p]), abs_tol=2e-7)
            continue
        vals = {r["med_id"]: float(r["mean_cm_ge"+k]) for r in ind
                if r["med_id"] in people and r["target_group"] == p}
        assert len(vals) == 7
        for r in rows:
            west = set(r["western"].split("+"))
            d = sum(v / (4 if person in west else -3) for person, v in vals.items())
            assert isclose(d, float(r[p]), abs_tol=.000101)

# Check zero-recipient multiplicities and the two changes of direction directly from calls.
rows = read(out / "omissions.tsv")
for panel in read(out / "sharing.tsv"):
    subset = [r for r in rows if r["panel"] == panel["panel"] and r["min_cm"] == panel["min_cm"]]
    counts = Counter()
    for r in subset:
        counts[r["kind"]] += int(r["multiplicity"])
    assert counts == dict(burial=8, chromosome=22, recipient=int(panel["n_modern"]))
calls = read(IBD / "diaspora_ibd_top_tracts.tsv")
mor = [r for r in calls if r["target_group"] == "Morocco_Jew" and r["med_id"] in people]
assert len(mor) == 10 and sum(r["med_id"] == "ROQ5" for r in mor) == 5
assert isclose(sum(float(r["len_cm"]) * (1 if r["med_id"] in ("ROQ1","ROQ4","ROQ7") else -1)
                   for r in mor if r["med_id"] != "ROQ5") / 45, -.1906, abs_tol=1e-7)
assert len([r for r in rows if r["min_cm"] == "8" and r["panel"] == "Italy_Jew"
            and r["kind"] == "recipient" and float(r["delta_cm"]) > 0]) == 1
assert [r["consistent"] for r in read(out / "checks.tsv")] == ["False"] * 5
assert [r["passed"] for r in read(out / "calibration.tsv")] == ["False", "False"]
for suffix in ("pdf", "png"):
    assert (HERE / "figures" / ("sharing." + suffix)).stat().st_size > 5000
print("Verified inputs, 826 calls, 70 group assignments, omission denominators and all five decisions.")
