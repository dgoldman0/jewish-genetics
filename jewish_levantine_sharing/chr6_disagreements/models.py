"""Combine disjoint fixed counts. No scoring, reorientation or fitted endpoints."""
import csv
from pathlib import Path

OUT = Path(__file__).resolve().parent/"outputs"


def table(name):
    with (OUT/(name+".tsv")).open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


def save(name, rows):
    with (OUT/(name+".tsv")).open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def scenarios():
    records = []
    data = {(r["run"], r["choice"], r["part"]): r for r in table("copy_counts")}
    for trial in ("1", "2", "3"):
        suffix = data[trial, "selected", "remaining"]
        for model in ("selected", "left_swap", "right_swap", "both_swap", "later_R3359"):
            short = model == "later_R3359"
            left = data[trial, "selected" if short else model, "prefix"]
            if short:
                # The three remaining people must fit at every original joint position.
                assert int(left["modern_bad"]) == int(left["t_bad"]) == 0
            mismatch = int(left["modern_bad"])+int(suffix["modern_bad"])
            errors = int(suffix["joint_bad"])+(0 if short else int(left["joint_bad"]))
            records.append(dict(run=trial, model=model, prefix_modern=int(left["typed"]),
                                prefix_modern_bad=int(left["modern_bad"]), prefix_joint=int(left["joint"]),
                                prefix_four_bad="." if short else int(left["joint_bad"]),
                                prefix_three_bad=0 if short else ".", joint_right=int(suffix["joint"]),
                                right_bad=int(suffix["joint_bad"]),
                                all_modern=int(left["typed"])+int(suffix["typed"]), all_modern_bad=mismatch,
                                four_tested=int(suffix["joint"])+(0 if short else int(left["joint"])),
                                four_bad=errors))
    save("models", records)


def stress():
    tags = [r for r in table("tag_reads") if int(r["strict7_h"])]
    # Each observed tag separates every reference copy of TGCGAG from the observed base.
    all_m = int(next(r["modern"] for r in table("patterns") if r["group"] == "ALL"))
    assert all(int(r["modern_alt"]) == (r["modern"] == r["alt"])*all_m for r in tags)
    rows = []
    for group in ("tags", "tags_tv", "six"):
        r, = [t for t in table("support") if t["trim"] == "7" and t["group"] == group]
        assert int(r["read_h"]) == int(r["reads"])
        for unit, field in (("fragments", "reads"), ("sites", "covered")):
            n = int(r[field])
            for q in (.05, .10, .25, .50):
                rows.append(dict(group=group, unit=unit, n=n, assumed_other_fraction=q,
                                 probability_zero=f"{(1-q)**n:.10g}"))
    save("read_sampling", rows)


if __name__ == "__main__":
    scenarios()
    stress()
