"""Verify reported models and linked evidence from the compact public tables alone."""
import csv
from collections import Counter
from hashlib import sha256
from math import comb, isclose
from pathlib import Path

HERE = Path(__file__).resolve().parent
OUT = HERE/"outputs"
OLD = HERE.parent/"chr6_reconstruction"
SIX = (100292363, 100317146, 100328198, 100337956, 100353268, 100403514)
H, M = "CTTAGA", "TGCGAG"


def require(test, reason):
    if not test:
        raise ValueError(reason)


def read(path):
    with path.open() as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    require(rows and all(None not in r and None not in r.values() for r in rows), path)
    return rows


def table(name):
    return read(OUT/(name+".tsv"))


def select(name, **params):
    return [r for r in table(name) if all(r[k] == str(v) for k, v in params.items())]


def one(name, **params):
    r, = select(name, **params)
    return r


def check(r, **expected):
    for key, value in expected.items():
        require(r[key] == str(value), (key, value, r))


def frozen():
    files = {r["file"]: r["sha256"] for r in read(HERE/"checksums.tsv")}
    require(set(files) == {p.name for p in OUT.glob("*.tsv")}, "Changed file inventory")
    for name, digest in files.items():
        require(sha256((OUT/name).read_bytes()).hexdigest() == digest, name)
        read(OUT/name)
    original = {r["input"]: r["sha256"] for r in read(OLD/"outputs/inputs.tsv")}
    inputs = table("inputs")
    require(len({r["input"] for r in inputs}) == len(inputs), "Repeated input")
    for r in inputs+table("checkpoints"):
        name, digest = r["input"], r["sha256"]
        require(len(digest) == 64 and int(digest, 16) and int(r["bytes"]) > 0, name)
        if name in original:
            require(original[name] == digest, name)
        if name in ("panel.py", "compare.py", "checksums.tsv", "prior_inputs.tsv"):
            p = OLD/("outputs/inputs.tsv" if name == "prior_inputs.tsv" else name)
            require(sha256(p.read_bytes()).hexdigest() == digest, name)
    check(one("inputs", input="ERR9856820.sra"), bytes=360978694,
          sha256="1131fed35aa38610565d58411b3e0d1d41a9923531d5908c70cb4dbabfd252b6")
    check(one("checkpoints", input="counts.npz"), markers=76928)
    check(one("checkpoints", input="imputed.npz"), markers=796)
    prior = read(OLD/"outputs/samples.tsv")
    require(len(table("samples")) == 2 and all(r in prior and r["build"] == "GRCh37"
                                               for r in table("samples")), "Original samples")
    print(f"Verified {len(files)} compact tables against saved hashes and checked {len(inputs)} source identities.")


def reference():
    for r in table("patterns"):
        c = {s["alleles"]: int(s["copies"]) for s in select("strings", group=r["group"])}
        check(r, copies=sum(c.values()), historical=c[H], modern=c.get(M, 0),
              other=sum(c.values())-c[H]-c.get(M, 0))
        require(int(r["copies"]) == 2*int(r["people"]), r)
    check(one("patterns", group="ALL"), people=2504, copies=5008, historical=1690, modern=29,
          all_het=6, one_each=6)
    check(one("bray"), background=464, complete=461, all_six_heterozygous=7)
    for cohort in ("all", "R3359.SG"):
        eligible = [r for r in table("opportunities") if cohort == "all" or r["fixes"] == cohort]
        require(tuple(int(r["bp"]) for r in eligible[:6]) == SIX, "Not the first six")
        require([r for r in eligible if r["disagrees"] == "1"] == eligible[:6], "Additional disagreement")
        n = len(eligible)
        require(n == (35 if cohort == "all" else 14), "Eligible controls")
        for split in ("pooled", "grid"):
            a = sum(r["grid"] == "original" for r in eligible)
            total = comb(n, 6) if split == "pooled" else comb(a, 3)*comb(n-a, 3)
            for event, starts in (("start", [0]), ("either_end", [0, n-6]), ("any_run", range(n-5))):
                good = sum(split == "pooled" or sum(t["grid"] == "original"
                           for t in eligible[i:i+6]) == 3 for i in starts)
                check(one("exchangeable", cohort=cohort, split=split, event=event),
                      favorable=good, total=total, first_k=1)


def reads():
    prior = read(OLD/"outputs/sequence.tsv")
    diff = [r for r in prior if r["conditional_base"] not in (".", r["modern_phase"])]
    require(tuple(int(r["bp"]) for r in diff) == SIX and len(table("six")) == 6, "Disputed sites")
    tags = table("tag_reads")
    require(len(tags) == len(table("tags")) == 54, "Linked markers")
    for r, src in zip(tags, table("tags")):
        require(all(r[k] == v for k, v in src.items()), r["bp"])
        require(int(r["bp"]) not in SIX and SIX[0] <= int(r["bp"]) <= SIX[-1], r["bp"])
        h, m = int(r["hist_alt"])/1690, int(r["modern_alt"])/29
        require(max(h, m) >= .95 and min(h, m) <= .05, r)
        check(r, hist=r["alt"] if h > m else r["ref"], modern=r["alt"] if m > h else r["ref"])
        if int(r["strict7_h"]):
            require(m == int(r["alt"] == r["modern"]), "Imperfect alternate tag")
    for k, (r, src) in enumerate(zip(table("six"), diff)):
        check(r, bp=SIX[k], hist=H[k], modern=M[k], rsid=src["rsid"], tv=src["tv"],
              strict2_h=r["prior_h"], strict2_m=r["prior_m"],
              canonical=int(M[k]+H[k] in ("CT", "GA")))
        check(src, conditional_base=H[k], modern_phase=M[k], excludes_modern_phase="R3359.SG")
    require(sum(r["raw_2m"] != "." for r in table("six")) == 1, "2M count")
    for r in table("support"):
        key = "strict"+r["trim"]+"_"
        group = r["group"]
        subset = table("six") if group.startswith("six") else tags
        if group.endswith("_tv"):
            subset = [s for s in subset if s["tv"] == "1"]
        if group == "outside_grid":
            subset = [s for s in subset if s["on_prior_grid"] == "0"]
        check(r, positions=len(subset), covered=sum(int(s[key+"h"]) > 0 for s in subset),
              historical=sum(int(s[key+"h"]) for s in subset), modern=0, other=0,
              read_h=r["reads"], read_m=0, mixed=0)
        require(all(int(s[key+"m"])+int(s[key+"other"]) == 0 for s in subset), r)
    for group, n, calls in (("six", 4, 4), ("tags", 18, 22), ("tags_tv", 5, 6), ("outside_grid", 16, 19)):
        check(one("support", trim=7, group=group), covered=n, historical=calls, reads=calls)
    for r in table("read_sampling"):
        q = float(r["assumed_other_fraction"])
        n = int(one("support", trim=7, group=r["group"])["covered" if r["unit"] == "sites" else "reads"])
        check(r, n=n)
        require(isclose(float(r["probability_zero"]), (1-q)**n), r)
    check(one("balance", trim=7, genotype="het", grid="all"), ref=60, alt=57)
    for r in table("tag_checks"):
        if r["excluded"] == "EUR":
            check(r, modern=13, eligible=0, markers=".")
        else:
            check(r, eligible=1, m_reads=0)
            require(int(r["h_reads"]) >= 21, r)
    print("Six genotype contrasts, reference patterns, read support and sampling calculations checked.")


def perturbations():
    jobs = table("imputation_checks")
    require(len(jobs) == 11 and len(table("imputation")) == 66, "GLIMPSE2 jobs")
    for r in jobs:
        records = select("imputation", mode=r["mode"], seed=r["seed"])
        require(tuple(int(s["bp"]) for s in records) == SIX, r["mode"])
        for i, s in enumerate(records):
            a, b, c = [float(s["gp_"+k]) for k in ("hh", "hm", "mm")]
            check(s, dosage_modern=0, hist=H[i], modern=M[i], original_retained=int(a >= .99))
            require(abs(a+b+c-1) <= .002 and abs(float(s["gp_has_modern"])-b-c) < 1e-6, s)
        check(r, focal=6, retained=sum(int(s["original_retained"]) for s in records), with_modern=0,
              control_homo=510, other_tests=12)
    check(one("imputation_checks", mode="original"), retained=6, control_retained=510, other_tests_retained=12)
    for mode in ("strict7", "hide_six", "hide_span"):
        values = sorted(int(t["retained"]) for t in select("imputation_checks", mode=mode))
        require(values == ([1, 1, 1] if mode == "hide_span" else [5, 6, 6]), mode)
    print("All 11 GLIMPSE2 perturbations checked across the six sites and the comparison set.")


def models():
    review = table("toolkit")
    require(len(review) == 72 and all(r["eligible"] == "1" for r in review), "Toolkit coverage")
    for r in review:
        require(abs(sum(float(r[k]) for k in ("continuous", "phase_error", "genuine_boundary",
                                                 "combined", "background_subgroup"))-1) < 1e-5, r)
        if r["view"] == "pooled":
            check(r, preferred="continuous", event="continuous")
    for t in (1, 2, 3):
        baseline = one("copy_counts", run=t, choice="selected", part="remaining")
        check(baseline, joint=256, joint_bad=0, typed=982, modern_bad=2 if t == 2 else 1)
        for model, diff, bad in (("selected", 0, 6), ("left_swap", 13, 6), ("right_swap", 13, 6),
                                 ("both_swap", 0, 0), ("later_R3359", 0, 0)):
            short = model == "later_R3359"
            r = one("copy_counts", run=t, choice="selected" if short else model, part="prefix")
            check(r, typed=30, double_het=13, single_het=0, joint=13, modern_bad=diff, train_n=185,
                  joint_bad=6 if short else bad, t_bad=0)
            if model == "selected":
                check(r, r_bad=6, train_bad=0)
            check(one("models", run=t, model=model), prefix_modern_bad=diff, joint_right=256,
                  prefix_four_bad="." if short else bad, four_tested=256 if short else 269, four_bad=bad,
                  all_modern=1012, all_modern_bad=int(baseline["modern_bad"])+diff)
        for label, nbad in (("selected", 6), ("both_swap", 1)):
            records = select("identical", run=t, choice=label)
            require(len(records) == 52 and sum(int(x["double_het"]) for x in records) == 19, label)
            hits = tuple(int(x["bp"]) for x in records if int(x["r_bad"]))
            require(hits == (SIX if label == "selected" else (100257066,)), label)
            check(one("flanks", run=t, part="identical", choice=label), typed=52, double_het=19,
                  modern_bad=0, joint_bad=nbad, prev_difference=100249106, next_difference=100457411)
        check(one("flanks", run=t, choice="selected", part="left_flank"), typed=245, modern_bad=0,
              r_sites=77, r_bad=11, t_sites=82, t_bad=0)
        check(one("limits", run=t, choice="both_swap", evidence="modern"), first_after=100457411)
        check(one("limits", run=t, choice="both_swap", evidence="joint"), first_after=100494186)
        for label, n, exact, ext in (("modern", 29, 0, 3), ("historical", 1690, 60, 139)):
            check(one("extension", run=t, pattern=label, side="right", n=10), copies=n,
                  whole_block=exact, selected=ext)
    print("Three copy assignments per model, flanking constraints and toolkit views verified.")


if __name__ == "__main__":
    frozen()
    reference()
    reads()
    perturbations()
    models()
