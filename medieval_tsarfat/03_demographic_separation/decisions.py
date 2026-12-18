"""Apply the registered criteria, retaining failures next to observed values."""
from records import OUT, read, write


def decisions():
    def rows(name):
        return read(OUT/(name+".tsv"))

    checks = []
    def assess(test, measure, observed, rule, passed):
        checks.append(dict(test=test, measure=measure, observed=observed, criterion=rule, passed=passed))
        return passed

    freq = rows("frequencies")
    main = {r["mode"]: r for r in freq if r["sample"] == "primary"}
    n = int(main["tv"]["sites"])
    ok = assess("frequency", "primary_transversions", n, ">=20000", n >= 20000)
    for mode,minimum in (("all",3),("tv",2)):
        z = float(main[mode]["z"])
        ok &= assess("frequency", mode+"_z", z, f">={minimum}", z>=minimum)
        low = min(float(r["fst"]) for r in freq if r["mode"] == mode)
        ok &= assess("frequency", mode+"_minimum_Fst", low, ">0", low>0)
    matched = {(r["sample"],r["omit_chr"],r["group"]): r for r in rows("sharing")}
    seg = True
    for threshold in (8,12):
        k = "cm"+str(threshold)
        low = min(float(r[k])-float(matched[a,b,"WE"][k]) for (a,b,c),r in matched.items() if c=="EE")
        seg &= assess("segments", f"minimum_EE_minus_WE_cm_at_{threshold}", low, ">0", low>0)
    mismatch = rows("mismatch_checks")
    for mode in ("all","tv"):
        high = max(float(r["difference"]) for r in mismatch if r["mode"]==mode)
        seg &= assess("segments", mode+"_largest_mismatch_contrast", high, "<0", high<0)
    fits, sims = rows("history_fits"), rows("recovery")
    classes = sorted({int(r["closest_class"]) for r in rows("sensitivity")})
    span = max(int(r["latest_G"]) for r in fits)-min(int(r["earliest_G"]) for r in fits)
    worst = min(float(r["correct"]) for r in sims)
    timing = assess("timing", "minimum_recovery", worst, ">=0.8", worst>=.8)
    timing &= assess("timing", "different_preferred_classes", len(classes), "1", len(classes)==1)
    timing &= assess("timing", "support_span_in_generations", span, "<=10", span<=10)
    assess("conclusion", "consistent_segment_excess", seg, "all segment checks", seg)
    assess("conclusion", "frequency_difference", ok, "all frequency checks", ok)
    assess("conclusion", "age_class", timing and ok and seg, "all checks", timing and ok and seg)
    return checks


if __name__ == "__main__":
    write("decisions", decisions())
