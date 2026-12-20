"""Summarize historical opportunities and the stability of repeated pairs."""
FITS = ("late", "wide", "nile")
CODES = dict(scored="s", low_overlap="o", few_peers="p", iteration_limit="i",
             unstable_prediction="u", damage="d")


def panel(rows, fit):
    return [r for r in rows if r["exclude"] == "none" and
            (fit == "nile" or r["region"] != "Nubia") and
            (fit != "late" or float(r["mean_ce"]) >= 1000)]


def annotated(rows):
    """Use exact master identifiers, including one-sided archive annotations."""
    names = {r["master_id"]: r["id"] for r in rows}
    out = {}
    for r in rows:
        for entry in r["family"].split(","):
            fields = entry.strip().split(":")
            if len(fields) == 3 and r["master_id"] in fields[1:] and all(k in names for k in fields[1:]):
                pair = frozenset(names[k] for k in fields[1:])
                degree = fields[0].split()[0]
                if len(pair) != 2 or out.setdefault(pair, degree) != degree:
                    raise ValueError(entry)
    return out


CONTROLS = {
    frozenset(p.split()): label for p, label in [
        ("I11094.AG I11095.AG", "Hesi_sisters"), ("I13869.AG I14904.AG", "Erfurt_first"),
        ("I14850.AG I14853.AG", "Erfurt_second"), ("I14852.AG.TW ROQ7", "Tarrega_Erfurt"),
        ("I33809.TW I33893.TW", "Hvar"), ("I6138.AG I6331.AG", "Kulubnarti_brothers")]
}
PERIODS = ("1-500", "501-850", "851-999", "1000-1399", "1400-1850")
STATUS = {v: k for k, v in CODES.items()}


def era(row):
    y = float(row["mean_ce"])
    return PERIODS[0 if y <= 500 else 1 if y <= 850 else 2 if y < 1000 else 3 if y < 1400 else 4]


def locality(r):
    # Co-located sites and different burial grounds in the same settlement.
    name = r["site"].split(" (")[0]
    for root in ("Viminacium", "Gardun", "Sirmium", "Timacum-Minus", "Trogir", "Zadar",
                 "Sisak", "Stratonikeia", "İznik", "Kulubnarti", "Tarrega"):
        if name.startswith(root):
            return root
    return {"Mursa": "Osijek", "TellQarassa": "Tell Qarassa North"}.get(name, name)


def distance(a, b):
    from math import radians, cos, sin, sqrt, asin
    if "Tell Qarassa North" in (locality(a), locality(b)):
        return "NA"  # The excavation report and AADR disagree on the geographic location.
    x, y, u, v = map(radians, map(float, [a["lat"], a["lon"], b["lat"], b["lon"]]))
    return round(12742*asin(sqrt(sin((x-u)/2)**2+cos(x)*cos(u)*sin((y-v)/2)**2)), 2)


def by_pair(rows):
    return {frozenset((r["id1"], r["id2"])): r for r in rows}


def cohort(rows, countries):
    from collections import Counter
    for c, region in sorted(countries.items()):
        records = [r for r in rows if r["country"] == c]
        good = [r for r in records if r["exclude"] == "none"]
        times = Counter(era(r) for r in good)
        yield dict(region=region, country=c, records=len(records),
                   in_window=sum(r["selection"] != "date" for r in records),
                   primary=sum(bool(r["idx"]) for r in records), eligible=len(good),
                   **{t: times[t] for t in PERIODS})


def measured(fit):
    yield ""
    yield "nested/extra"
    yield "direct"
    if fit != "late":
        yield "repeat"


def spans(text):
    from decimal import Decimal
    for s in text.split(","):
        if s != "none":
            chrom, a, b = s.split(":")
            yield int(chrom), Decimal(a), Decimal(b)


def covers(text, window):
    c, start, end = window
    return any(k == c and a <= start and end <= b for k, a, b in spans(text))


def recurrence(out):
    """Preserve the first stable window even if the later optimum moves."""
    from collections import defaultdict
    from collect import read, HERE
    pilot = HERE.parent/"01_ottoman_palestine/outputs/stability"
    anchors = {}
    for fit in ("pilot", *FITS):
        locations = [pilot] if fit == "pilot" else [out/fit/f for f in measured(fit)]
        for folder in locations:
            draws = defaultdict(list)
            for r in read(folder/"draws.tsv"):
                if r["arm"] == "priority":
                    draws[frozenset((r["id1"], r["id2"]))].append(r["intervals"])
            for key, row in by_pair(read(folder/"pairs.tsv")).items():
                if row["evidence"] == "stable":
                    anchors.setdefault(key, (fit, row["priority_window"]))
                if key not in anchors:
                    continue
                origin, anchor = anchors[key]
                window, = spans(anchor)
                votes = sum(covers(r, window) for r in draws[key])
                baseline = covers(row["baseline"], window)
                a, b = sorted(key)
                yield dict(fit=fit, a=a, b=b, first=origin, anchor=anchor,
                           baseline_covers=int(baseline), draws=len(draws[key]),
                           anchor_votes=votes, repeated=int(baseline and votes >= 11),
                           best_votes=row["priority_votes"], best_window=row["priority_window"],
                           decision=row["evidence"])


def partitions(rows):
    from collections import defaultdict
    groups = defaultdict(list)
    for r in rows:
        groups[r["fit"], r["target"], r["markers"], r["carries_interval"]].append(r)
    for (fit, target, markers, carries), group in groups.items():
        obs = sum(float(r["differences"]) for r in group)
        expect = sum(float(r["expected"]) for r in group)
        yield dict(fit=fit, target=target, markers=markers, carries_interval=carries,
                   chromosomes=len(group), sites=sum(int(r["sites"]) for r in group),
                   observed=obs, expected=round(expect, 4), ratio=round(obs/expect, 6))


def tables(out):
    from collections import Counter, defaultdict
    from itertools import combinations
    from collect import HERE, REGION, read
    rows = read(out/"people.tsv")
    pilot = HERE.parent/"01_ottoman_palestine/outputs"
    previous = {frozenset((r["a"], r["b"])): r["status"] for r in read(pilot/"screen.tsv")}
    earlier = by_pair(read(pilot/"stability/pairs.tsv"))
    source = "pilot"
    coverage = list(cohort(rows, dict(REGION, **{r["country"]: "West" for r in rows if r["region"] == "West"})))
    summary, comparisons, reviews, changes, transitions, errors = [], [], [], [], [], []
    for fit in FITS:
        base = out/fit
        members = panel(rows, fit)
        names = {r["id"]: r for r in members}
        known = annotated(members)
        decisions = by_pair(read(base/"pairs.tsv"))
        union = by_pair(read(base/"nested/union.tsv"))
        extra = by_pair(read(base/"nested/extra/pairs.tsv"))
        direct = by_pair(read(base/"direct/pairs.tsv"))
        repeats = by_pair(read(base/"repeat/pairs.tsv")) if fit != "late" else {}
        all_tests = decisions | extra | direct | repeats
        states = read(base/"status.tsv")
        status = {frozenset((a["id"], b["id"])): STATUS[a["later"][j-i-1]]
                  for (i, a), (j, b) in combinations(enumerate(states), 2)}
        labels = {k: (r["region"], locality(r), era(r), r["assay"]) for k, r in names.items()}
        counts = defaultdict(Counter)
        for a, b in combinations(names, 2):
            key = frozenset((a, b))
            reg, loc, period, assay = labels[a]
            reg2, loc2, period2, assay2 = labels[b]
            scope = ("west_internal" if reg == reg2 == "West" else "east_west" if "West" in (reg, reg2)
                     else "same_locality" if names[a]["site"] == names[b]["site"]
                     else "same_settlement" if loc == loc2 else "different_settlements")
            groups = [("total", "all", "all"), ("scope", scope, "all"),
                      ("regions", *sorted([reg, reg2])), ("eras", *sorted([period, period2], key=PERIODS.index)),
                      ("assays", *sorted([assay, assay2]))]
            if scope == "east_west":
                groups.append(("west_site", reg if reg2 == "West" else reg2, loc if reg == "West" else loc2))
                groups.append(("west_era", period if reg2 == "West" else period2, "West"))
            if "Tell el-Hesi" in (loc, loc2):
                groups.append(("Hesi", "Tell el-Hesi", "sisters" if loc == loc2 else reg2 if loc == "Tell el-Hesi" else reg))
            if key in known:
                groups += [("archive", "all", "all"), ("degree", known[key], "all"),
                           ("archive_region", reg if reg == reg2 else "mixed", "all")]
            u, test = union.get(key, {}), all_tests.get(key, {})
            stable = test.get("evidence") == "stable"
            flags = ["possible", status[key]]
            if u.get("flat_trigger") == "1":
                flags.append("flat")
            if u and u["nested"] != "absent":
                flags.append("nested")
            if key in decisions:
                flags.append("regional")
                if test["joint"] == "1":
                    flags.append("regional_joint")
                if stable:
                    flags.append("regional_stable")
            if test:
                flags.append("examined")
                if test["joint"] == "1":
                    flags.append("joint")
                    if int(test["density_votes"]) >= 11:
                        flags.append("density")
                if stable:
                    flags.append("stable")
            for group in groups:
                counts[group].update(flags)
            if u or key in known or key in CONTROLS or test.get("joint") == "1":
                x, y = names[a], names[b]
                reviews.append(dict(fit=fit, a=a, b=b, control=CONTROLS.get(key, "-"),
                    archive_degree=known.get(key, "-"), scope=scope, site_a=loc, site_b=loc2, km=distance(x, y),
                    mean_ce_a=x["mean_ce"], mean_ce_b=y["mean_ce"], assay_a=assay, assay_b=assay2,
                    review_a=x["review"], review_b=y["review"], status=status[key],
                    flat=u.get("flat_trigger", 0), nested=u.get("nested", "absent"),
                    regional=int(key in decisions), tested_via=test.get("study", "-"),
                    **{v: test.get(v, "NA") for v in ("ratio", "z", "z_tv", "original", "joint",
                         "priority_votes", "density_votes", "evidence")}))
        for (axis, a, b), c in sorted(counts.items()):
            line = dict(fit=fit, axis=axis, a=a, b=b, **{v: c[v] for v in
                        ("possible", *CODES, "flat", "nested", "regional", "regional_joint", "regional_stable",
                         "examined", "joint", "stable", "density")})
            comparisons.append(line)
            if axis == "total":
                markers = read(base/"markers.tsv")
                summary.append(dict(fit=fit, people=len(members), floor=markers[0]["typed_floor"],
                                    markers=sum(int(r["markers"]) for r in markers),
                                    transversions=sum(int(r["transversions"]) for r in markers),
                                    **{k: v for k, v in line.items() if k not in ("fit", "axis", "a", "b")}))
        for kind in ("all", "tv"):
            check = [r for r in read(base/"nested/validation.tsv") if r["markers"] == kind]
            flat, nested = [sum(float(r[k]) for r in check)/len(check) for k in ("flat_rmse", "adaptive_rmse")]
            errors.append(dict(fit=fit, markers=kind, leaves=",".join(r["leaves"] for r in check),
                               mean_flat=round(flat, 8), mean_nested=round(nested, 8),
                               decrease_percent=round(100*(1-nested/flat), 3)))
        totals = Counter()
        for key, before in previous.items():
            before_call = earlier.get(key, {}).get("evidence", "absent")
            after_call = decisions.get(key, {}).get("evidence", "absent")
            totals[before, status[key], before_call, after_call] += 1
            if (before != status[key] or before_call != after_call) and (key in earlier or key in decisions):
                a, b = sorted(key)
                changes.append(dict(before=source, after=fit, a=a, b=b, previous=before_call, current=after_call,
                                    with_diagnostics=all_tests.get(key, {}).get("evidence", "untested")))
        for (s1, s2, old, new), n in sorted(totals.items()):
            transitions.append(dict(before=source, after=fit, status_before=s1, status_after=s2,
                                    call_before=old, call_after=new, pairs=n))
        previous, earlier, source = status, decisions, fit
    return dict(partitions=list(partitions(read(out/"chromosomes.tsv"))),
                coverage=coverage, summary_all=summary, comparisons=comparisons, review=reviews,
                transitions=transitions, changed=changes, prediction=errors, recurrence=list(recurrence(out)))


if __name__ == "__main__":
    from collect import HERE, save
    folder = HERE/"outputs"
    for name, rows in tables(folder).items():
        save(folder/(name+".tsv"), rows)
