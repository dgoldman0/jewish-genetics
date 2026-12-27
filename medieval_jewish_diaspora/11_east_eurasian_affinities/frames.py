"""Define geographic comparisons and narrower date checks before allele scoring."""
from itertools import combinations

from prepare import CORE, ERAS

# Secondary comparisons retain neighbouring regions, east-west Mongolia checks, or European controls.
SENSITIVITY = (
    ("Mongolia_East", "Northern_China"),
    ("Mongolia_East", "Baikal"),
    ("Mongolia_East", "Mongolia_West"),
)
CONTEXT = (
    ("Baikal", "Altai_Sayan"), ("Mongolia", "Altai_Sayan"),
    ("Altai_Sayan", "Xinjiang"), ("Xinjiang", "Central_Asia"),
    ("Central_Asia", "Urals_West_Siberia"), ("Urals_West_Siberia", "Pontic_Volga"),
    ("Mongolia", "Carpathian"), ("Northern_China", "Plateau_SW_China"),
    ("Northern_China", "Japan_Korea"), ("Northern_China", "Mainland_SE_Asia"),
    ("Plateau_SW_China", "Nepal"),
)
CHECKS = (
    ("Carpathian", "Shekshovo"), ("Carpathian", "Poland"),
    ("Carpathian", "Western_Europe"), ("Mongolia", "Americas"),
)


def population_counts(rows, x, y):
    def sites(indices):
        return len({(rows[i]["country"], rows[i]["site"]) for i in indices})

    return dict(people_a=len(x), people_b=len(y), sites_a=sites(x), sites_b=sites(y))


def overlap(rows, x, y):
    """Restrict a pair once to the intersection of their date ranges and report retained spans."""
    if x and y:
        dates = [[float(rows[i]["mean_ce"]) for i in group] for group in (x, y)]
        lo = max(min(d) for d in dates)
        hi = min(max(d) for d in dates)
        if lo <= hi:
            x, y = [[i for i in group if lo <= float(rows[i]["mean_ce"]) <= hi]
                    for group in (x, y)]
            if x and y:
                dx = [float(rows[i]["mean_ce"]) for i in x]
                dy = [float(rows[i]["mean_ce"]) for i in y]
                ea, la, eb, lb = min(dx), max(dx), min(dy), max(dy)
                olo, ohi = max(ea, eb), min(la, lb)
                if olo <= ohi:
                    return olo, ohi, ea, la, eb, lb, (x, y)
    return "", "", "", "", "", "", ([], [])


def comparisons(rows):
    tests = [("primary", a, b) for a, b in combinations(CORE, 2)]
    tests += [("sensitivity", a, b) for a, b in SENSITIVITY]
    tests += [("context", a, b) for a, b in CONTEXT]
    tests += [("check", a, b) for a, b in CHECKS]
    for assay in ("capture", "shotgun"):
        for markers in ("transversions", "all"):
            for era in ERAS:
                groups = {}
                for i, r in enumerate(rows):
                    if (r["era"] == era and r["assessment"] == "Pass" and r["assay"] == assay
                            and r["linked"] == "0" and r["aadr_dup"] == "0" and r["aadr_kin"] == "0"
                            and r["low_cov"] == "0"
                            and (markers == "transversions" or r["guard"] == "0")):
                        groups.setdefault(r["region"], []).append(i)
                        if r["subregion"] != "none":
                            groups.setdefault(r["subregion"], []).append(i)
                for kind, a, b in tests:
                    if assay == "shotgun" and kind == "primary":
                        kind = "replication"
                    lo, hi, ea, la, eb, lb, (x, y) = overlap(rows, groups.get(a, []), groups.get(b, []))
                    design = dict(kind=kind, assay=assay, markers=markers, era=era,
                                  a=a, b=b, earliest=lo, latest=hi,
                                  earliest_a=ea, latest_a=la, earliest_b=eb, latest_b=lb,
                                  **population_counts(rows, x, y))
                    yield design, x, y


def date_checks(rows, frames):
    """Inventory shared 500-year bins using only burials with reported range width <= 500 years."""
    def bin_start(i):
        return int(float(rows[i]["mean_ce"]) // 500) * 500

    def studies(indices):
        return {rows[i]["publication"] for i in indices}

    for design, x, y in frames:
        if (design["kind"] not in {"primary", "sensitivity"} or design["assay"] != "capture"
                or design["markers"] != "transversions" or not metadata_ok(design)):
            continue
        nx = [i for i in x if int(rows[i]["date_span"]) <= 500]
        ny = [i for i in y if int(rows[i]["date_span"]) <= 500]
        for start in sorted(set(map(bin_start, nx)) & set(map(bin_start, ny))):
            a, b = [[i for i in group if bin_start(i) == start] for group in (nx, ny)]
            cell = dict(kind="date_check", parent_kind=design["kind"], assay="capture",
                        markers="transversions", era=design["era"], a=design["a"], b=design["b"],
                        bin_start_ce=start, **population_counts(rows, a, b),
                        direct_a=sum(rows[i]["direct_c14"] == "yes" for i in a),
                        direct_b=sum(rows[i]["direct_c14"] == "yes" for i in b),
                        publications_a=len(studies(x)), publications_b=len(studies(y)),
                        shared_publications=len(studies(x) & studies(y)))
            yield cell, a, b


def metadata_ok(cell):
    # In a narrow sensitivity stratum use the same minimum as at a single marker.
    people, sites = (3, 2) if cell["kind"] == "date_check" else (5, 3)
    return min(cell["people_a"], cell["people_b"]) >= people and min(cell["sites_a"], cell["sites_b"]) >= sites
