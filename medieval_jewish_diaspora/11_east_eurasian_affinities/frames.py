"""Define geographic comparisons and narrower date checks before allele scoring."""
from itertools import combinations

from prepare import CORE, ERAS

# Secondary comparisons retain neighbouring regions or earlier European controls.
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
    """Restrict a pair once to the intersection of their date ranges."""
    if x and y:
        dates = [[float(rows[i]["mean_ce"]) for i in group] for group in (x, y)]
        lo = max(min(d) for d in dates)
        hi = min(max(d) for d in dates)
        if lo <= hi:
            return lo, hi, [[i for i in group if lo <= float(rows[i]["mean_ce"]) <= hi]
                            for group in (x, y)]
    return "", "", ([], [])


def comparisons(rows):
    tests = [("primary", a, b) for a, b in combinations(CORE, 2)]
    tests += [("context", a, b) for a, b in CONTEXT]
    tests += [("check", a, b) for a, b in CHECKS]
    for assay in ("capture", "shotgun"):
        for markers in ("transversions", "all"):
            for era in ERAS:
                groups = {}
                for i, r in enumerate(rows):
                    if (r["era"] == era and r["assessment"] == "Pass" and r["assay"] == assay
                            and r["linked"] == "0" and (markers == "transversions" or r["guard"] == "0")):
                        groups.setdefault(r["region"], []).append(i)
                for kind, a, b in tests:
                    if assay == "shotgun" and kind == "primary":
                        kind = "replication"
                    lo, hi, (x, y) = overlap(rows, groups.get(a, []), groups.get(b, []))
                    design = dict(kind=kind, assay=assay, markers=markers, era=era,
                                  a=a, b=b, earliest=lo, latest=hi, **population_counts(rows, x, y))
                    yield design, x, y


def date_checks(rows, frames):
    """Inventory every shared 500-year bin in the main capture comparisons."""
    def bin_start(i):
        return int(float(rows[i]["mean_ce"]) // 500) * 500

    def studies(indices):
        return {rows[i]["publication"] for i in indices}

    for design, x, y in frames:
        if (design["kind"] != "primary" or design["markers"] != "transversions"
                or not metadata_ok(design)):
            continue
        for start in sorted(set(map(bin_start, x)) & set(map(bin_start, y))):
            a, b = [[i for i in group if bin_start(i) == start] for group in (x, y)]
            cell = dict(kind="date_check", assay="capture", markers="transversions",
                        era=design["era"], a=design["a"], b=design["b"], bin_start_ce=start,
                        **population_counts(rows, a, b),
                        direct_a=sum(rows[i]["direct_c14"] == "yes" for i in a),
                        direct_b=sum(rows[i]["direct_c14"] == "yes" for i in b),
                        publications_a=len(studies(x)), publications_b=len(studies(y)),
                        shared_publications=len(studies(x) & studies(y)))
            yield cell, a, b


def metadata_ok(cell):
    # In a narrow sensitivity stratum use the same minimum as at a single marker.
    people, sites = (3, 2) if cell["kind"] == "date_check" else (5, 3)
    return min(cell["people_a"], cell["people_b"]) >= people and min(cell["sites_a"], cell["sites_b"]) >= sites
