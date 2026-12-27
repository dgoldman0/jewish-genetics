"""Freeze public comparison groups from metadata alone, before any regional allele comparison."""
from collections import Counter, defaultdict
from pathlib import Path
import argparse
import json
import re

from common import (OUT, POLAND, PREVIOUS, REGISTRY, RELEASE, STUDY08, WINDOWS,
                    digest, read, record, require, write)

CORE = ("Baikal", "Amur_Primorye", "Mongolia", "Northern_China")
BENCHMARK = ("Poland", "Shekshovo", "Western_Europe", "Americas")
ERAS = ("before_3000_BCE", "3000_1001_BCE", "1000_BCE_399_CE", "400_1249_CE")
DATE_SPAN = re.compile(r"^(\d+)\s*(?:cal)?(BCE|CE)?\s*-\s*(\d+)\s*(?:cal)?(BCE|CE)$", re.I)
LAB_CODE = re.compile(r"\b(?:GrM|OxA|PSUAMS|UCIAMS|MAMS|Poz|BA|TERRA|Beta|UBA|IAAA|Le)-[A-Za-z0-9-]+")
FAM_LINK = re.compile(r"^([0-9.]+)d[^:]*:([^:]+):([^:]+)$")
DUP_SUFFIX = re.compile(r"(?:^|[-_])dup$", re.I)


def role(region):
    if region in CORE:
        return "primary"
    return "comparison" if region in BENCHMARK else "context"


def parse_date_span(raw, mean_ce):
    head = raw.split("[")[0].split("(")[0].strip()
    m = DATE_SPAN.match(head)
    require(m is not None, f"Unparsed burial date range: {raw}")
    a, ea, b, eb = int(m.group(1)), m.group(2), int(m.group(3)), m.group(4)
    ea, eb = (ea or eb).upper(), eb.upper()
    # AADR has 13 same-era BCE/CE suffix typos whose mean_ce carries the true sign.
    if ea == eb and ((ea == "CE" and a > b and mean_ce < 0)
                     or (ea == "BCE" and a < b and mean_ce > 0)):
        ea = eb = "BCE" if ea == "CE" else "CE"
    lo = -a if ea == "BCE" else a
    hi = -b if eb == "BCE" else b
    require(lo <= hi, f"Reversed burial date range: {raw}")
    return hi - lo


def prune_components(rows, edges, key_fn):
    """Keep one deterministic representative per connected component and return secondary IDs."""
    by_gid = {r["genetic_id"]: r for r in rows}
    seen, dropped = set(), set()
    for start in sorted(edges):
        if start in seen:
            continue
        comp, stack = [], [start]
        seen.add(start)
        while stack:
            u = stack.pop()
            comp.append(u)
            for v in edges[u]:
                if v not in seen:
                    seen.add(v)
                    stack.append(v)
        comp.sort(key=lambda gid: key_fn(by_gid[gid]))
        dropped.update(comp[1:])
    return dropped


def flag_duplicates_and_kin(cohort, profiles):
    """Flag AADR -Dup labels, shared direct-C14 site duplicates, and <=2.5d family links per assay."""
    for r in cohort:
        r["aadr_dup"] = int(bool(DUP_SUFFIX.search(profiles[r["genetic_id"]]["aadr_group"])))
        r["aadr_kin"] = 0
    for assay in ("capture", "shotgun", "twist"):
        pool = [r for r in cohort
                if r["assay"] == assay and r["assessment"] == "Pass"
                and not r["linked"] and not r["aadr_dup"]]
        lab_groups = defaultdict(list)
        for r in pool:
            if r["direct_c14"] == "yes":
                for lab in set(LAB_CODE.findall(profiles[r["genetic_id"]]["date_raw"])):
                    lab_groups[(r["country"], r["site"], lab)].append(r["genetic_id"])
        dup_edges = defaultdict(set)
        for members in lab_groups.values():
            if len(members) > 1:
                for a in members:
                    for b in members:
                        if a != b:
                            dup_edges[a].add(b)
        extra_dup = prune_components(pool, dup_edges, lambda r: (r["date_span"], r["genetic_id"]))
        for r in pool:
            if r["genetic_id"] in extra_dup:
                r["aadr_dup"] = 1
        clean = [r for r in pool if not r["aadr_dup"]]
        by_mid = {r["master_id"]: r["genetic_id"] for r in clean}
        kin_edges = defaultdict(set)
        for r in clean:
            raw = profiles[r["genetic_id"]]["family_raw"]
            if raw in {"", ".."}:
                continue
            for token in raw.split(","):
                m = FAM_LINK.match(token.strip())
                if m and float(m.group(1)) <= 2.5:
                    a, b = m.group(2).strip(), m.group(3).strip()
                    if a in by_mid and b in by_mid and a != b:
                        ga, gb = by_mid[a], by_mid[b]
                        kin_edges[ga].add(gb)
                        kin_edges[gb].add(ga)
        pruned = prune_components(
            clean, kin_edges,
            lambda r: (r["direct_c14"] != "yes", r["date_span"], r["genetic_id"]),
        )
        for r in clean:
            if r["genetic_id"] in pruned:
                r["aadr_kin"] = 1


def region(row, year, baseline):
    if row["genetic_id"] in baseline:
        return baseline[row["genetic_id"]]
    p, nation = row["primary_panel"], row["country"]
    if p == "americas" and row["in_aadr"] == "yes":
        return "Americas"
    if p == "medieval_nw_europe" and nation in {"France", "United Kingdom", "Netherlands", "Belgium"}:
        return "Western_Europe"
    if p == "carpathian_migration" and nation in {"Hungary", "Austria", "Slovakia"} and year >= 400:
        return "Carpathian"
    if p == "pontic_volga_steppe_ba":
        return "Pontic_Volga"
    if p == "xinjiang":
        return "Xinjiang"
    if p in {"dulan", "east_asia_tibet_sw"}:
        return "Plateau_SW_China"
    if p == "south_asia_himalayas" and nation == "Nepal":
        return "Nepal"
    if p == "mainland_se_asia":
        return "Mainland_SE_Asia"
    if p not in {"east_asia_plains_ne_jp_kr", "siberia_far_east", "central_asia_bmac_steppe",
                 "xiongnu_mongolia", "iron_age_kazakhstan", "steppe_altai"}:
        return None
    if nation == "Mongolia":
        return "Mongolia"
    if nation in {"Japan", "Republic of Korea"}:
        return "Japan_Korea"
    if nation in {"Kazakhstan", "Kyrgyzstan", "Uzbekistan", "Tajikistan", "Turkmenistan", "Afghanistan"}:
        return "Central_Asia"
    if row["lat"] in {"", ".."} or row["lon"] in {"", ".."}:
        return None
    lat, lon = float(row["lat"]), float(row["lon"])
    if nation == "Russia" and 49 <= lat < 57 and 100 <= lon < 113:
        return "Baikal"
    if nation in {"China", "Russia"} and 42 <= lat < 55 and 120 <= lon < 142:
        return "Amur_Primorye"
    if nation == "China" and 33 <= lat < 42 and 105 <= lon < 125:
        return "Northern_China"
    if nation in {"Russia", "China"} and 45 <= lat < 56 and 80 <= lon < 100:
        return "Altai_Sayan"
    if nation == "Russia" and 50 <= lat < 60 and 60 <= lon < 80:
        return "Urals_West_Siberia"
    return None


def enroll(release):
    sources = []
    for name, sha in REGISTRY.items():
        item = record(release / name, name, "genetic-networks/" + RELEASE)
        require(item["sha256"] == sha, f"Changed release input {name}")
        sources.append(item)
    rows = read(release / "context/merged/historical_profiles.tsv")
    profiles = {r["genetic_id"]: r for r in rows}
    require(len(rows) == len(profiles) == len({r["master_id"] for r in rows}) == 13955, "Network identities")
    counts = read(release / "counts.tsv")
    require(len([r for r in counts if r["role"] == "main"]) == 43, "Primary panel count")
    with (release / "merged.jsonl").open() as f:
        require(json.loads(next(f))["build"] == "GRCh37", "Reference build")
        persons, linked = {}, set()
        for line in f:
            r = json.loads(line)
            if r["kind"] == "person":
                require(r["id"] not in persons, "Repeated historical person")
                persons[r["id"]] = r
            elif r["kind"] == "link":
                linked.update((r["a"], r["b"]))
    require(persons.keys() == profiles.keys(), "Roster and graph disagree")
    overrides = {}
    for r in read(release / "context/merged/date_overrides.tsv"):
        require(r["release"] == REGISTRY["merged.jsonl"] and r["kind"] == "burial", "Date overrides")
        early, late = int(r["early"]), int(r["late"])
        require(early <= late, f"Reversed override {r['person']}")
        overrides[r["person"]] = ((early + late) / 2, late - early)
    require(len(overrides) == 15 and overrides.keys() <= profiles.keys(), "Burial date overrides")
    baseline = {r["id"]: {"Poland": "Poland", "Ivanovo": "Shekshovo"}[r["group"]] for r in read(POLAND)
                if r["selected"] == "True" and r["group"] in ("Poland", "Ivanovo")}
    require(len(baseline) == 34 and baseline.keys() <= profiles.keys(), "Study 05 groups")
    sources.append(record(POLAND, "05_eastern_routes/outputs/roster.tsv", "jewish-genetics"))
    for name in ("run_af_audit.py", "outputs/inputs.tsv", "outputs/window_summary_modern.tsv",
                 "outputs/top_eas_loci_gh272.tsv", "outputs/window_summary_medieval.tsv"):
        sources.append(record(PREVIOUS / name, str(PREVIOUS.name) + "/" + name, "jewish-genetics/" + STUDY08))
    cohort, decisions = [], Counter()
    for key, r in sorted(profiles.items()):
        person = persons[key]
        require(person["master_id"] == r["master_id"], f"Changed identity {key}")
        date, span = overrides[key] if key in overrides else (float(r["mean_ce"]), None)
        if not -10000 <= date < 1250:
            decisions["outside_time_range"] += 1
            continue
        group = region(r, date, baseline)
        if not group:
            decisions["outside_geographic_design"] += 1
            continue
        status = person.get("archive_assessment", "")
        if status not in {"Pass", "PROVISIONAL_PASS"}:
            decisions["archive_review"] += 1
            continue
        assay = {"1240k": "capture", "shotgun": "shotgun", "twist1.4m": "twist"}.get(person["assay"].lower())
        if not assay:
            decisions["mixed_or_other_assay"] += 1
            continue
        if not r["site"] or r["site"] == "..":
            decisions["site_missing"] += 1
            continue
        if span is None:
            span = parse_date_span(r["date_raw"], date)
        subregion = "none"
        if group == "Mongolia":
            require(r["lon"] not in {"", ".."}, f"Missing longitude {key}")
            subregion = "Mongolia_East" if float(r["lon"]) >= 105.0 else "Mongolia_West"
        era = ERAS[sum(date >= cut for cut in (-3000, -1000, 400))]
        decisions["in_frame"] += 1
        cohort.append(dict(genetic_id=key, master_id=r["master_id"], role=role(group), region=group,
                           subregion=subregion, panel=r["primary_panel"], site=r["site"],
                           country=r["country"], mean_ce=f"{date:g}", date_span=span, era=era,
                           override=int(key in overrides), direct_c14=r["direct_c14"],
                           assessment=status, assay=assay, linked=int(key in linked),
                           aadr_dup=0, aadr_kin=0, publication=r["publication"]))
    flag_duplicates_and_kin(cohort, profiles)
    return sources, cohort, decisions


def prepare(release, windows, out):
    require(digest(windows) == WINDOWS, "Unexpected Study 08 replay")
    sources, cohort, decisions = enroll(release)
    groups = defaultdict(list)
    for r in cohort:
        groups[r["region"]].append(r)
    summary = []
    for g, people in sorted(groups.items()):
        counts = Counter(r["assay"] for r in people)
        times = Counter(r["era"] for r in people)
        summary.append(dict(region=g, role=role(g), people=len(people),
                            sites=len({(r["country"], r["site"]) for r in people}),
                            unlinked=sum(not r["linked"] for r in people),
                            aadr_dup=sum(r["aadr_dup"] for r in people),
                            aadr_kin=sum(r["aadr_kin"] for r in people),
                            provisional=sum(r["assessment"] == "PROVISIONAL_PASS" for r in people),
                            **{k: counts[k] for k in ("capture", "shotgun", "twist")},
                            **{k: times[k] for k in ERAS}))
    write(out / "sources.tsv", sources)
    write(out / "flow.tsv", [dict(decision=k, people=v) for k, v in sorted(decisions.items())])
    write(out / "groups.tsv", summary)
    write(out / "roster.tsv", cohort)
    n_panels = len({p["panel"] for p in cohort})
    print(f"Selected {len(cohort)} people in {len(groups)} groups from {n_panels} of 43 primary panels "
          f"({sum(r['aadr_dup'] for r in cohort)} AADR/C14 duplicates, "
          f"{sum(r['aadr_kin'] for r in cohort)} <=2.5d kin pruned).")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--release", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--windows", type=Path, default=OUT / "windows.tsv")
    args = parser.parse_args()
    prepare(args.release, args.windows, args.out)
