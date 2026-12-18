"""Reconstruct pair denominators and test the seven Tàrrega assignments."""
import csv
from collections import Counter
from hashlib import sha256
from itertools import combinations
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
ARCH = ROOT / "tarrega_erfurt_kinship/06_historical_archival_cross_check/outputs"
READS = ROOT / "tarrega_erfurt_kinship/03_diploid_imputation_ancibd/outputs"
IBD = ROOT / "medieval_tsarfat/02_diaspora_ibd_and_european_source/outputs"
PROFILE = ROOT / "medieval_tsarfat/01_integrated_tsarfat_profile/outputs"
MODERN = "PRJEB107193 + Behar 2013 khazar3 + AADR v66.p1"
FILES = {IBD / f"diaspora_ibd_{name}.tsv": MODERN
         for name in ("top_tracts", "indiv_summary", "sphere_summary", "qc_gates")}
FILES.update({PROFILE / "modern_jewish_4sphere_f4.tsv": MODERN,
              ARCH / "tarrega_mass_grave_stratification.tsv": "10.3390/genes17030358 Tables S1/S10",
              READS / "bam_qc_damage.tsv": "PRJEB107193",
              READS / "chry_derived_snps.tsv": "PRJEB107193"})
W = ("ROQ1", "ROQ4", "ROQ5", "ROQ7")
I = ("ROQ2", "ROQ3", "ROQ13")
PANELS = ("Morocco_Jew", "Maghreb_Other_Jew", "Italy_Jew", "Balkan_Sephardic", "Turkish_Sephardic")


def read(path):
    with path.open() as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def save(out, name, rows):
    with (out / f"{name}.tsv").open("w") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def check_burials(out):
    graves = {r["roq_id"]: r for r in read(ARCH / "tarrega_mass_grave_stratification.tsv")}
    qc = {r["sample_id"]: r for r in read(READS / "bam_qc_damage.tsv")}
    loci = read(READS / "chry_derived_snps.tsv")
    branches = {"ROQ1": "J", "ROQ2": "E1b1b1", "ROQ4": "G", "ROQ7": "E2"}
    rows = []
    for person in W + I:
        g, b = graves[person], qc[person]
        assert g["sequenced_clean"] == "True" and g["genetic_sex"] == b["sex_call"]
        assert g["genetic_stratum"] == ("Tarrega_West" if person in W else "Tarrega_Iberian")
        assert float(b["ct_5p_pos1_pct"]) >= 5 and int(g["snps_2m"]) >= 300000
        # Marker aliases can map to the same position. Count each position only once.
        sites = {r["pos_grch37"]: r for r in loci if r["sample_id"] == person
                 and r["haplogroup"] == branches.get(person) and int(r["der_reads"]) > 0
                 and int(r["anc_reads"]) == 0}
        tv = sum(r["is_tv"] == "True" for r in sites.values())
        if person in branches:
            assert tv and g["ydna_haplogroup"].startswith(branches[person][0] + "-")
        rows.append(dict(person=person, group="western" if person in W else "Iberian",
                         grave=g["grave_fs"], year_ce=1348, sites=g["snps_2m"],
                         coverage=b["aut_cov_est"], first_base_ct_pct=b["ct_5p_pos1_pct"],
                         published_y=g["ydna_haplogroup"] or "NA", broad_y=branches.get(person, "NA"),
                         derived_positions=len(sites) or "NA", transversion_positions=tv or "NA"))
    save(out, "burials", rows)


def total(calls):
    return sum(round(1000 * float(r["len_cm"])) for r in calls) / 1000


def unique(rows, key):
    return len({r[key] for r in rows})


def delta(calls, n, west=W, iberian=I):
    def mean(group):
        return total(r for r in calls if r["med_id"] in group) / (n * len(group))
    return mean(west) - mean(iberian)


def omit(calls, n):
    for who in [(i,) for i in W + I] + [("ROQ1", "ROQ5")]:
        yield "burial", "+".join(who), 1, delta(calls, n, [i for i in W if i not in who],
                                                 [i for i in I if i not in who])
    for c in range(1, 23):
        yield "chromosome", str(c), 1, delta([r for r in calls if int(r["ch"]) != c], n)
    ids = sorted({r["mod_iid"] for r in calls})
    for i in ids:
        yield "recipient", i, 1, delta([r for r in calls if r["mod_iid"] != i], n - 1)
    if len(ids) < n:
        yield "recipient", "no_segment", n - len(ids), delta(calls, n - 1)


def check_summary(rows, denom, source, length):
    assert int(source[f"n_segs_ge{length}"]) == len(rows)
    assert abs(total(rows) / denom - float(source[f"mean_cm_ge{length}"])) <= 0.000050001
    if length == 8:
        assert unique(rows, "mod_iid") == int(source["n_mod_with_ge8"])


def concentration(rows, key):
    counts = Counter(r[key] for r in rows)
    return max(counts.values(), default=0)


def analyze(out):
    out.mkdir(exist_ok=True)
    save(out, "inputs", [dict(source=p.relative_to(ROOT), accession=a, size_bytes=p.stat().st_size,
                               sha256=sha256(p.read_bytes()).hexdigest()) for p, a in FILES.items()])
    check_burials(out)
    calls = read(IBD / "diaspora_ibd_top_tracts.tsv")
    ind = read(IBD / "diaspora_ibd_indiv_summary.tsv")
    source = {(r["af_mode"], r["medieval_sphere"], r["target_group"]): r
              for r in read(IBD / "diaspora_ibd_sphere_summary.tsv")}
    qc = {r["gate"]: r["value"] for r in read(IBD / "diaspora_ibd_qc_gates.tsv")}
    assert int(qc["n_ld_pruned_snps"]) == 94891
    assert len(calls) == 826 and all(float(r["len_cm"]) >= 8 for r in calls)
    f4 = {r["modern_target"]: r for r in read(PROFILE / "modern_jewish_4sphere_f4.tsv")
          if r["dataset"] == "raw_capture" and r["sphere_A"] == "Sepharad_TarIbe"
          and r["sphere_B"] == "Tsarfat_4_ROQ"}
    sizes = {r["target_group"]: int(r["n_modern"]) for r in ind if r["med_id"] == W[0]}
    panels = list(PANELS) + sorted(set(sizes) - set(PANELS))
    assert len(sizes) == 21 and sum(sizes.values()) == 325
    checks = 0
    for r in ind:
        if r["med_id"] == "I14852.AG":  # archived technical duplicate
            continue
        p = r["target_group"]
        assert int(r["n_modern"]) == sizes[p]
        for k in (8, 12):
            rows = [x for x in calls if x["med_id"] == r["med_id"] and x["target_group"] == p
                    and float(x["len_cm"]) >= k]
            check_summary(rows, sizes[p], r, k)
        checks += 1
    assert checks == 31 * len(panels)
    controls = [r for r in calls if r["category"].startswith("Control") and float(r["len_cm"]) >= 12]
    save(out, "control_segments_ge12", controls)
    save(out, "calibration", [
        dict(test="Erfurt_ME_vs_Ashkenazi_r", requirement=">0.96", observed=qc["af_reconciliation_r_aj"],
             passed=float(qc["af_reconciliation_r_aj"]) > .96),
        dict(test="control_segments_ge12", requirement="0", observed=len(controls), passed=not controls)])
    groups, omissions, differences, assignments, tails = [], [], [], [], []
    for k in (8, 12):
        data = {p: [r for r in calls if r["med_id"] in W + I and r["target_group"] == p
                    and float(r["len_cm"]) >= k] for p in panels}
        for p, rows in data.items():
            n = sizes[p]
            for people, name in [(W, "Tsarfat_4_ROQ"), (I, "Sepharad_TarIbe")]:
                sub = [r for r in rows if r["med_id"] in people]
                ref = source["target_eb", name, p]
                assert n * len(people) == int(ref["n_pairs"])
                check_summary(sub, n * len(people), ref, k)
                groups.append(dict(panel=p, min_cm=k, group="western" if people == W else "Iberian",
                                   n_modern=n, pairs=n * len(people), segments=len(sub),
                                   cm=total(sub), cm_per_pair=round(total(sub) / (n * len(people)), 7),
                                   burials=unique(sub, "med_id"), recipients=unique(sub, "mod_iid"),
                                   chromosomes=unique(sub, "ch"), max_segments_burial=concentration(sub, "med_id"),
                                   max_segments_recipient=concentration(sub, "mod_iid"),
                                   max_segments_chromosome=concentration(sub, "ch")))
            d = delta(rows, n)
            pooled = [float(source["pooled_weur_jew", grp, p][f"mean_cm_ge{k}"])
                      for grp in ("Tsarfat_4_ROQ", "Sepharad_TarIbe")]
            record = dict(panel=p, min_cm=k, delta_cm=round(d, 7),
                          pooled_delta_cm=round(pooled[0] - pooled[1], 4))
            for kind, label, number, value in omit(rows, n):
                omissions.append(dict(panel=p, min_cm=k, kind=kind, omitted=label, multiplicity=number,
                                      delta_cm=round(value, 7), same_direction=value*d > 0))
            for key in ("all_z", "tv_z", "all_snps", "tv_snps"):
                record[key] = f4.get(p, {}).get(key, "NA")
            differences.append(record)
        grid = []
        for west in combinations(W + I, 4):
            other = tuple(i for i in W + I if i not in west)
            ds = {p: delta(data[p], sizes[p], west, other) for p in PANELS}
            ds["range_cm"] = max(ds.values()) - min(ds.values())
            grid.append(ds)
            assignments.append(dict(min_cm=k, western="+".join(west), observed=west == W,
                                    **{key: round(x, 7) for key, x in ds.items()}))
        for key, x in grid[0].items():
            tails.append(dict(min_cm=k, statistic=key, observed_cm=round(x, 7),
                              at_least_as_extreme=sum(abs(g[key]) >= abs(x) - 1e-10 for g in grid),
                              assignments=len(grid)))
    verdicts = []
    for p in PANELS:
        ds = [r for r in differences if r["panel"] == p]
        d = ds[0]["delta_cm"]
        favored = "western" if d > 0 else "Iberian" if d < 0 else "tie"
        evidence = [g for g in groups if g["min_cm"] == 8 and g["panel"] == p and g["group"] == favored]
        checks = dict(direction=all(d*r[x] > 0 for r in ds for x in ("delta_cm", "pooled_delta_cm")),
                      spread=bool(evidence) and min(evidence[0][j] for j in ("burials","recipients","chromosomes")) >= 2,
                      raw_agrees=all(d * float(ds[0][x]) > 0 for x in ("all_z", "tv_z")))
        for kind in ("burial", "recipient", "chromosome"):
            checks[kind] = all(r["same_direction"] for r in omissions if r["panel"] == p
                               and r["min_cm"] == 8 and r["kind"] == kind)
        verdicts.append(dict(panel=p, higher_at_8=favored, **checks, consistent=all(checks.values())))
    for name, rows in (("sharing", groups), ("contrasts", differences), ("omissions", omissions),
                       ("reassignments", assignments), ("tails", tails), ("checks", verdicts)):
        save(out, name, rows)


if __name__ == "__main__":
    analyze(HERE / "outputs")
