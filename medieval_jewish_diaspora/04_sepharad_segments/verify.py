"""Check the compact public results offline. No genotype files or network access required."""
import os
for env in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[env] = "1"

from collections import Counter, defaultdict
from hashlib import sha256
from itertools import combinations
from math import comb, fsum, isclose, sqrt
import numpy as np
import results
import regions
from common import (ALL, ARCH, CALLS, HERE, IBERIAN, OLD, OTHER, PRIOR, ROOT,
                    SETS, SITE, SRC, TARGET, WEST, read, rows)
from results import CORE, PEOPLE, TOWN, ERFURT


def eq(actual, expected, tol=1e-10):
    assert isclose(float(actual), float(expected), rel_tol=1e-10, abs_tol=tol), (actual, expected)


def provenance():
    manifest = {r["source"]:r for r in rows("inputs")}
    assert len(manifest) == len(rows("inputs")) == 50
    for path, source in SRC.items():
        r = manifest[str(path.relative_to(ROOT))]
        assert r["accession"] == source and path.stat().st_size == int(r["size_bytes"])
        assert sha256(path.read_bytes()).hexdigest() == r["sha256"]
    for r in rows("search_inputs") + rows("regional_inputs"):
        assert manifest[r["source"]] == r
    assert all(len(bytes.fromhex(r["sha256"])) == 32 and int(r["size_bytes"]) > 0 for r in manifest.values())
    archive = {r["sha256"] for r in read(OLD/"outputs/inputs.tsv")}
    assert len([r for r in manifest.values() if r["sha256"] in archive]) == 8
    assert {f"ch{i}.h5" for i in range(1,23)} <= manifest.keys()
    assert manifest["Tàrrega supplement"]["sha256"] == next(
        r["sha256"] for r in read(ARCH/"outputs/inputs.tsv") if r["input_id"] == "pallares_2026_s1_zip")
    assert [r["sha256"] for r in rows("regional_inputs")[1:]] == [
        r["sha256"] for r in read(PRIOR/"map_inputs.tsv")]
    assert Counter(r["sample"][-3:] for r in rows("labels")) == {"bel":1, "bul":8, "tur":10}
    assert [r["region"] for r in rows("labels") if r["accession"] == "GSM536655"] == ["Europe"]
    assert len(PEOPLE) == len({r["row"] for r in PEOPLE}) == 325
    assert [int(p["index"]) for p in PEOPLE] == list(range(325))
    by_group = Counter((p["group"],p["category"]) for p in PEOPLE)
    assert by_group == {(r["target_group"],r["category"]):int(r["n_modern"])
                         for r in read(OLD/"outputs/diaspora_ibd_sphere_summary.tsv")
                         if r["af_mode"] == "target_eb" and r["medieval_sphere"] == "Tsarfat_4_ROQ"}
    for category, n, groups in [("Jewish_",148,13),("Control_",177,8)]:
        counts = [count for (g,c),count in by_group.items() if c.startswith(category)]
        assert len(counts) == groups and sum(counts) == n
    assert [sum(p["panel"] == k for p in PEOPLE) for k in TARGET] == [15,17,10,8,10]
    assert {r["person"] for r in rows("burials")} == set(ALL)
    assert len(CORE) == 12 and all("I14852" not in k for k in CORE)
    for r in rows("burials"):
        assert (r["build"],r["date"],r["source_pass"]) == ("GRCh37","July 1348 CE","YES")
        assert min(float(r[k]) for k in ("capture_ct_pct","shotgun_ct_pct")) >= 5
        assert float(r["mt_low"]) <= float(r["mt_match"]) <= float(r["mt_high"])
    a, = rows("alignment")
    assert [int(a[k]) for k in ("discovery","aligned","also_used","unused","unused_tv","n_called")] == [
        94891,155282,57385,97897,17148,96339]
    assert float(a["raw_frequency_r"]) < .75 < float(a["called_frequency_r"]) < float(a["sampling_low"])
    for k in ALL:
        q = [r for r in rows("orientation") if r["person"] == k]
        assert {int(r["chrom"]) for r in q} == set(range(1,23))
        assert all(int(r["agree"]) > int(r["flipped_agree"]) for r in q)
        assert sum(int(r["agree"]) for r in q) / sum(int(r["homozygous"]) for r in q) > .996
    gates = {r["gate"]:r["value"] for r in read(OLD/"outputs/diaspora_ibd_qc_gates.tsv")}
    assert float(gates["af_reconciliation_r_aj"]) < .96
    eq(a["aj_frequency_r"],gates["af_reconciliation_r_aj"],5e-7)
    assert "ge12=2;" in gates["fpr_target_eb_Control_Europe_ge8"]


def reconcile():
    # Compare whole sets of calls per recipient. This also checks the pairing
    # between the two sites without a saved table of participant IDs.
    saved, current = defaultdict(list), defaultdict(list)
    for r in read(CALLS):
        if r["med_id"] in ALL + CORE:
            key = r["target_group"], r["mod_fine_pop"], r["mod_iid"]
            saved[key].append((r["med_id"],r["ch"],r["start_bp"],r["end_bp"],float(r["len_cm"]),
                               int(r["n_snps"]) if r["med_id"] in ALL else None))
    for r in TOWN + ERFURT:
        p = PEOPLE[int(r["index"])]
        assert p["panel"] != "Europe_Seph_unresolved"
        key = p["group"], p["fine"], r["index"]
        current[key].append((r["person"],r["chrom"],r["start_bp"],r["end_bp"],float(r["cm"]),
                             int(r["markers"]) if r["person"] in ALL else None))
    def profiles(table):
        return Counter((g, f, tuple(sorted(v))) for (g, f, _), v in table.items())
    assert profiles(saved) == profiles(current)
    assert len(TOWN) == 92 and len(ERFURT) == 560
    for r in read(SITE/"sharing.tsv"):
        members = [p["index"] for p in PEOPLE if p["group"] == r["panel"]]
        anc = IBERIAN if r["group"] == "Iberian" else WEST
        hits = [h for h in TOWN if h["person"] in anc and h["index"] in members
                and float(h["cm"]) >= int(r["min_cm"])]
        assert len(members) == int(r["n_modern"]) and len(hits) == int(r["segments"])
        assert len({h["index"] for h in hits}) == int(r["recipients"])
        eq(r["cm"],fsum(float(h["cm"]) for h in hits))


def checks():
    sims = defaultdict(dict)
    for r in rows("mosaics"):
        group = sims[r["panel"],r["block_cm"]]
        assert r["replicate"] not in group
        group[r["replicate"]] = r
        for field in ("n8","n12","cm8","cm12"):
            eq(r["Town_"+field],float(r["Iberian_"+field])+float(r["Western_"+field]))
        for k in SETS:
            for lim in (8,12):
                n, length = int(r[f"{k}_n{lim}"]), float(r[f"{k}_cm{lim}"])
                assert 0 <= n*lim <= length and (n == 0) == (length == 0)
            assert int(r[k+"_n8"]) >= int(r[k+"_n12"])
    assert len(sims) == 10
    for r in rows("continuity"):
        trials = sims[r["panel"],r["block_cm"]]
        assert set(map(int,trials)) == set(range(399))
        col = r["sample"]+"_cm"+r["min_cm"]
        lengths = [float(t[col]) for t in trials.values()]
        count = sum(x >= float(r["observed_cm"]) for x in lengths)
        eq(r["tail"],(count+1)/400)
        eq(r["mosaic_max_cm"],max(lengths))
        if r["sample"] in ("Town","Iberian","Omit2","Omit13") and r["min_cm"] == "8":
            assert count == 0
    raw = {(int(r["hit"]),r["reference"],r["assay"],r["markers"]):r for r in rows("mismatches")}
    assert len(raw) == 404
    for r in rows("agreement") + rows("omissions"):
        subset = results.members(r["panel"])
        site_count, score = 0, 0.
        for j,h in enumerate(TOWN):
            if h["person"] not in SETS[r["sample"]] or h["index"] not in subset:
                continue
            if r["drop"] != "none" and h[r["drop"]] == r["omitted"]:
                continue
            ref = "fine" if r["panel"] in OTHER else "panel"
            v = raw[j,ref,r["assay"],r["markers"]]
            n, m = int(v["in_sites"]), int(v["out_sites"])
            for key, bound in (("in",n),("out",m)):
                assert all(0 <= float(v[key+"_"+field]) <= bound for field in ("partner","other"))
            site_count += n
            score += float(v["in_other"])-float(v["in_partner"])-n*(float(v["out_other"])-float(v["out_partner"]))/m
        assert int(r["sites"]) == site_count
        if site_count:
            eq(r["corrected_pp"],100*score/site_count)
        else:
            assert r["corrected_pp"] == "NA"
    for r in rows("comparisons"):
        a,b,x,y = (int(r[k]) for k in ("med_n","other_n","med_matches","other_matches"))
        eq(r["p_greater"],sum(comb(a,i)*comb(b,x+y-i) for i in range(x,min(a,x+y)+1))/comb(a+b,x+y),1e-16)
    assert [(r["sample"],r["panel"]) for r in rows("decisions") if r["robust"] == "False"] == [("Western","Bulgaria")]
    assert [r["specific_excess"] for r in rows("specificity")] == ["False","False"]


def regional_checks():
    # Enumerate actual subsets, independently of the closed-form probability.
    full = {p["index"] for p in PEOPLE if p["panel"] in TARGET}
    core = tuple(combinations(CORE,7))
    assert len(core) == 792 and len(full) == 60
    values = {}
    for i in full:
        t = {h["person"] for h in TOWN if h["index"] == i}
        e = {h["person"] for h in ERFURT if h["index"] == i}
        chance = sum(not e.isdisjoint(subset) for subset in core)/len(core)
        values[i] = np.array([bool(t),chance,int(bool(t))-chance])
    for r in rows("individuals"):
        if (r["sample"],r["min_cm"]) == ("Town","8"):
            eq(r["e_probability"],values[r["index"]][1])
    for r in rows("regions"):
        if (r["sample"],r["min_cm"]) == ("Town","8"):
            group = {i for i in full if PEOPLE[int(i)]["panel"] == r["panel"]}
            j = ("Tarrega","Erfurt","difference").index(r["metric"])
            eq(r["in_panel"],fsum(values[i][j] for i in group)/len(group))
            eq(r["remaining"],fsum(values[i][j] for i in full-group)/(60-len(group)))
        eq(r["adjusted"],min(1,(int(r["tail_n"])+1)/4000))
    stats = defaultdict(dict)
    for r in rows("blocks"):
        v = stats[r["sample"],r["panel"],r["markers"]]
        assert r["block"] not in v
        v[r["block"]] = (int(r["sites"]),float(r["total"]))
    assert len(stats) == 20 and len(rows("frequency")) == 80
    for r in rows("frequency"):
        eq(r["z"],float(r["f4"])/float(r["se"]))
        if r["mask"] != "full" or r["assay"] != "merged":
            continue
        blocks = stats[r["sample"],r["panel"],r["markers"]].values()
        n = sum(a for a,b in blocks)
        total = fsum(b for a,b in blocks)
        assert n == int(r["sites"]) and len(blocks) == int(r["blocks"])
        eq(r["f4"],total/n)
        # Delete each 5 cM block in turn and use the weighted jackknife.
        var = fsum((n/a-1)*(total/n-(total-b)/(n-a))**2 for a,b in blocks)/len(blocks)
        eq(r["se"],sqrt(var),1e-14)
    assert {r["panel"] for r in rows("regional_decisions") if r["relative_sharing"] == "True"} == {"Italy","Morocco"}
    assert all(r["genome_wide"] == "False" for r in rows("regional_decisions"))


def report():
    # The five rows use different denominators from the archived comparison.
    table = [line.split("|")[1:-1] for line in (HERE/"README.md").read_text().splitlines()
             if line.startswith("| ") and "/" in line]
    counts = {(r["sample"],r["panel"]):r for r in rows("sharing") if r["min_cm"] == "8"}
    advantage = {r["panel"]:float(r["corrected_pp"]) for r in rows("agreement")
                 if r["panel"] in TARGET and (r["sample"],r["assay"],r["markers"]) == ("Town","merged","all")}
    for panel, row in zip(TARGET,table,strict=True):
        for k,col in enumerate(("Town","Iberian","Western"),1):
            r = counts[col,panel]
            assert row[k].strip() == r["recipients"]+"/"+r["people"]
        assert row[4].strip() == counts["Town",panel]["segments"]
        eq(row[5],advantage[panel],.005)
        assert counts["Iberian",panel]["burials"] == "3"


def regenerate():
    # Rebuild the decisions, all omissions and 19,999 label permutations in memory.
    generated = {}
    def keep(key, data):
        generated[key] = [{k:str(v) for k,v in r.items()} for r in data]
    results.write = regions.write = keep
    data = results.sharing()
    sim = results.continuity(data)
    raw,omit = results.mismatch()
    results.assess(data,sim,raw,omit,results.comparisons(data))
    table,omit = regions.compare()
    regions.assess(table,omit,regions.older_model())
    assert set(generated) == {"sharing", "continuity", "agreement", "omissions", "comparisons",
                              "decisions", "specificity", "individuals", "regions",
                              "regional_omissions", "frequency_models", "regional_decisions"}
    for key, recs in generated.items():
        for a,b in zip(rows(key),recs,strict=True):
            assert a.keys() == b.keys()
            for k in a:
                if a[k] != b[k]:
                    eq(a[k],b[k],1e-12)
    for suffix, magic in (("pdf",b"%PDF-"),("png",b"\x89PNG")):
        f = HERE/"figures"/("sharing."+suffix)
        assert f.read_bytes().startswith(magic) and f.stat().st_size > 5000


if __name__ == "__main__":
    provenance()
    reconcile()
    checks()
    regional_checks()
    regenerate()
    report()
    print("Verified 92 Tàrrega and 560 Erfurt calls, 3,990 shuffles, observed alleles,")
    print("792 burial subsets, regional permutations, 20 block estimates and all decisions.")
