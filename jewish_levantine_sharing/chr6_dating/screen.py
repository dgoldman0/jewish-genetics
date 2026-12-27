"""Check the fixed marker sets in public reference chromosomes, without inferring tracts."""
import subprocess
from study import (old, read, save, np, table, build_consensus_template, modern_panel,
                   PRIOR, EDGE, FIRST, LAST, START, WINDOWS, PANEL, KG, HG, AA, R, T, E)


def templates():
    six = [int(r["bp"]) for r in read(EDGE/"outputs/six.tsv")]
    assert len(six) == 6 and max(six)+1 == START
    seq = {int(r["bp"]): r for r in read(PRIOR/"outputs/sequence.tsv")}
    assert six == [p for p, r in seq.items() if r["excludes_modern_phase"] == R]
    rows = read(PRIOR/"outputs/haplotype.tsv")
    # Recompute the allele forced by joint calls on the original ALT dosage scale.
    with np.load(PANEL) as d:
        keep = d["valid"]
        bp = np.union1d(d["hbp"], d["bp"][keep])
        assert bp.tolist() == [int(r["bp"]) for r in rows]
        g = np.full((4, len(bp)), 3, "u1")
        for ids, positions, calls, alleles in (
                (slice(0, 2), d["hbp"], d["hist"][:2], d["hab"]),
                (slice(2, 4), d["bp"][keep], d["modern"][:, keep], d["ab"][keep])):
            idx = np.searchsorted(bp, positions)
            assert [rows[i]["alt"]+rows[i]["ref"] for i in idx] == alleles.tolist()
            g[ids, idx] = calls
    bases = {int(r["bp"]): r["ref"]+r["alt"] for r in rows}
    tests = {}
    for name, genos, field in (("four", g, "conditional_base"), ("historical", g[:2], "historical_pair")):
        allele, complete, conflict = build_consensus_template(genos)
        assert not conflict.any()
        found = {int(p): int(a)//2 for p, a in zip(bp, allele) if a in (0, 2)}
        assert {p: bases[p][a] for p, a in found.items()} == {
            int(r["bp"]): r[field] for r in rows if r[field] in "ACGT"}
        if name == "four":
            assert bp[complete].tolist() == list(seq) and len(found) == 257
            for p, a in found.items():
                assert bases[p][a] == seq[p]["conditional_base"]
        tests[name] = found
    carriers = [r["carrier_id"] for r in table("stage1_cluster_carriers")]
    assert carriers == [T, E]
    pos, ref, alt, al, _ = old.extract_ancient_consensus(6, R, carriers, FIRST, LAST)
    assert all(bases[p] == a+b for p, a, b in zip(pos, ref, alt))
    tests["survey"] = dict(zip(map(int, pos), map(int, al)))
    return tests, bases, seq


def panel(source, bases):
    """Store every allele in the orientation of the GRCh37 reconstruction."""
    kg = source == KG
    ids = subprocess.check_output([old.BCFTOOLS, "query", "-l", source], text=True).splitlines()
    if kg:
        meta = {r["sample"]: r["super_pop"] for r in read(old.KG_PANEL_FILE)}
        prior = np.array([meta[x] == "EUR" for x in ids])
    else:
        meta = {r["sample"]: r["population"] for r in read(old.HGDP_META)}
        prior = np.array([meta[x] in old.HGDP_TARGET_POPS for x in ids])
    assert len(set(ids)) == len(ids) == (2504 if kg else 929)
    convert = old.ExactLiftover(old.CHAIN_FILE).lift_37_to_38
    target = {}
    for p, ab in bases.items():
        loc = (p, False) if kg else convert("6", p)
        if loc:
            q, reverse = loc
            assert q not in target
            target[q] = (p, "".join(old.COMP[a] for a in ab) if reverse else ab)
    records = {}
    chrom = "6" if kg else "chr6"
    cmd = [old.BCFTOOLS, "query", "-r", f"{chrom}:{min(target)}-{max(target)}",
           "-f", "%POS\t%REF\t%ALT[\t%GT]\n", source]
    with subprocess.Popen(cmd, stdout=subprocess.PIPE) as proc:
        for line in proc.stdout:
            q, ref, alt, gts = line.rstrip().split(b"\t", 3)
            if int(q) not in target:
                continue
            p, ab = target[int(q)]
            pair = (ref+alt).decode()
            if pair != ab and (kg or pair != ab[::-1]):
                continue
            if p in records:
                records[p] = None
                continue
            calls = np.frombuffer(gts+b"\t", dtype="u1").reshape(len(ids), 4)
            h = calls[:, [0, 2]]-48
            valid = (calls[:, 1] == 124) & (h <= 1).all(1)
            assert valid.all() or not kg
            records[p] = np.where(valid[:, None], h if pair == ab else 1-h, 3).ravel()
        assert proc.wait() == 0
    return ids, prior, {p: h for p, h in records.items() if h is not None}


def counts(x, allele):
    bad = (x < 2) & (x != allele[:, None])
    return (bad[:, ::2] & bad[:, 1::2]).sum(0), bad.sum(0)


def controls(label, x):
    # Recover both members of 16 diploid test profiles, then plant two opposing homozygotes.
    passed = 0
    for i in range(32):
        valid = x[:, i] < 2
        a = x[valid, i].copy()
        test = x[valid, 2*(i//2):2*(i//2)+2].copy()
        d, h = counts(test, a)
        assert h[i % 2] == d[0] == 0
        test[[0, -1], :] = 1-a[[0, -1], None]
        d, h = counts(test, a)
        assert h[i % 2] == d[0] == 2
        passed += 1
    return dict(panel=label, sites=len(x), min_used=(x[:, :32]<2).sum(0).min(), planted=32, recovered=passed, rejected_at_two=passed)


def screen(label, subset, positions, data, bases, people):
    results, tests, passed = [], [], {}
    for name, template in positions.items():
        for window, (a, b) in WINDOWS.items():
            for only_tv in (False, True):
                use = [p for p in template if a <= p <= b and
                       (not only_tv or bases[p] not in ("CT", "TC", "GA", "AG"))]
                valid = [p for p in use if p in data]
                x = np.array([data[p] for p in valid])[:, np.repeat(people, 2)]
                alt = np.array([template[p] for p in valid])
                assert np.array_equal(x[:, ::2] == 3, x[:, 1::2] == 3)
                complete = (x < 2).all(1)
                replicate = label == "HGDP" and subset == "prior" and name == "survey"
                if replicate:
                    keep = complete & (x[:, :1] != x).any(1)
                    x, alt = x[keep], alt[keep]
                n = (x[:, ::2] < 2).sum(0)
                assert n.min() > 0 and len(n) == int(people.sum())
                usable = n*10 >= 9*len(use) if not replicate else n > 0
                assert usable.any()
                dip, hap = counts(x, alt)
                assert (dip <= hap.reshape(-1, 2).min(1)).all()
                if window == "after_six" and subset == "all" and not only_tv:
                    passed[name] = np.where(np.repeat(usable, 2), hap, -1)
                    if name == "four":
                        tests.append(controls(label, x))
                dip, hap = dip[usable], hap[np.repeat(usable, 2)]
                carriers = (hap <= 1).reshape(-1, 2).any(1)
                results.append(dict(panel=label, subset=subset, template=name, window=window,
                    tv=int(only_tv), people=len(n), usable=len(dip), sites=len(use),
                    aligned=len(valid), complete=complete.sum(), min_calls=n.min(),
                    min_used=n[usable].min(), max_used=n[usable].max(),
                    dip_min=dip.min(), dip0=(dip == 0).sum(), dip_le1=(dip <= 1).sum(),
                    dip_le2=(dip <= 2).sum(), phased_min=hap.min(), phased0=(hap == 0).sum(),
                    phased_le1=(hap <= 1).sum(), people_phased_le1=carriers.sum()))
    return results, tests, passed


def alleles(bases, seq, data, ids):
    ann = {int(r["bp"]): r for r in read(AA)}
    keep = np.repeat(np.isin(ids, modern_panel()), 2)
    assert keep.sum() == 400
    rows = []
    for p, r in seq.items():
        if p < START or r["conditional_base"] == ".":
            continue
        aa = ann.get(p)
        if aa and aa["ref"]+aa["alt"] == bases[p]:
            ancestral = aa["ancestral"]
        else:
            ancestral = "."
        alt = r["conditional_base"] == r["alt"]
        matches = r["conditional_base"] == r["modern_phase"]
        copies = int(data[p].sum()) if p in data else -1
        panel = int(data[p][keep].sum()) if p in data else -1
        polarized = ancestral == r["ref"] and alt
        eligible = polarized and matches and 4 <= panel <= 39
        rows.append(dict(bp=p, rsid=r["rsid"], ref=r["ref"], alt=r["alt"], aa=ancestral,
                         base=r["conditional_base"], tv=r["tv"], modern_agrees=int(matches),
                         raw_n=r["raw_observations"], raw_matches=r["raw_matches"],
                         alt_5008=copies, alt_400=panel, derived_alt=int(polarized),
                         eligible=int(eligible)))
    save("alleles", rows)
    selected = []
    for name, condition in (("overall", lambda r: True), ("transversion", lambda r: r["tv"] == "1"),
                            ("both_observed", lambda r: r["raw_matches"] == "2")):
        cand = [r for r in rows if r["eligible"] and condition(r)]
        top = min(cand, key=lambda r: (r["alt_5008"], r["bp"])) if cand else None
        selected.append(dict(selection=name, eligible=len(cand), bp=top["bp"] if top else ".",
                             rsid=top["rsid"] if top else ".", alt_5008=top["alt_5008"] if top else ".",
                             alt_400=top["alt_400"] if top else "."))
    save("selected", selected)
    print("Separate marker experiment", selected)


def main():
    templates_by_id, bases, seq = templates()
    results, checks, gates, follow = [], [], [], []
    survey, = table("stage2_hgdp_core_mutations")
    for label, source in (("KG", KG), ("HGDP", HG)):
        ids, prior, data = panel(source, bases)
        print(label, len(ids), "prior", prior.sum(), "matched sites", len(data))
        assert prior.sum() == (503 if label == "KG" else 237)
        for subset, keep in (("prior", prior), ("all", np.ones(len(ids), bool))):
            stats, tests, diffs = screen(label, subset, templates_by_id, data, bases, keep)
            results.extend(stats)
            checks.extend(tests)
            if subset == "prior":
                row, = [r for r in stats if r["template"] == "survey" and
                        r["window"] == "full" and not r["tv"]]
                prefix = "kg_eur503_" if label == "KG" else "hgdp237_"
                assert all(row["dip"+key] == int(survey[prefix+"oh"+key])
                           for key in ("0", "_le1", "_le2"))
        hits = np.flatnonzero((diffs["four"] >= 0) & (diffs["four"] <= 1))
        n = len(set(hits//2))
        for i in hits:
            follow.append(dict(panel=label, person=ids[i//2], copy=i%2,
                               four=diffs["four"][i], historical=diffs["historical"][i]))
        gates.append(dict(panel=label, copies=len(hits), people=n, two_people=int(n >= 2)))
        if label == "KG":
            alleles(bases, seq, data, ids)
    save("carriers", results)
    save("planted", checks)
    save("followup", follow, ["panel", "person", "copy", "four", "historical"])
    save("branch_gate", gates)
    print("Branch test", gates)
    if any(r["two_people"] for r in gates):
        raise RuntimeError("Review positive copies and test branch specificity before dating.")


if __name__ == "__main__":
    main()
