"""Recover the original cores, independent prior coordinate overlaps and controls."""
from register import OUT, WORK, read, save, table


def contained():
    clean = [s for s in table("clean") if s["euchromatic_clean"] == "1"]
    tracts = table("tracts")
    assert (len(clean), len(tracts)) == (231, 826)
    for s in clean:
        for t in tracts:
            if (s["mj_id"] == t["med_id"] and s["chrom"] == t["ch"]
                and all(float(t["start_"+k]) <= float(s["start_"+k])
                        < float(s["end_"+k]) <= float(t["end_"+k]) for k in ("bp", "cm"))):
                yield s, t


def intervals(key):
    obj = []
    def add(group, locus, ch, a, b, east, west, person="-", cm="-", longer="-"):
        obj.append(dict(test=f"T{len(obj)+1:02}", set=group, locus=locus, chrom=ch, start_bp=a,
                        end_bp=b, first=east, second=west, nominee=person, historical_cm=cm,
                        prior_modern_cm=longer))
    selected = {r["cluster_id"] for r in table("selection")}
    for r in table("cores"):
        if r["cluster_id"] in selected:
            for med in r["mj_carriers_ge4"].split(","):
                add("core", r["cluster_id"], r["chrom"], r["core_start_bp"],
                    r["core_end_bp"], r["levant_id"], med)
    assert len(selected) == 8 and len(obj) == 17
    for i, (s, t) in enumerate(contained()):
        add("nested", f"N{i+1:02}", s["chrom"], s["start_bp"], s["end_bp"],
            s["levant_id"], s["mj_id"], key[t["mod_iid"]], s["length_cm"], t["len_cm"])
    assert len(obj) == 25
    for person in ("B0411", "B0265", "I14903.AG"):
        add("control", "positive", 4, 11285331, 17224345, "SB676.SG", "ROQ2", person)
    add("control", "opposite", 4, 11285331, 17224345, "I14903.AG", "SB676.SG", "I14741.AG.TW")
    return obj


if __name__ == "__main__":
    save(OUT / "intervals.tsv", intervals({r["iid"]: r["id"] for r in read(WORK/"key.tsv")}))
    from prepare import sources
    sources()
