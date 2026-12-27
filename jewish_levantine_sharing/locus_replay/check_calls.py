"""Fixed-window diploid compatibility counts on already selected candidates."""
from screen import OUT, WORK, H5, NAMES, sc, np, read, save


def check():
    tests = read(OUT / "review.tsv")
    chroms = sorted({int(r["chrom"]) for r in tests})
    pins = {r["input"]: r["sha256"] for r in read(OUT / "scan_inputs.tsv")}
    b = sc.open_packed_bundle(WORK / "bundle_east")
    assert b.digests["markers.snp"] == pins["bundle/markers.snp"]
    rows = []
    for gp in (0.99, 0.999):
        dip, _, _, hashes = sc.load_diploid_from_h5(b, H5, "ch{chrom}.h5", chroms, NAMES, {}, min_gp=gp)
        for name, sha in hashes.items():
            assert pins["medieval_"+name] == sha
        for r in tests:
            d = dip[int(r["chrom"])]
            positions = b.smap.bp[d.smap_pos]
            zone = (positions >= int(r["start_bp"])) & (positions <= int(r["end_bp"]))
            ids = [*r["members"].split(","), r["sample"]]
            gt = d.gt_a1[[d.carrier_to_row[g] for g in ids]][:, zone]
            pair, _, old = sc.build_consensus_template(gt[:2])
            _, complete, conflict = sc.build_consensus_template(gt)
            added = conflict & ~old
            assert np.array_equal(added, complete & (pair + gt[2] == 2) & (pair != 1))
            inside = None
            if r["recorded"] == "1":
                inside = ((positions[zone] >= int(r["joint_left"])) &
                          (positions[zone] <= int(r["joint_right"])))
            for group in ("all", "transversion"):
                include = complete.copy()
                if group == "transversion":
                    include &= b.smap.tv[d.smap_pos[zone]]
                bad = added & include
                where = positions[zone][bad]
                rows.append(dict(locus_id=r["locus_id"], sample=r["sample"], gp=gp, group=group,
                                 jointly_called=include.sum(), pair_conflicts=(old & include).sum(),
                                 forced=(np.isin(pair, [0, 2]) & include).sum(),
                                 added=bad.sum(), total=(conflict & include).sum(),
                                 joint_inside=(inside & include).sum() if inside is not None else ".",
                                 fixed_inside=(inside & include & np.isin(pair, [0, 2])).sum()
                                 if inside is not None else ".",
                                 bad_inside=(inside & conflict & include).sum() if inside is not None else ".",
                                 first=where[0] if len(where) else ".", last=where[-1] if len(where) else "."))
    save(OUT / "compatibility.tsv", rows)
    print(len(tests), "nominations", len(rows), "sets of counts")


if __name__ == "__main__":
    check()
