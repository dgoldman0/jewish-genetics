"""Describe the observed ends of disagreements and check the motivating example."""
from inventory import ROOT, HERE, OUT, record, read, save

HAP = HERE.parent / "chr6_reconstruction/outputs/haplotype.tsv"
PROXY = HERE.parent / "chr6_carriers/outputs/modern_proxy.tsv"
EARLIER = ROOT / "modern_placement/08_single_seed/outputs/entries.tsv"
AUDIT = ROOT / "historical_network/18_sb604_19panel_modern_snowball/outputs/stage3d_candidate_continuity_audit.tsv"


def boundaries():
    cases = {r["east_locus_id"]: r for r in read(OUT / "comparisons.tsv") if r["scale"] == "tile"}
    windows = {r["locus_id"]: r for r in read(OUT / "review.tsv")}
    rows = []
    for r in read(OUT / "compatibility.tsv"):
        k = r["locus_id"]
        if k not in cases or r["group"] != "all":
            continue
        t, q = cases[k], windows[k]
        a, b = int(t["joint_left"]), int(t["joint_right"])
        assert int(r["pair_conflicts"]) == 0 and t["sample"] == r["sample"]
        lo, hi = max(a, int(q["start_bp"])), min(b, int(q["end_bp"]))
        assert lo <= hi
        side, distance = "none", "."
        if int(r["added"]):
            if int(r["last"]) < a:
                side, distance = "left", a-int(r["last"])
            elif int(r["first"]) > b:
                side, distance = "right", int(r["first"])-b
            else:
                side = "within_or_spanning"
        rows.append(dict(chrom=q["chrom"], locus_id=k, sample=r["sample"], gp=r["gp"],
                         window_left=q["start_bp"], window_right=q["end_bp"],
                         joint_left=a, joint_right=b, shared_span_bp=hi-lo+1,
                         conflicts=r["added"], first=r["first"], last=r["last"],
                         side=side, nearest_distance_bp=distance))
    save("boundaries", rows)


def original():
    typed = {r["bp"]: r for r in read(PROXY)}
    ambiguous = [r for r in read(HAP) if r["modern_pair"] == "?"]
    predicted = [r for r in ambiguous if r["modern_phase_only"] in ("A", "C", "G", "T")]
    rows = []
    for r in predicted:
        observed = typed[r["bp"]]
        assert r["rsid"] == observed["rsid"] and r["tv"] == observed["tv"]
        rows.append(dict(bp=r["bp"], rsid=r["rsid"], grid=r["grid"], tv=r["tv"], status=r["status"],
                         predicted=r["modern_phase_only"], b0047=observed["modern_B0047"],
                         matches=int(r["modern_phase_only"] == observed["modern_B0047"])))
    save("modern_check", rows)
    old = read(EARLIER)
    overlaps = []
    for r in read(HERE.parent / "outputs/entries.tsv"):
        if (r["kept"] == "1" and r["chrom"] == "6" and int(r["start_bp"]) <= 106369045
                and int(r["end_bp"]) >= 100403515 and r["grid"] == "BB"):
            matches = [p["seed"] for p in old if (p["a"], p["b"], p["id"]) ==
                       (r["subject"], r["partner"], r["person"])
                       and all(p[k] == r[k] for k in ("chrom", "start_bp", "end_bp"))]
            overlaps.append(dict(seed=r["seed"], a=r["subject"], b=r["partner"], person=r["person"],
                                 start_bp=r["start_bp"], end_bp=r["end_bp"],
                                 earlier=",".join(matches) or "."))
    save("original_links", overlaps)


def provenance():
    sources = read(OUT / "scan_inputs.tsv")
    current = read(OUT / "inputs.tsv")
    assert current[:len(sources)] == sources
    for p in (HAP, PROXY, EARLIER, AUDIT):
        current.append(record(p, str(p.relative_to(ROOT)), "Public comparison at 1640572"))
    current.append(record(HERE / "FOLLOWUP.md", "FOLLOWUP.md", "Secondary design at 889ea1e"))
    for name in ("review.tsv", "compatibility.tsv"):
        current.append(record(OUT / name, name, "Selected short windows and imputed genotype counts"))
    merged = {r["input"]: r for r in current}
    save("inputs", list(merged.values()))
    rows = [dict(file=p.name, sha256=record(p, "", "")["sha256"]) for p in sorted(OUT.glob("*.tsv"))]
    save("../checksums", rows)


if __name__ == "__main__":
    boundaries()
    original()
    provenance()
