"""Compute raw autosomal comparisons from the public medieval extracts."""
from argparse import ArgumentParser
from collections import defaultdict
from hashlib import sha256
from itertools import combinations, product
from pathlib import Path
import numpy as np

from records import (AADR, AG, ALT, CORE, IBD, ONLY_AG, OUT, WEST, read, record, samples, write)


def load(ancient, tarrega, snp, grid, segments):
    manifest = {r["source"]: r["sha256"] for r in read(OUT/"inputs.tsv")}
    for name, path in [("AADR_v66p1_erfurt_norwich_50_aut_npz", ancient),
                       ("PRJEB107193_tarrega_11_called_npz", tarrega),
                       ("AADR_v66p1_2M_snp_manifest", snp)]:
        assert sha256(path.read_bytes()).hexdigest() == manifest[name], name
    assert sha256(segments.read_bytes()).hexdigest() == next(
        h for k, h in manifest.items() if k.endswith("/ancibd_segments.tsv"))

    # Read only public marker coordinates from the map extract.
    with np.load(grid) as f:
        ch, bp, tv, cm = (f[k] for k in ("chrom", "bp37", "is_tv", "cm"))
    assert len(ch) == 1145078 and tv.sum() == 209767
    map_rows = [record(k, AADR, a.tobytes()) for k, a in zip(
        ("chrom_i1", "bp37_i4", "transversion_bool", "centimorgans_f4"), (ch, bp, tv, cm))]
    map_rows[-1]["accession"] = "GRCh37 marker map checked against ancIBD, Zenodo 4992532"
    if (OUT/"map_inputs.tsv").exists():
        old = {r["source"]:r["sha256"] for r in read(OUT/"map_inputs.tsv")}
        assert old == {r["source"]:r["sha256"] for r in map_rows}
    write("map_inputs", map_rows)

    def sites():
        with snp.open() as f:
            for i, line in enumerate(f):
                _, c, m, pos, a, b = line.split()
                if c.isdigit() and 1 <= int(c) <= 22 and a+b in ("AC","CA","AG","GA","TC","CT","TG","GT"):
                    yield i, int(c), float(m), int(pos), a+b in ("AC","CA","TG","GT")
        assert i + 1 == 1243531

    a = np.fromiter(sites(), dtype=[("i","<i4"),("ch","i1"),("m","<f8"),("bp","<i4"),("tv","?")])
    _, ix, n = np.unique(a["ch"].astype(np.int64)*10**9+a["bp"], return_index=True, return_counts=True)
    a = a[np.sort(ix[n == 1])]
    # Public grid hash from the earlier Erfurt comparison, including original file indices.
    assert sha256(a.tobytes()).hexdigest() == "869cd22a953be9a1576cedf5c48152b9316a32eb10d55fc539bcde0cdb428dba"
    assert all(np.array_equal(x, a[k]) for x, k in ((ch, "ch"), (bp, "bp"), (tv, "tv")))
    key = ch.astype(np.int64)*10**9 + bp
    assert np.all(np.diff(key) > 0) and np.all(np.diff(cm)[ch[1:] == ch[:-1]] >= 0)
    intervals = defaultdict(list)
    endpoints = defaultdict(list)
    for r in read(segments):
        if r["ibd_type"] != "IBD1":
            continue
        c = int(r["ch"])
        positions = [c*10**9+int(r[k+"_bp"]) for k in ("start", "end")]
        left, right = np.searchsorted(key, positions)
        for j, p, k in zip((left, right), positions, ("start", "end")):
            if j < len(key) and key[j] == p:
                endpoints[c].append(abs(float(cm[j])-float(r[k+"_cm"])))
        intervals[frozenset((r["iid1"], r["iid2"]))].append((left, np.searchsorted(key, positions[1], side="right")))
    spans = []
    for c in range(1, 23):
        v = cm[ch == c]
        assert len(endpoints[c]) and max(endpoints[c]) < .001
        spans.append(dict(chrom=c, sites=len(v), start_cm=float(v[0]), end_cm=float(v[-1]),
                          matched_endpoints=len(endpoints[c]), max_error_cm=max(endpoints[c])))
    write("map", spans)
    # The AADR compatibility file and the segment caller use different genetic maps.
    # Keep the same physical positions, and repeat the main jackknife on the AADR map.
    blocks = ch.astype(int)*1000 + np.floor(cm.astype(float)/5).astype(int)
    alt_blocks = ch.astype(int)*1000 + np.floor(np.round(a["m"]*20, 8)).astype(int)
    with np.load(ancient) as f:
        ids = f["genetic_id"].tolist()
        calls = f["aut_geno"]
        g = {k: calls[ids.index(k)].copy() for k in CORE+(ALT, AG)}
    with np.load(tarrega) as f:
        ids = f["individuals"].tolist()
        for field, tag in (("merged_geno", ""), ("cap_geno", "_cap")):
            calls = f[field]
            g.update({k+tag: calls[ids.index(k)].copy() for k in WEST})
    roster = {r["id"]: r for r in read(OUT/"roster.tsv")}
    counts = []
    for k, x in g.items():
        r = roster[k.removesuffix("_cap")]
        assert x.shape == tv.shape and x.dtype == np.uint8 and np.all((x == 0) | (x == 2) | (x == 3))
        h = sha256(x.tobytes()).hexdigest()
        if k in CORE:
            assert h == r["earlier_row_sha256"]
        if not k.endswith("_cap"):
            assert (x < 3).sum() == int(r["sites"]), k
        counts.append(dict(id=k, sites=(x < 3).sum(), transversions=((x < 3) & tv).sum(), sha256=h))
    write("calls", counts)
    print("Public rows and marker grids verified.", flush=True)
    return g, tv, blocks, alt_blocks, intervals, ch


def totals(g, group):
    x = np.stack([g[k] for k in group])
    return (x < 3).sum(0, dtype=np.int16), (x == 2).sum(0, dtype=np.int16)


def terms(left, right, ok):
    n, a = (v[ok].astype(float) for v in left)
    m, b = (v[ok].astype(float) for v in right)
    p, q = a/n, b/m
    return (p-q)**2-p*(1-p)/(n-1)-q*(1-q)/(m-1), p*(1-q)+q*(1-p)


def eligible(left, right):
    return (left[0] >= 2) & (right[0] >= 2)


def frequencies(g, tv, blocks, alt_blocks):
    estimates, sums = [], []
    def compare(name, west, core, mask=None, block=blocks):
        left, right = totals(g, west), totals(g, core)
        valid = eligible(left, right)
        if mask is not None:
            valid &= mask
        for mode, ok in (("all", valid), ("tv", valid & tv)):
            num, den = terms(left, right, ok)
            labels = block[ok]
            counts = np.bincount(labels)
            keep = np.flatnonzero(counts)
            n = counts[keep]
            a, b = (np.bincount(labels, weights=y)[keep] for y in (num, den))
            est = a.sum()/b.sum()
            h = n.sum()/n
            pseudo = h*est - (h-1)*(a.sum()-a)/(b.sum()-b)
            center = (pseudo/h).sum()
            se = np.sqrt(np.mean((pseudo-center)**2/(h-1)))
            estimates.append(dict(sample=name, mode=mode, sites=n.sum(), blocks=len(n), fst=est, se=se, z=est/se))
            if name == "primary":
                sums.extend(dict(mode=mode, chrom=j//1000, block=j%1000, sites=c, numerator=x, denominator=y)
                            for j,c,x,y in zip(keep,n,a,b))
    for name, west, core in samples():
        compare(name, west, core)
    cap = tuple(k+"_cap" for k in WEST)
    compare("capture", cap, CORE)
    compare("capture_no_Twist", cap, ONLY_AG)
    common = eligible(totals(g, WEST), totals(g, ONLY_AG)) & eligible(totals(g, cap), totals(g, ONLY_AG))
    for label, w, e in (("merged",WEST,CORE), ("merged_AG",WEST,ONLY_AG),
                        ("capture",cap,CORE), ("capture_AG",cap,ONLY_AG)):
        compare("matched_"+label, w, e, mask=common)
    compare("AADR_map", WEST, CORE, block=alt_blocks)
    write("frequencies", estimates)
    write("blocks", sums)
    print("Hudson estimates and assay comparisons saved.", flush=True)

    reduced = {k:g[k][tv] for k in CORE}
    pooled = totals(reduced, CORE)
    controls = []
    for subset in combinations(CORE[1:], 5):
        chosen = (CORE[0],)+subset
        left = totals(reduced, chosen)
        right = tuple(a-b for a,b in zip(pooled, left))
        num, den = terms(left, right, eligible(left, right))
        controls.append(dict(first_six=",".join(chosen), sites=len(num), fst=num.sum()/den.sum()))
    write("within_splits", controls)


def mismatch(g, tv, intervals, chrom):
    """At the same markers, compare the observed partner with other core members."""
    n, ones = totals(g, CORE)
    rows = []
    chromosomes = {group: np.zeros((3, 88)) for group in ("EE", "WE")}
    for i, j in product(CORE+WEST, CORE):
        if i == j:
            continue
        x, y = g[i], g[j]
        # Every focal call and partner below must be present. Exclude both from
        # the pool of alternatives whenever the focal person belongs to Erfurt.
        count = n - 1 - int(i in CORE)
        ok = (x < 3) & (y < 3) & (count >= 2)
        other = ones - (y == 2) - ((x == 2) if i in CORE else 0)
        expected = np.where(x == 0, other, count-other)
        inside = np.zeros(len(x), dtype=bool)
        for a,b in intervals[frozenset((i,j))]:
            inside[a:b] = True
        ix = np.flatnonzero(ok)
        strata = 4*(chrom[ix]-1) + 2*inside[ix] + tv[ix].astype(int)
        by_chr = np.array([np.bincount(strata, weights=w, minlength=88) for w in
                           (None, x[ix] != y[ix], expected[ix]/count[ix])])
        chromosomes["EE" if i in CORE else "WE"] += by_chr
        nt, diff, alt = by_chr.reshape(3, 22, 4).sum(1)
        for s in range(4):
            rows.append(dict(group="EE" if i in CORE else "WE", focal=i, partner=j, inside=s//2,
                             transversion=s%2, sites=int(nt[s]), mismatches=int(diff[s]), expected=alt[s]))
    write("mismatches", rows)
    write("mismatch_chromosomes", (
        dict(group=k, chrom=s//4+1, inside=(s//2)%2, transversion=s%2, sites=int(v[0]),
             mismatches=int(v[1]), expected=v[2])
        for k, values in chromosomes.items() for s,v in enumerate(values.T)))


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    for key in ("ancient", "tarrega", "snp", "grid"):
        p.add_argument("--"+key, required=True, type=Path)
    p.add_argument("--segments", default=IBD/"ancibd_segments.tsv", type=Path)
    calls, tv, blocks, alt_blocks, intervals, ch = load(**vars(p.parse_args()))
    frequencies(calls, tv, blocks, alt_blocks)
    mismatch(calls, tv, intervals, ch)
    print("Raw segment checks saved.")
