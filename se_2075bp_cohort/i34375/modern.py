"""Test fixed windows in public Behar and Bray arrays. No modern genotypes exported."""

import hashlib
import itertools
from collections import defaultdict

import numpy as np

from common import AK, DER, MED, OUT, WORK, read, record, windows, write
from copies import assess, hard, scores
from diploid import functions, load, thin

PUB = DER.parent
BEHAR = PUB / "khazar3_1-22_maf0.01mind0.035geno0.005"
BRAY = DER / "modern_arrays/BB_bray467_96k.npz"
MAP = PUB / "v66.p1_2M_compatibility.aadr.patch.PUB.snp"
BEHAR_META = PUB / "khazar3_public_samples.tsv"
STAGE = MED / "stage4g_sepharad_genomewide_ibd.py"
HUB = ("I14903", "ROQ2", "I13861")
BOUNDS = (4, 11285331, 15958951)


def get_arrays():
    strand, group = functions(STAGE, ["match_strand", "classify_behar_group"])
    strand.__globals__.update(
        COMP=dict(A="T", C="G", G="C", T="A"),
        AMBIG={tuple(x) for x in ["AT", "TA", "CG", "GC"]},
        BEHAR_OUTLIERS={"TunisiaJew6074", "SyriaJewK6", "HGDP00520", "HGDP00521", "Croatia_Cro198"},
    )
    fam = [r.split()[1] for r in open(str(BEHAR) + ".fam")]
    meta = read(BEHAR_META)
    assert [r["orig_id"] for r in meta] == fam
    groups = [group(r)[0] for r in meta]
    selected = [i for i, g in enumerate(groups) if g not in ("Flagged_Outlier", "SKIP")]
    width = (len(fam) + 3) // 4
    bed = np.memmap(str(BEHAR) + ".bed", dtype=np.uint8, mode="r")
    assert bed[:3].tolist() == [108, 27, 1]
    codes = bed[3:].reshape(-1, width)
    # The genotype codes here count A2. The Bray cache instead counts A1.
    calls = np.array([0, 3, 1, 2], np.uint8)[
        (codes[:, :, None] >> np.array([0, 2, 4, 6], np.uint8)) & 3
    ]
    calls = calls.reshape(len(codes), -1)[:, selected]
    bim = np.loadtxt(str(BEHAR) + ".bim", dtype="U16", usecols=(0, 3, 4, 5))
    assert len(bim) == len(calls)
    yield "Behar", np.array(groups)[selected], bim, calls, strand, np.array(fam)[selected]
    del calls
    # Derive the exact 1,145,078-marker index directly from the public map.
    marker = np.loadtxt(MAP, dtype="U16", usecols=(1, 3, 4, 5))
    idx = ~np.isin(np.char.add(marker[:, 2], marker[:, 3]), ["AT", "TA", "CG", "GC"])
    assert idx.sum() == 1145078
    with np.load(BRAY) as bray:
        m = marker[idx][bray["loc"]]
        g = bray["g"].T
        assert g.shape == (95988, 467) and np.isin(g, [0, 1, 2, 3]).all()
        assert np.array_equal(
            bray["tv"], np.isin(np.char.add(m[:, 2], m[:, 3]), ["AC", "CA", "TG", "GT"])
        )
        yield (
            "Bray",
            np.repeat("Ashkenazi", 467),
            m,
            np.where(g == 3, 3, 2 - g),
            strand,
            np.arange(467),
        )

    # Use only the public Gladstein-Hammer calls and public marker keys.
    gh = PUB / "aadr_cache/tier2_matched.npz"
    records = []
    with np.load(gh, allow_pickle=False) as archive:
        public = {}
        for k in ["t1_idx", "chrom", "bp37", "gh_geno"]:
            arr = archive[k]
            records.append(
                dict(
                    input="Gladstein-Hammer/" + k,
                    bytes=arr.nbytes,
                    sha256=hashlib.sha256(arr.tobytes()).hexdigest(),
                )
            )
            public[k] = arr
        m = marker[idx][public["t1_idx"]]
        assert np.array_equal(m[:, 0].astype(int), public["chrom"])
        assert np.array_equal(m[:, 1].astype(int), public["bp37"])
        g = public["gh_geno"].T
        assert g.shape == (232939, 272) and np.isin(g, [0, 1, 2, 3]).all()
        yield (
            "GH",
            np.repeat("Ashkenazi", 272),
            m,
            np.where(g == 3, 3, 2 - g),
            strand,
            np.arange(272),
        )
    write(WORK / "gh_inputs.tsv", records)


def slice_map(m):
    out = {}
    for i, (c, pos, x, y) in enumerate(m):
        key = (int(c), int(pos))
        out[key] = (i, x, y) if key not in out else None
    return out


def aligned(ch, d, lookup, calls, strand):
    h, ix, rev = [], [], []
    for i, (bp, r, a) in enumerate(zip(d["bp"], d["ref"], d["alt"])):
        hit = lookup.get((ch, int(bp)))
        if hit is None:
            continue
        j, x, y = hit
        sign = strand(r, a, x, y)
        if sign:
            h.append(i)
            ix.append(j)
            rev.append(sign == -1)
    g = calls[ix]
    return np.asarray(h, int), np.where(np.asarray(rev)[:, None] & (g < 3), 2 - g, g)


def support(d, idx, g):
    """Necessary triple tests for each pair of ancient people plus the modern profile."""
    ix = thin(d["cm"][idx], (d["af"][idx] >= 0.05) & (d["af"][idx] <= 0.95))
    if len(ix) < 20:
        return len(ix), None
    margins = []
    for a, b in itertools.combinations(range(g.shape[1] - 1), 2):
        _, log = scores(d["af"][idx[ix]], np.eye(3)[g[ix][:, [a, b, -1]]])
        v = log.sum(0)
        margins.append(v[-1] - max(v[:-1]))
    return len(ix), round(float(min(margins)), 3)


def hub(people):
    d = load(4, people)
    w = (d["bp"] >= BOUNDS[1]) & (d["bp"] <= BOUNDS[2])
    return {k: v[w] for k, v in d.items()}


def compare_hubs(d, names):
    lo, hi = 11285331, 13153756
    w = (d["bp"] >= lo) & (d["bp"] <= hi)
    rows = []
    for member in HUB:
        group = (AK, "SB676", member)
        g = hard(d["gp"][:, [names.index(s) for s in group]])
        valid = w & (g < 3).all(1)
        for kind, mask in [("all", valid), ("tv", valid & d["tv"])]:
            idx = thin(d["cm"], mask & (d["af"] >= 0.05) & (d["af"] <= 0.95))
            labels, log = scores(d["af"][idx], np.eye(3)[g[idx]])
            v = log.sum(0)
            rows.append(
                dict(
                    member=member,
                    markers=kind,
                    start=lo,
                    end=hi,
                    cm=round(np.ptp(d["cm"][w]), 3),
                    sites=mask.sum(),
                    opposite=(mask & assess(g)).sum(),
                    thinned=len(idx),
                    winner=labels[v.argmax()],
                    margin=round(v[-1] - max(v[:-1]), 3),
                )
            )
    write(OUT / "norwich_overlap.tsv", rows)


def compare_profiles(hits, strand):
    results = []
    for p, q in itertools.combinations_with_replacement(hits, 2):
        left, a, ids = hits[p]
        right, b, jds = hits[q]
        ix, iy, flip = [], [], []
        for k in left.keys() & right.keys():
            if k[0] in (4, 5) or not left[k] or not right[k]:
                continue
            u, r, s = left[k]
            v, x, y = right[k]
            sign = strand(r, s, x, y)
            if sign:
                ix.append(u)
                iy.append(v)
                flip.append(sign == -1)
        ma = a[ix]
        mb = np.where(np.array(flip)[:, None] & (b[iy] != 3), 2 - b[iy], b[iy])
        for i, who in enumerate(ids):
            for j, other in enumerate(jds):
                if p == q and i >= j:
                    continue
                valid = (ma[:, i] < 3) & (mb[:, j] < 3)
                x, y = ma[valid, i], mb[valid, j]
                n = len(x)
                same = (x == y).mean()
                opp = int(((x + y == 2) & (x != y)).sum())
                het = int((x == 1).sum() + (y == 1).sum())
                king = 0.5 - (((x == 1) ^ (y == 1)).sum() + 4 * opp) / (2 * het)
                results.append(
                    dict(
                        panel_a=p,
                        row_a=who,
                        panel_b=q,
                        row_b=other,
                        joint=n,
                        concordance=round(same, 6),
                        opposite=opp,
                        king=round(king, 5),
                        repeat=int(n >= 5000 and same >= 0.99),
                    )
                )
    write(OUT / "candidate_overlap.tsv", results)


def main():
    people = read(OUT / "people.tsv")
    names = [p["person"] for p in people]
    control = hub(people)
    compare_hubs(control, names)
    files = [
        record(p, "Behar/" + p.name)
        for p in [
            BEHAR_META,
            *[BEHAR.parent / (BEHAR.name + "." + s) for s in ("fam", "bim", "bed")],
        ]
    ]
    files.extend(
        [
            record(BRAY, "GSE23636/" + BRAY.name),
            record(MAP, "AADR/" + MAP.name),
            record(STAGE, "medieval/" + STAGE.name),
        ]
    )
    write(WORK / "array_inputs.tsv", files)
    qc, results, candidates = [], [], []
    hits, contrasts = {}, []
    for panel, groups, marker, calls, strand, ids in get_arrays():
        lookup = slice_map(marker)
        print(panel, len(groups), flush=True)
        for key, who, (ch, lo, hi) in [*windows(), ("control4", HUB, BOUNDS)]:
            if key in ("I13870_22", "I13867_22"):
                continue
            d = control if key == "control4" else dict(np.load(WORK / (key + ".npz")))
            hh, gm = aligned(ch, d, lookup, calls, strand)
            ix = [names.index(s) for s in who]
            ga = hard(d["gp"][hh][:, ix])
            # A modern allele must be compatible with every ancient person's genotype.
            valid = (ga < 3).all(1)
            h = hh[valid]
            ma = ga[valid]
            mm = gm[valid]
            am = mm < 3
            comp = ((ma == 0).any(1)[:, None] & (mm == 2)) | ((ma == 2).any(1)[:, None] & (mm == 0))
            conflicts = (comp | (assess(ma)[:, None] & am)).sum(0)
            span = (
                np.where(am, d["bp"][h, None], 0).max(0)
                - np.where(am, d["bp"][h, None], hi + 1).min(0)
            ) / (hi - lo)
            n = am.sum(0)
            ok = (n >= 100) & (span >= 0.8)
            # Check the direction of ALT dosage vs medieval allele frequencies.
            pooled = (d["gp"][hh, :, 1] + 2 * d["gp"][hh, :, 2]).mean(1) / 2
            af = np.where(gm < 3, gm, 0).sum(1) / (2 * np.maximum(1, (gm < 3).sum(1)))
            corr = float(np.corrcoef(pooled, af)[0, 1])
            assert corr > 0.5, (panel, key, corr)
            qc.append(
                dict(
                    panel=panel,
                    locus=key,
                    aligned=len(hh),
                    high_confidence=len(h),
                    tv=d["tv"][h].sum(),
                    ancient_conflicts=assess(ma).sum(),
                    af_correlation=round(corr, 4),
                )
            )
            tested = defaultdict(int)
            for j in np.flatnonzero(ok & (conflicts <= 2)):
                k = am[:, j]
                g = np.column_stack([ma[k], mm[k, j]])
                thinned, margin = support(d, h[k], g)
                hit = bool(conflicts[j] == 0 and margin is not None and margin > 0)
                tested[groups[j]] += int(hit)
                candidates.append(
                    dict(
                        panel=panel,
                        locus=key,
                        group=groups[j],
                        row=j + 1,
                        sites=n[j],
                        span=round(span[j], 4),
                        opposite=conflicts[j],
                        thinned=thinned,
                        minimum_margin=margin if margin is not None else "NA",
                        compatible=int(hit),
                        prior_control=int(
                            panel == "Behar" and key == "control4" and ids[j] == "ashkenazy10w"
                        ),
                    )
                )
                if hit and len(who) == 2:
                    for mode, limit, mask in [
                        ("gp90", 0.9, np.ones(len(hh), bool)),
                        ("tv99", 0.99, d["tv"][hh]),
                    ]:
                        probs = d["gp"][hh][:, ix]
                        keep = mask & (gm[:, j] < 3) & (probs.max(2) >= limit).all(1)
                        test = np.column_stack((probs[keep].argmax(2), gm[keep, j]))
                        count, score = support(d, hh[keep], test)
                        contrasts.append(
                            dict(
                                panel=panel,
                                locus=key,
                                row=j + 1,
                                mode=mode,
                                sites=int(keep.sum()),
                                conflicts=int(assess(test).sum()),
                                thinned=count,
                                margin=score if score is not None else "NA",
                            )
                        )
            for group in sorted(set(groups)):
                sel = groups == group
                test = sel & ok
                results.append(
                    dict(
                        panel=panel,
                        locus=key,
                        group=group,
                        screened=int(sel.sum()),
                        assessable=int(test.sum()),
                        median_sites=int(np.median(n[sel])),
                        minimum_opposite=conflicts[test].min() if test.any() else "NA",
                        zero=int((test & (conflicts == 0)).sum()),
                        near_1_or_2=int((test & (conflicts > 0) & (conflicts <= 2)).sum()),
                        compatible=tested[group],
                    )
                )
        focal = sorted(
            set(
                r["row"]
                for r in candidates
                if r["compatible"] and r["panel"] == panel and not r["locus"].startswith("control")
            )
        )
        if focal:
            hits[panel] = (lookup, calls[:, np.array(focal) - 1], focal)
    compare_profiles(hits, strand)
    write(OUT / "array_sensitivity.tsv", contrasts)
    write(OUT / "modern_qc.tsv", qc)
    write(OUT / "modern.tsv", results)
    write(
        OUT / "modern_candidates.tsv",
        candidates,
        [
            "panel",
            "locus",
            "group",
            "row",
            "sites",
            "span",
            "opposite",
            "thinned",
            "minimum_margin",
            "compatible",
            "prior_control",
        ],
    )


if __name__ == "__main__":
    main()
