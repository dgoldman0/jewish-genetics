"""Audit independent encodings and count actual reads before and after end trimming."""
from collections import Counter, defaultdict
import pysam

from locus import (S52, HAP, DIFF, SIX, START, END, WORK, OUT, RAW, PANEL, M, H, FOCAL, CORE, chunk,
                   old, np, h5py, read, save, verify_prior)

MODES = {"original": (2, "none"), "strict2": (2, "none"), "strict7": (7, "none"),
         "hide_six": (7, "six"), "hide_span": (7, "span")}


def bases(f, name):
    z = f["variants/"+name][:]
    return (z[:, 0] if z.ndim == 2 else z).astype(str)


def prior():
    # The archived pileup and genotype checkpoint use hapROH marker order.
    with h5py.File(HAP) as h:
        pos = h["variants/POS"][:]
        ab = np.char.add(bases(h, "REF"), bases(h, "ALT"))
    assert np.all(np.diff(pos) > 0)
    with np.load(S52/"pileups/R3359.npz") as d:
        counts = np.stack([d["rc_6"], d["ac_6"]], axis=1)
    with np.load(S52/"checkpoints/R3359.npz") as d:
        gp = d["gp_6"]
        gt = d["gt_6"]
    assert len(gp) == len(gt) == len(counts) == len(pos)
    with h5py.File(old.S52_H5_DIR/"ch6.h5") as h:
        j = h["samples"][:].astype(str).tolist().index(FOCAL)
        hbp = h["variants/POS"][:]
        hab = np.char.add(bases(h, "REF"), bases(h, "ALT"))
        ix = np.searchsorted(hbp, SIX)
        assert np.array_equal(hbp[ix], SIX)
        dosage = h["calldata/GT"][:, j][ix].sum(1)
        prob = h["calldata/GP"][:, j][ix]
    a = np.searchsorted(pos, SIX)
    assert np.array_equal(pos[a], SIX)
    data = dict(np.load(PANEL))
    at = np.searchsorted(data["hbp"], SIX)
    targets = []
    for i, (r, k) in enumerate(zip(DIFF, a)):
        pair = r["ref"]+r["alt"]
        flipped = ab[k] != pair
        assert (ab[k][::-1] if flipped else ab[k]) == pair == hab[ix[i]]
        g = gp[k, ::-1] if flipped else gp[k]
        dose = 2-gt[k].sum() if flipped else gt[k].sum()
        assert np.allclose(g, prob[i], atol=.001)
        assert dose == g.argmax() == dosage[i] == 2*pair.index(H[i])
        assert data["hist"][1, at[i]] == 1
        raw = data["raw"][0, at[i]]
        targets.append(dict(bp=SIX[i], rsid=r["rsid"], hist=H[i], modern=M[i], grid=r["grid"], tv=r["tv"],
                            change=M[i]+">"+H[i], canonical=int(M[i]+H[i] in ("CT", "GA")),
                            original_gp=f"{g.max():.7f}", raw_2m=pair[raw//2] if raw < 3 else ".",
                            prior_h=counts[k, ab[k].index(H[i])], prior_m=counts[k, ab[k].index(M[i])]))
    return targets


def usable(aln):
    return not (aln.is_unmapped or aln.is_secondary or aln.is_supplementary or aln.is_duplicate)


def prepare_bam(mode):
    trim, mask = MODES[mode]
    path = WORK/(mode+".bam")
    with pysam.AlignmentFile(RAW) as src, pysam.AlignmentFile(path, "wb", template=src) as dst:
        for aln in src.fetch("6"):
            if not usable(aln):
                continue
            q = aln.query_qualities
            if q is None or len(q) <= 2*trim:
                continue
            q[:trim] = q[-trim:] = q[:trim].__class__("B", [2]*trim)
            if mask != "none" and aln.reference_start < END and aln.reference_end >= START:
                for j, pos in aln.get_aligned_pairs(matches_only=True):
                    if (pos+1 in SIX if mask == "six" else START <= pos+1 <= END):
                        q[j] = 2
            aln.query_qualities = q
            dst.write(aln)
    pysam.index(str(path))
    return path


def support(bam, markers):
    sites, votes = defaultdict(Counter), defaultdict(Counter)
    # Every fragment is counted at most once for the read-level check.
    with pysam.AlignmentFile(bam) as src:
        for aln in src.fetch("6", START-1, END):
            if not usable(aln) or aln.mapping_quality < 30:
                continue
            for j, pos in aln.get_aligned_pairs(matches_only=True):
                p = pos+1
                if p not in markers or aln.query_qualities[j] < 30:
                    continue
                r = markers[p]
                b = aln.query_sequence[j].upper()
                vote = "h" if b == r["hist"] else "m" if b == r["modern"] else "other"
                sites[p][vote] += 1
                for group in ("six" if p in SIX else "tags",):
                    votes[group, aln.query_name][vote] += 1
                    if int(r["tv"]):
                        votes[group+"_tv", aln.query_name][vote] += 1
                    if group == "tags" and r["on_prior_grid"] == "0":
                        votes["outside_grid", aln.query_name][vote] += 1
    return sites, votes


def main():
    verify_prior()
    targets = prior()
    tags = read(OUT/"tags.tsv")
    markers = {int(r["bp"]): r for r in targets+tags}
    assert len(markers) == len(targets)+len(tags)
    rows = []
    for mode in MODES:
        bam = prepare_bam(mode)
        counts, votes = support(bam, markers)
        if mode.startswith("hide"):
            hidden = SIX if mode == "hide_six" else markers
            assert all(not counts[p] for p in hidden)
        if mode not in ("strict2", "strict7"):
            continue
        for p, r in markers.items():
            for allele in ("h", "m", "other"):
                r[mode+"_"+allele] = counts[p][allele]
        for group in ("six", "six_tv", "tags", "tags_tv", "outside_grid"):
            ix = [p for p, r in markers.items() if
                  ((group.startswith("six") and p in SIX) or
                   (group.startswith("tags") and p not in SIX) or
                   (group == "outside_grid" and p not in SIX and r["on_prior_grid"] == "0"))
                  and (not group.endswith("_tv") or int(r["tv"]))]
            calls = [c for (label, _), c in votes.items() if label == group]
            base = Counter()
            for p in ix:
                base.update(counts[p])
            rows.append(dict(trim=MODES[mode][0], group=group, positions=len(ix),
                             covered=sum(bool(counts[p]) for p in ix), historical=base["h"],
                             modern=base["m"], other=base["other"], reads=len(calls),
                             read_h=sum(set(c) == {"h"} for c in calls),
                             read_m=sum(set(c) == {"m"} for c in calls),
                             mixed=sum(len(c) > 1 for c in calls),
                             read_other=sum(set(c) == {"other"} for c in calls)))
    save(OUT/"six.tsv", targets)
    save(OUT/"tag_reads.tsv", tags)
    save(OUT/"support.tsv", rows)
    print("Read checks", len(targets), len(tags))


if __name__ == "__main__":
    main()
