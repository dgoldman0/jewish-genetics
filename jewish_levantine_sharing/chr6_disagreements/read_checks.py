"""Archive filtered public counts and test reference composition and allele sampling."""
import subprocess
import pysam
from locus import (SIX, START, END, WORK, OUT, np, read, save, old, bcf, chunk, PANEL)
from observations import usable
from reference import variants


def count():
    lo, hi = chunk()
    lines = subprocess.check_output([old.BCFTOOLS, "query", "-r", f"6:{lo}-{hi}", "-f",
                                     "%POS\t%REF\t%ALT\n", bcf(6)], text=True).splitlines()
    markers = {}
    for line in lines:
        pos, r, a = line.split()
        markers[int(pos)] = r+a if int(pos) not in markers else None
    bp = np.array(sorted(p for p in markers if markers[p]), "i4")
    ab = np.array([markers[p] for p in bp])
    idx = {int(p)-1: i for i, p in enumerate(bp)}
    calls = np.zeros((2, len(idx), 3), "i4")
    for k, mode in enumerate(("strict2", "strict7")):
        with pysam.AlignmentFile(WORK/(mode+".bam")) as bam:
            for aln in bam.fetch("6", lo-1, hi):
                if not usable(aln) or aln.mapping_quality < 30:
                    continue
                qual, bases = aln.query_qualities, aln.query_sequence
                for j, pos in aln.get_aligned_pairs(matches_only=True):
                    if qual[j] >= 30 and pos in idx:
                        i = idx[pos]
                        b = bases[j].upper()
                        calls[k, i, ab[i].find(b)] += 1  # -1 indexes the third, off-pair category
    for row in read(OUT/"six.tsv")+read(OUT/"tag_reads.tsv"):
        i = idx[int(row["bp"])-1]
        for k, name in enumerate(("strict2", "strict7")):
            for letter in ("hist", "modern"):
                assert calls[k, i, ab[i].index(row[letter])] == int(row[name+"_"+letter[0]])
    np.savez_compressed(WORK/"counts.npz", bp=bp, ref_alt=ab, trim2=calls[0], trim7=calls[1])
    return bp, ab, calls


def balance(bp, ab, calls):
    data = dict(np.load(PANEL))
    _, i, j = np.intersect1d(bp, data["hbp"], return_indices=True)
    assert np.array_equal(ab[i], np.array([s[::-1] for s in data["hab"][j]]))
    tv = ~np.isin(ab[i], ("GA", "AG", "CT", "TC"))
    rows = []
    for trim, counts in zip((2, 7), calls):
        for grid, mask in (("all", bp[i] > 0), ("tv", tv)):
            for state, label in enumerate(("ref_hom", "het", "alt_hom")):
                good = mask & (data["hist"][0, j] == state) & ~np.isin(bp[i], SIX)
                sub = counts[i[good]]
                rows.append(dict(trim=trim, grid=grid, genotype=label, positions=len(sub),
                                 covered=(sub.sum(1) > 0).sum(), ref=sub[:, 0].sum(),
                                 alt=sub[:, 1].sum(), other=sub[:, 2].sum()))
    save(OUT/"balance.tsv", rows)


def panel_sensitivity(bp, ab, counts):
    v, pop = variants()
    prefix = {int(r["bp"]): r for r in read(OUT/"six.tsv")}
    x = np.array([v[p][1] == v[p][0].index(prefix[p]["hist"]) for p in SIX])
    primary = {int(r["bp"]) for r in read(OUT/"tag_reads.tsv")}
    rows = []
    for group in ["none"]+sorted(set(pop)):
        keep = np.repeat(pop != group, 2)
        h, m = x.all(0) & keep, (~x).all(0) & keep
        ok = min(h.sum(), m.sum()) >= 20
        chosen = {}
        if ok:
            for p, (pair, alleles) in v.items():
                if p in SIX:
                    continue
                hh, mm = alleles[h].mean(), alleles[m].mean()
                if max(hh, mm) >= .95 and min(hh, mm) <= .05:
                    chosen[p] = int(hh > mm)
        if group == "none":
            assert set(chosen) == primary
        total_h, total_m, covered = 0, 0, 0
        for p, index in chosen.items():
            i = np.searchsorted(bp, p)
            assert bp[i] == p and ab[i] == v[p][0]
            a, b = counts[i, index], counts[i, 1-index]
            total_h += a
            total_m += b
            covered += int(a+b > 0)
        rows.append(dict(excluded=group, historical=h.sum(), modern=m.sum(), eligible=int(ok),
                         markers=len(chosen) if ok else ".", overlap=len(primary.intersection(chosen)) if ok else ".",
                         covered=covered if ok else ".", h_reads=total_h if ok else ".", m_reads=total_m if ok else "."))
    save(OUT/"tag_checks.tsv", rows)


if __name__ == "__main__":
    pos, pairs, observed = count()
    balance(pos, pairs, observed)
    panel_sensitivity(pos, pairs, observed[1])
