"""Count the two six-site strings and select linked markers without examining reads."""
import subprocess
from collections import Counter

from locus import (SIX, START, END, H, M, DIFF, read, save, OUT, WORK, ORIG, old, bcf, np,
                   verify_prior)
from panel import bed, table, calls
from data import orientation


def variants():
    cmd = [old.BCFTOOLS, "query", "-r", f"6:{START}-{END}", "-f", "%POS\t%REF\t%ALT[\t%GT]\n", bcf(6)]
    samples = subprocess.check_output([old.BCFTOOLS, "query", "-l", bcf(6)], text=True).splitlines()
    pop = {r["sample"]: r["super_pop"] for r in read(old.KG_PANEL_FILE)}
    roster = np.array([pop[s] for s in samples])
    v = {}
    with subprocess.Popen(cmd, stdout=subprocess.PIPE) as proc:
        for line in proc.stdout:
            p, ref, alt, gt = line.rstrip().split(b"\t", 3)
            z = np.frombuffer(gt+b"\t", "u1").reshape(len(roster), 4)
            assert (z[:, 1] == 124).all()
            x = z[:, [0, 2]].reshape(-1)-48
            assert x.max() <= 1
            v[int(p)] = ((ref+alt).decode(), x) if int(p) not in v else None
        assert proc.wait() == 0
    return {p: r for p, r in v.items() if r}, roster


def bray():
    # Independent check on the original chip allele columns, with no imputation.
    keys = {d["rsid"]: d for d in DIFF}
    src, reverse, pairs = {}, {}, {}
    with bed("bim").open() as f:
        for i, line in enumerate(f):
            c, rs, _, _, a, b = line.split()
            if c == "6" and rs in keys:
                assert rs not in src
                src[rs] = i
                row = keys[rs]
                reverse[rs] = orientation(a+b, row["alt"]+row["ref"])
                assert reverse[rs] >= 0
                pairs[rs] = a+b
    names = [s.split()[1] for s in bed("fam").read_text().splitlines()]
    ids = np.array([names.index(t["ind_id"]) for t in table("retained")
                    if t["cohort"] == "GSE23636_unrel" and t["is_ancestry_outlier"] == "False"])
    g = calls(bed("bed"), len(names), np.array([src[k] for k in keys]),
              np.array([reverse[k] for k in keys]), ids)
    assert len(g) == 467 and (g[[418, 462]] == 1).all()
    g = np.delete(g, [324, 418, 462], axis=0)
    complete = (g < 3).all(1)
    save(OUT/"bray.tsv", [dict(background=len(g), complete=complete.sum(),
                              all_six_heterozygous=(g == 1).all(1).sum(),
                              chip_pairs=",".join(pairs[k] for k in keys))])


def select():
    v, pop = variants()
    matrix = []
    for p, r in zip(SIX, DIFF):
        pair, gt = v[p]
        assert pair == r["ref"]+r["alt"] and {r["modern_phase"], r["conditional_base"]} == set(pair)
        matrix.append(gt == pair.index(r["conditional_base"]))
    x = np.array(matrix)
    hist, modern = x.all(0), (~x).all(0)
    assert min(hist.sum(), modern.sum()) >= 20
    counts, strings = [], []
    for group in ["ALL"]+sorted(set(pop)):
        keep = np.ones(len(pop), bool) if group == "ALL" else pop == group
        cols = np.repeat(keep, 2)
        h, m = hist[cols], modern[cols]
        any_h = h.reshape(-1, 2).sum(1)
        any_m = m.reshape(-1, 2).sum(1)
        dual = (x[:, cols].reshape(6, -1, 2).sum(2) == 1).all(0)
        freq = x[:, cols].mean(1)
        counts.append(dict(group=group, people=keep.sum(), copies=h.size, historical=h.sum(), modern=m.sum(),
                           other=(~(h | m)).sum(), two_h=(any_h == 2).sum(), two_m=(any_m == 2).sum(),
                           all_het=dual.sum(), one_each=((any_h == 1) & (any_m == 1)).sum(),
                           h_independent=f"{np.prod(freq):.9g}", m_independent=f"{np.prod(1-freq):.9g}"))
        c = Counter("".join(H[j] if z else M[j] for j, z in enumerate(row)) for row in x[:, cols].T)
        strings.extend(dict(group=group, alleles=s, copies=n) for s, n in sorted(c.items()))
    save(OUT/"patterns.tsv", counts)
    save(OUT/"strings.tsv", strings)
    tags = []
    amap = {int(r["bp"]) for r in read(ORIG/"outputs/haplotype.tsv")}
    for p, (pair, gt) in v.items():
        if p in SIX:
            continue
        h, m = int(gt[hist].sum()), int(gt[modern].sum())
        ha, ma = h/hist.sum(), m/modern.sum()
        if max(ha, ma) >= .95 and min(ha, ma) <= .05:
            tags.append(dict(bp=p, ref=pair[0], alt=pair[1], hist=pair[int(ha > ma)], modern=pair[int(ma > ha)],
                             hist_alt=h, modern_alt=m, tv=int(pair not in ("TC", "CT", "AG", "GA")),
                             on_prior_grid=int(p in amap)))
    save(OUT/"tags.tsv", tags, fields=["bp", "ref", "alt", "hist", "modern", "hist_alt", "modern_alt", "tv",
                                       "on_prior_grid"])
    print(counts[0], "tags", len(tags))


if __name__ == "__main__":
    verify_prior()
    select()
    bray()
