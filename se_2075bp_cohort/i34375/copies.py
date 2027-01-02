"""Independent-of-phase read likelihoods and copy comparisons on the fixed intervals."""

import itertools
from functools import lru_cache

import numpy as np
import pysam

from common import AK, FOCAL, MED, OUT, WORK, read, record, windows, write
from diploid import functions, thin

LABELS = ["none", "AB", "AC", "BC", "A_opposite", "B_opposite", "C_opposite", "cycle", "shared"]
RUNS = {
    "I13867": "ERR9842892",
    "I13870": "ERR9842991",
    "I13868": "ERR9842893",
    "I14903": "ERR9847115",
}
STAGE = MED / "stage3c_chr10_trio_haplotype_audit.py"
(emission,) = functions(STAGE, ["build_3way_emission_tables"])


def table(p, n):
    t = emission(p, eps=0.005)
    assert len(t) == 9
    if n == 3:
        return dict(zip(LABELS, t.values()))
    none, one = list(t.values())[:2]
    return {"none": none.sum(axis=3), "shared": one.sum(axis=3)}


def scores(p, lk):
    """Marginalize the unobserved genotypes. lk is sites × people × genotypes."""
    n = lk.shape[1]
    model = table(p, n)
    if n == 3:
        weight = lk[:, 0, :, None, None] * lk[:, 1, None, :, None] * lk[:, 2, None, None, :]
    else:
        weight = lk[:, 0, :, None] * lk[:, 1, None, :]
    log = np.column_stack(
        [np.log((prob * weight).reshape(len(p), -1).sum(1)) for prob in model.values()]
    )
    return list(model), log - log[:, :1]


def views(bp, lo, hi, detail):
    yield "whole", np.ones(len(bp), bool)
    if detail:
        quarters = (bp.astype(np.int64) - lo) * 4 // (hi - lo + 1)
        yield "left", quarters < 2
        yield "right", quarters >= 2
        for j in range(4):
            yield "Q" + str(j + 1), quarters == j
            yield "omit" + str(j + 1), quarters != j


def model_rows(key, who, bounds, d, source, valid, lk, detail=False):
    p = d["af"]
    for label, keep in [("all", valid), ("tv", valid & d["tv"])]:
        ix = thin(d["cm"], keep & (p >= 0.05) & (p <= 0.95))
        if not len(ix):
            continue
        labels, ll = scores(p[ix], lk[ix])
        for part, mask in views(d["bp"][ix], *bounds[1:], detail):
            v = ll[mask].sum(0)
            best = int(v[:-1].argmax())
            yield dict(
                locus=key,
                people=",".join(who),
                source=source,
                markers=label,
                part=part,
                sites=int(mask.sum()),
                winner=labels[v.argmax()] if mask.any() else "sparse",
                best_alternative=labels[best],
                margin=round(v[-1] - v[best], 3),
                **{k: round(v[labels.index(k)], 3) if k in labels else "" for k in LABELS},
            )


def hard(gp):
    mask = gp.max(axis=2) >= 0.99
    return np.where(mask, gp.argmax(axis=2), 3)


def assess(g):
    return (g == 0).any(axis=1) & (g == 2).any(axis=1)


def phase(key, who, ix, bounds, d, full):
    gp = d["gp"][:, ix]
    g = hard(gp)
    gt = d["gt"][:, ix, :]
    valid = (g != 3).all(1)
    called = (gt.sum(2) == g).all(1) & (gt >= 0).all((1, 2))
    conflicts = assess(g)
    choices = list(itertools.product([0, 1], repeat=len(who)))
    dist = np.stack(
        [np.ptp(gt[:, np.arange(len(ix)), choice], axis=1) for choice in choices], axis=1
    )
    for name, m in views(d["bp"], *bounds[1:], full):
        k = m & valid & called
        s = dist[k].sum(0)
        yield dict(
            locus=key,
            people=",".join(who),
            part=name,
            gp99=int((m & valid).sum()),
            opposite=int((m & valid & conflicts).sum()),
            tv_opposite=int((m & valid & conflicts & d["tv"]).sum()),
            phase_sites=int(k.sum()),
            best="".join(map(str, choices[s.argmin()])),
            best_disagreements=int(s.min()),
            next_best=int(sorted(s)[1]),
        )


@lru_cache(None)
def bam(name, ch):
    f = WORK / "reads" / (name + (".TW.bam" if name == AK else f".{ch}.bam"))
    if name == AK and not f.is_file():
        f = FOCAL / "bams/I34375.TW.bam"
    h = pysam.AlignmentFile(str(f))
    assert (
        h.get_reference_length(str(ch))
        == {2: 243199373, 4: 191154276, 5: 180915260, 22: 51304566}[ch]
    )
    return h


def pileup(name, ch, d):
    """Count fragments once per marker, excluding discordant overlapping mates."""
    bp = d["bp"]
    index = {int(b) - 1: i for i, b in enumerate(bp)}
    bases = list(zip(d["ref"], d["alt"]))
    out = np.zeros((2, len(bp), 2), int)
    h = bam(name, ch)
    paired = {}
    for rec in h.fetch(str(ch), int(bp[0]) - 1, int(bp[-1])):
        if rec.flag & 0xF04 or rec.mapping_quality < 30 or rec.query_qualities is None:
            continue
        qlen = rec.query_length
        for q, b in rec.get_aligned_pairs(matches_only=True):
            if b not in index:
                continue
            trim = min(q, qlen - q - 1)
            if trim < 2 or rec.query_qualities[q] < 30:
                continue
            i = index[b]
            a = rec.query_sequence[q]
            if a not in bases[i]:
                continue
            allele = bases[i].index(a)
            for t in range(1 + int(trim >= 5)):
                if rec.is_paired:
                    k = (t, i, rec.query_name)
                    if k in paired:
                        if allele != paired[k] and paired[k] != -1:
                            out[t, i, paired[k]] -= 1
                            paired[k] = -1
                        continue
                    paired[k] = allele
                out[t, i, allele] += 1
    return out


def read_lk(counts):
    p = np.array([0.01, 0.5, 0.99])
    log = counts[:, :, 0, None] * np.log(1 - p) + counts[:, :, 1, None] * np.log(p)
    return np.exp(log - log.max(2, keepdims=True))


def audit_reads(key, who, bounds, d, ix, models, checks, opposite):
    counts = np.stack([pileup(name, bounds[0], d) for name in who], axis=2)
    for t, source in enumerate(["trim2", "trim5"]):
        c = counts[t]
        lk = read_lk(c)
        valid = (c.sum(2) > 0).all(1)
        for j, s in enumerate(who):
            g = d["raw"][:, ix[j]]
            # A pseudo-haploid call cannot test dosage. Require >=5 unanimous reads.
            confident = (c[:, j].sum(1) >= 5) & (c[:, j].min(1) == 0)
            different = 2 * c[:, j].argmax(1) != g
            shared = (g < 3) & confident
            single = (g < 3) & (c[:, j].sum(1) > 0)
            checks.append(
                dict(
                    locus=key,
                    person=s,
                    source=source,
                    covered=int((c[:, j].sum(1) > 0).sum()),
                    reads=int(c[:, j].sum()),
                    raw_joint=int(single.sum()),
                    raw_tv=int((single & d["tv"]).sum()),
                    tv_absent=int((single & d["tv"] & (c[:, j].min(1) == 0) & different).sum()),
                    unanimous5=int(shared.sum()),
                    conflicts=int((shared & different).sum()),
                    tv5=int((shared & d["tv"]).sum()),
                    tv_conflicts=int((shared & different & d["tv"]).sum()),
                    allele_absent=int((single & (c[:, j].min(1) == 0) & different).sum()),
                )
            )
        opposite_mask = ((c[:, :, 0] >= 5) & (c[:, :, 1] == 0)).any(1) & (
            (c[:, :, 1] >= 5) & (c[:, :, 0] == 0)
        ).any(1)
        for i in np.where(opposite_mask)[0]:
            opposite.append(
                dict(
                    locus=key,
                    source=source,
                    bp=d["bp"][i],
                    tv=int(d["tv"][i]),
                    counts=",".join(f"{a}/{b}" for a, b in c[i]),
                )
            )
        models.extend(model_rows(key, who, bounds, d, source, valid, lk, True))
        if key == "core22":
            for u, v in itertools.combinations(range(3), 2):
                pair = [who[u], who[v]]
                models.extend(
                    model_rows(
                        key,
                        pair,
                        bounds,
                        d,
                        source,
                        (c[:, [u, v]].sum(2) > 0).all(1),
                        lk[:, [u, v]],
                        False,
                    )
                )


def main():
    names = [r["person"] for r in read(OUT / "people.tsv")]
    models, checks, opposite, phased, peers = [], [], [], [], []
    for key, who, bounds in windows():
        with np.load(WORK / (key + ".npz")) as z:
            d = dict(z)
        ix = [names.index(x) for x in who]
        g = hard(d["gp"][:, ix])
        valid = (g < 3).all(1)
        lk = np.eye(3)[g.clip(0, 2)]
        models.extend(model_rows(key, who, bounds, d, "gp99", valid, lk, len(who) == 3))
        phased.extend(phase(key, who, ix, bounds, d, len(who) == 3))
        if key == "core22":
            for other in names:
                if other in who[1:]:
                    continue
                trial = [other, *who[1:]]
                gx = hard(d["gp"][:, [names.index(s) for s in trial]])
                good = (gx < 3).all(1)
                row = next(
                    model_rows(key, trial, bounds, d, "gp99", good, np.eye(3)[gx.clip(0, 2)])
                )
                peers.append(
                    dict(
                        person=other,
                        gp99=good.sum(),
                        opposite=(good & assess(gx)).sum(),
                        sites=row["sites"],
                        winner=row["winner"],
                        margin=row["margin"],
                    )
                )
        if (
            who[0] == AK
            and who[1] in RUNS
            and (bounds[0] == 22 or key.startswith(("I13868_", "I14903_")))
        ):
            audit_reads(key, who, bounds, d, ix, models, checks, opposite)
        print(key, phased[-1], flush=True)
    write(OUT / "models.tsv", models)
    write(OUT / "phase.tsv", phased)
    write(OUT / "substitutes.tsv", peers)
    write(OUT / "depth.tsv", checks)
    write(OUT / "read_conflicts.tsv", opposite, ["locus", "source", "bp", "tv", "counts"])
    files = [record(STAGE, "medieval/" + STAGE.name)]
    files.extend(
        record(WORK / "reads" / (run + ".sra"), f"PRJEB53475/{sample}/{run}.sra")
        for sample, run in RUNS.items()
    )
    f = record(
        WORK / "reads/I34375.TW.bam"
        if (WORK / "reads/I34375.TW.bam").exists()
        else FOCAL / "bams/I34375.TW.bam",
        "PRJEB106907/ERR16127932.bam",
    )
    assert f["sha256"] == "a6073c0b7d690280912807f91c91d33ed6185fb6728179358412d7cf6b1cf231"
    write(WORK / "read_inputs.tsv", files + [f])


if __name__ == "__main__":
    main()
