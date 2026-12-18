"""Matched-site f4 residuals and sequencing controls from the public genotypes."""
from hashlib import sha256
from itertools import product

import numpy as np

from tables import EU, ME, PL, REFS, PAIRS, HERE, OUT, audit_models, read, write


def variants(roster):
    def members(group):
        return [r["genetic_id"] for r in roster if r["group"] == group]

    eu, me, pl = map(members, (EU, ME, PL))
    yield "primary", eu, me, pl
    for i, j in product(("I13869.AG","I14904.AG"), ("I14850.AG","I14853.AG")):
        yield f"omit_{i}_{j}", [x for x in eu if x not in (i,j)], me, pl
    yield "1240k_only", [x for x in eu if not x.endswith(".TW")], [x for x in me if not x.endswith(".TW")], pl
    yield "swap_three_SG", [x.replace(".AG",".SG") if x.split(".")[0] in PAIRS else x for x in eu], me, pl
    yield "restricted_Poland", eu, me, [r["genetic_id"] for r in roster if r["restricted_poland"] == "True"]
    for x in eu + me:
        yield f"omit_{x}", [i for i in eu if i != x], [i for i in me if i != x], pl


def frequency(mat):
    n = (mat < 3).sum(axis=0, dtype=np.int32)
    total = mat.sum(axis=0, dtype=np.int32) - 3 * (len(mat) - n)
    return np.divide(total, 2*n, out=np.full(n.shape, np.nan), where=n > 0)


class Blocks:
    """Split a shared site set into transversions and other sites within 5 cM blocks."""
    def __init__(self, mask, label, tv):
        self.labels, ix = np.unique(label[mask], return_inverse=True)
        self.bins = 2*ix + tv[mask]
        self.n = self.reduce(None)

    def reduce(self, values):
        return np.bincount(self.bins, weights=values, minlength=len(self.labels)*2).reshape(-1,2)

    def summarize(self, values, mode):
        sums, n = (values.sum(axis=1), self.n.sum(axis=1)) if mode == "all" else (values[:,1], self.n[:,1])
        sums, n = sums[n > 0], n[n > 0]
        size = n.sum()
        estimate = sums.sum() / size
        # For the site mean, the unequal-block jackknife pseudovalue is the block mean.
        se = np.sqrt(np.mean((sums/n - estimate)**2 / (size/n - 1)))
        return dict(sites=size, blocks=len(n), f4=f"{estimate:.12g}", se=f"{se:.12g}", z=f"{estimate/se:.7f}")


def record_blocks(b, components):
    rows = []
    for i, code in enumerate(b.labels):
        for j, kind in enumerate(("transition","transversion")):
            if b.n[i,j]:
                rows.append(dict(chromosome=code//1000, start_cm=5*(code%1000), kind=kind, sites=b.n[i,j],
                                 **{k: f"{v[i,j]:.15g}" for k, v in components.items()}))
    write("primary_blocks", rows)


def decisions(rows):
    result = []
    for ref in REFS:
        for mode, cutoff in (("all", 3), ("tv", 2)):
            sub = [r for r in rows if r["mode"] == mode and r["reference"] == ref
                   and r["test"] == "residual"]
            main, = [r for r in sub if r["variant"] == "primary" and r["weight"] == .31]
            low = min(sub, key=lambda r: float(r["z"]))
            z = float(main["z"])
            positive = float(low["z"]) > 0
            result.append(dict(reference=ref, mode=mode, z=z, threshold=cutoff if ref != "Yoruba" else 0,
                               positive_all_variants=positive, min_z=low["z"], min_variant=low["variant"],
                               min_weight=low["weight"], passed=positive and (ref=="Yoruba" or z >= cutoff)))
    write("decisions", result)
    print("All registered conditions met:", all(r["passed"] for r in result))


def main():
    roster = read(OUT / "roster.tsv")
    with np.load(HERE / "work/public.npz") as f:
        g, block, tv = f["g"], f["block"], f["tv"]
    assert sha256(g.tobytes()).hexdigest() == read(OUT / "inputs.tsv")[-2]["sha256"]
    ix = {r["genetic_id"]: j for j,r in enumerate(roster)}

    def select(ids):
        return g[[ix[k] for k in ids]]

    modern = {name: frequency(select([r["genetic_id"] for r in roster if r["group"] == name]))
              for name in ("Han",) + REFS}
    valid = np.logical_and.reduce([np.isfinite(v) for v in modern.values()])
    common = valid.copy()
    sets = list(variants(roster))
    for ids in {tuple(ids) for _, *groups in sets for ids in groups}:
        common &= np.any(select(ids) < 3, axis=0)
    assert set(block[common]//1000) == set(range(1,23))
    print("Common markers:", common.sum(), "transversions:", (common & tv).sum())
    b = Blocks(common, block, tv)
    axes = {ref: (modern["Han"] - modern[ref])[common] for ref in REFS}
    results, positive = [], []
    for name, eu, me, pl in sets:
        u, m, p = (frequency(select(ids))[common] for ids in (eu, me, pl))
        raw, proxy = u - m, p - m
        parts = {}
        polar = b.reduce(raw * (p - modern["Mbuti"][common]))
        parts["polish_control"] = polar
        for mode in ("all","tv"):
            positive.append(dict(variant=name, mode=mode, **b.summarize(polar, mode)))
        for ref, axis in axes.items():
            x, y = b.reduce(raw * axis), b.reduce(proxy * axis)
            parts["eu_me_"+ref] = x
            parts["pl_me_"+ref] = y
            for label, weight, val in [("EU_ME",0,x),("PL_ME","NA",y)] + [
                    ("residual", a, x - a*y) for a in (.20,.31,.40)]:
                for mode in ("all","tv"):
                    results.append(dict(variant=name, n_eu=len(eu), n_me=len(me), n_pl=len(pl), mode=mode,
                                        reference=ref, test=label, weight=weight, **b.summarize(val, mode)))
        if name == "primary":
            record_blocks(b, parts)
    # At each locus, compare exactly the people called in both assays.
    ag, sg = [select([k+suffix for k in PAIRS]) for suffix in (".AG",".SG")]
    both = (ag < 3) & (sg < 3)
    mask = valid & both.any(axis=0)
    paired = Blocks(mask, block, tv)
    assay_delta = ((sg.astype(float)-ag)*both).sum(axis=0)[mask] / (2*both.sum(axis=0)[mask])
    assays = []
    for ref in REFS:
        vals = paired.reduce(assay_delta * (modern["Han"]-modern[ref])[mask])
        for mode in ("all","tv"):
            assays.append(dict(reference=ref, mode=mode, **paired.summarize(vals,mode)))
    write("assay_pairs", assays)
    write("polish_control", positive)
    write("affinities", results)
    decisions(results)
    audit_models()


if __name__ == "__main__":
    main()
