"""Challenge a four-person copy on the imputed and raw observations."""
from itertools import combinations, product
import numpy as np

from register import OUT, read, save
from diagnostics import (HIST, MODERN, arrays, slab, dosage, project, build_consensus_template)
from genetic_kinship.phase_review import (
    PhasedDiploid, SingleAllele, UnphasedDiploid, review_phase, study40_replay_config,
)


def main():
    d, modern = (dict(np.load(p)) for p in (HIST, MODERN))
    raw = dict(zip(d["ids"], d["g"]))
    full = arrays(d, modern)
    tests = {r["test"]: r for r in read(OUT/"intervals.tsv")}
    result, fixed = [], []
    for t, group in (("T17", ["B0324", "B0418", "B0462"]), ("T26", ["B0265", "B0411"])):
        r = tests[t]
        a, cm, counts, calls = slab(d, r)
        g, mask = project(*full, a)
        tv = d["is_tv"][a]
        h1, h2 = r["first"], r["second"]
        gt = np.stack([dosage(calls[h1]), dosage(calls[h2])])
        for u, v in combinations(group, 2):
            x, y = g[int(u[1:])], g[int(v[1:])]
            _, both, oh = build_consensus_template(np.vstack([gt, x, y]))
            _, typed, opp = build_consensus_template(np.vstack([x, y]))
            # Enumerate the four fixed phase orientations. Switches in imputation
            # can introduce discrepancies even at a known shared segment.
            record = dict(test=t, first=u, second=v, modern=typed.sum(), modern_oh=opp.sum(),
                          joint=both.sum(), conflicts=oh.sum(), tv=(both & tv).sum(), tv_bad=(oh & tv).sum())
            for i, j in product((0, 1), repeat=2):
                left, right = calls[h1][:, i], calls[h2][:, j]
                wrong = (left != right) | ((x != 1) & (x != 2*left)) | ((y != 1) & (y != 2*left))
                record[f"disagree_{i}{j}"] = (both & wrong).sum()
            fixed.append(record)
            for focal, other in ((h1, h2), (h2, h1)):
                obs = raw[other][a]
                use = (typed & (calls[focal][:, 0] >= 0) & (counts.sum(1) > 0)
                       & ((obs == 0) | (obs == 2)))
                data = dict(people=[focal, u, v, other], marker_stage="unspaced",
                            chrom=d["chrom"][a][use], bp=d["bp"][a][use], cm=cm[use],
                            tv=tv[use], ones=counts[use, 0], zeros=counts[use, 1],
                            observations=[PhasedDiploid(calls[focal][use]), UnphasedDiploid(x[use]),
                                          UnphasedDiploid(y[use]), SingleAllele(obs[use]//2)])
                window = (int(r["chrom"]), float(cm.min()), float(cm.max()))
                config = study40_replay_config("PDDS", mode="challenge", run_sensitivity=False)
                res = review_phase(data, "PDDS", window, config=config)
                sp, st = res.sumprod_pooled, res.sumprod_tv
                result.append(dict(test=t, first=u, second=v, focal=focal, raw=other, joint=use.sum(),
                                   joint_tv=(tv & use).sum(), eligible=int(res.coverage.eligible),
                                   event=res.event_label, flags=",".join(res.flags) or "-",
                                   pooled=sp.map_class if sp else "-", tv=st.map_class if st else "-",
                                   p_cont=round(sp.post["continuous"], 6) if sp else "-",
                                   tv_cont=round(st.post["continuous"], 6) if st else "-"))
    save(OUT/"copy_counts.tsv", fixed)
    save(OUT/"copy_phase.tsv", result)


if __name__ == "__main__":
    main()
