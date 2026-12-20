"""Evaluate the preselected Croatian interval without using the reconstructed path."""
import numpy as np

from counts import OUT, IDS, load_sample, mapping, save
from epi_reads import matched


def audit(p, x, y):
    # The earlier fit had 659,652 eligible loci. The other two sets never entered that fit.
    c4 = np.flatnonzero(p.chrom == 4)
    cm, tv = p.cm[c4], p.tv[c4]
    prior = p.original[c4]
    discovery_grid = np.zeros(len(p.chrom), bool)
    discovery_grid[p.take] = True
    on_grid = discovery_grid[c4]
    track = np.where(prior, 0, np.where(on_grid, 1, 2))
    group = track*2+tv.astype(int)
    for sample in (x, y):
        group = group*6+np.searchsorted([1, 2, 5, 9, 14], sample.depth[c4])
    valid = (x.g[c4] >= 0) & (y.g[c4] >= 0)
    opposite = abs(x.g[c4]-y.g[c4]) == 2
    credible = (x.g[c4] != 1) & (y.g[c4] != 1)
    high = valid & x.high[c4] & y.high[c4]
    masks = [("full", 70.72, 125.84), ("core", 80.22, 92.22),
             ("left", 70.72, 80.22), ("right", 92.22, 125.84)]
    for i in range(11):
        a = 70.72+5*i
        masks.append((f"bin{i+1:02}", round(a, 2), round(a+5, 2) if i < 10 else 125.84))
    outside = (cm < 70.72) | (cm >= 125.84)
    for name, lo, hi in masks:
        inside = (cm >= lo) & (cm < hi)
        for markers, subset in (("all", np.ones_like(tv)), ("tv", tv), ("discovery", prior),
                                ("withheld", on_grid & ~prior), ("additional", ~on_grid),
                                ("unused", ~prior), ("unused_tv", ~prior & tv)):
            for depth, keep in (("called", valid), ("high", high), ("unanimous", x.unanimous[c4] & y.unanimous[c4])):
                chosen = subset & keep
                focal = np.flatnonzero(chosen & inside)
                control = np.flatnonzero(chosen & outside)
                matched_data = matched(focal, control, group, opposite)
                yield dict(region=name, lo=lo, hi=hi, markers=markers, depth=depth, sites=len(focal),
                           both_homozygous=int(credible[focal].sum()), conflicts=int(opposite[focal].sum()),
                           background_sites=len(control), background_conflicts=int(opposite[control].sum()),
                           **matched_data)


if __name__ == "__main__":
    p = mapping()
    save(OUT/"conflicts.tsv", audit(p, *(load_sample(k, p) for k in IDS[:2])))
