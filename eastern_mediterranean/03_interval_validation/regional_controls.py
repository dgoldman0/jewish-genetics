"""Compare the central Syrian window to four windows outside the prior chromosome 9 calls."""
import numpy as np

from syria import OUT, WORK, IDS, LABELS, mapping, observations, read, save, sha, check
from regions import WINDOWS, prefix

NAMES = {"before": ("before1", "before2"), "": ("left", "core", "right"), "after": ("after1", "after2")}


def analyze(p, area):
    lo, hi, first, end, _ = WINDOWS[area]
    samples = [prefix(area)+k for k in IDS[2:]]
    paths = [WORK/(sample+".depth.npy") for sample in samples]
    for sample, path in zip(samples, paths, strict=True):
        row, = read(OUT/(sample+"_qc.tsv"))
        check(sha(path) == row["sha256"], ("Depth record", sample))
    a, b = [np.load(path, mmap_mode="r") for path in paths]
    check(a.shape == b.shape == (end-first+1,4), "Region shape")
    ix = p.take[p.chrom[p.take] == 9]
    base, cm = p.bp[ix], p.cm[ix]
    outer = base[(cm >= lo) & (cm < hi)]
    check((outer[0], outer[-1]) == (first, end) and np.all(np.diff(cm) >= 0), area)
    markers = p.bp[(p.chrom == 9) & (p.bp >= first) & (p.bp <= end)]
    panel = np.zeros(len(a), bool)
    panel[markers-first] = True
    # Map the two ends to single-base coordinates. Index internal cuts using the
    # first integer position assigned to each 12 cM window by linear interpolation.
    cuts = [0]
    for i in range(1, len(NAMES[area])):
        edge = lo+12*i
        k = np.searchsorted(cm, edge)
        start = int(np.ceil(np.interp(edge, cm[k-1:k+1], base[k-1:k+1])))
        check(np.interp(start-1,base,cm) < edge <= np.interp(start,base,cm), "Map boundary")
        cuts.append(start-first)
    cuts.append(len(a))
    for i, name in enumerate(NAMES[area]):
        start, stop = cuts[i:i+2]
        totals = np.zeros((2, len(LABELS)))
        diversity = np.zeros(2, dtype=np.int64)
        for j in range(start, stop, 300000):
            s = slice(j,min(stop,j+300000))
            x, y = a[s], b[s]
            ny = y.sum(axis=1)
            keep = ~panel[s] & (ny >= 6)
            purines = y[:,0].astype(int)+y[:,2]
            diversity += [keep.sum(), (keep & (purines >= 2) & (ny >= purines+2)).sum()]
            shared = ~panel[s] & (ny >= 2) & (x.sum(axis=1) > 0)
            values = observations(x[shared].astype(float), y[shared].astype(float))
            totals[0] += values.sum(axis=0)
            totals[1] += values[keep[shared]].sum(axis=0)
        loc = dict(region=name, start_cm=round(lo+12*i,2), end_cm=round(lo+12*(i+1),2),
                   start_bp=first+start, end_bp=first+stop-1)
        yield loc, totals, diversity


def main():
    p = mapping()
    pairs, hetero = [], []
    windows = [item for area in NAMES for item in analyze(p, area)]
    outer = [w for w in windows if w[0]["region"].startswith(("before","after"))]
    windows.append((dict(region="exterior", start_cm="-", end_cm="-", start_bp="-", end_bp="-"),
                    sum(w[1] for w in outer), sum(w[2] for w in outer)))
    for loc, totals, diversity in windows:
        n, mixed = map(int, diversity)
        hetero.append(dict(**loc, sites=n, mixed=mixed, mixed_per_million=round(1e6*mixed/n, 5)))
        for depth, data in zip(("all","high"), totals, strict=True):
            sites, between, within, x, y = map(float, data)
            pairs.append(dict(**loc, depth=depth, sites=int(sites), between=round(between,9),
                within=round(within,9), between_tv=round(x,9), within_tv=round(y,9),
                between_per_million_tv=round(1e6*x/sites,5), within_per_million_tv=round(1e6*y/sites,5),
                ratio=round(between/within,7), ratio_tv=round(x/y,7)))
    for prior in read(OUT/"syria.tsv"):
        if prior["markers"] == "outside" and prior["region"] != "flanks":
            row, = [r for r in pairs if all(r[k] == prior[k] for k in ("region","depth"))]
            check(all(abs(row[k]-float(prior[k])) < 1e-6 for k in LABELS), "Original window")
    save(OUT/"syria_exterior.tsv", pairs)
    save(OUT/"syria_diversity.tsv", hetero)
    for area in ("before","after"):
        tag = prefix(area)
        save(OUT/(tag+"sources.tsv"), [read(OUT/(tag+k+"_region.tsv"))[0] for k in IDS[2:]])


if __name__ == "__main__":
    main()
