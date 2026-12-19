"""Genome-wide calibration and per-chromosome mismatch on direct calls."""
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
import hashlib
import math
from pathlib import Path
import sys
import numpy as np
from records import require, number, restricted, save


class Panel:
    def __init__(self, reg, tables, files):
        with np.load(files["matrix"]) as z:
            require(list(z["genetic_id"]) == reg.ids, "matrix order")
            packed = z["packed_mat"]
            chrom, bp, tv, cm = [z[k] for k in ("chrom", "bp37", "is_tv", "cm")]
        for x, r in zip((chrom, bp, tv, cm), tables["map"], strict=True):
            require(hashlib.sha256(x.tobytes()).hexdigest() == r["sha256"], r["source"])
        cm = cm.astype("d")
        if cm.max() < 10:
            cm *= 100
        require(200 < cm[chrom == 1].max() < 350, "centimorgan map")
        keep = ~(((chrom == 6) & (bp >= 25000000) & (bp <= 35000000)) |
                 ((chrom == 8) & (bp >= 7000000) & (bp <= 13000000)))
        self.bg = np.array([i for i, r in enumerate(reg.rows) if r["role"] == "BG_HISTORICAL"])
        require(len(self.bg) == 5876, "frequency panel")
        # Counts per packed byte avoid materializing the unfiltered panel twice.
        called = np.zeros((packed.shape[1], 4), "i4")
        alt = np.zeros_like(called)
        for i in range(0, len(self.bg), 128):
            block = packed[self.bg[i:i+128]]
            for j in range(4):
                g = (block >> (6-2*j)) & 3
                called[:, j] += (g != 3).sum(0, dtype="i4")
                g[g == 3] = 0
                alt[:, j] += g.sum(0, dtype="i4")
        count = called.ravel()[:len(bp)]
        f = alt.ravel()[:len(bp)] / (2*np.maximum(1, count))
        keep &= (count >= 50) & (2*f*(1-f) >= .02)
        self.ch, self.bp, self.cm, self.tv = chrom[keep], bp[keep], cm[keep], tv[keep]
        self.f = f[keep]
        self.h = (2*self.f*(1-self.f)).astype("f")
        self.blk = self.ch.astype("i4")*1000 + self.bp//5000000
        self.slices = []
        for c in range(1, 23):
            ind = np.flatnonzero(self.ch == c)
            require(ind[-1] - ind[0] + 1 == len(ind) and np.all(np.diff(self.cm[ind]) >= 0), c)
            self.slices.append((c, int(ind[0]), int(ind[-1]+1)))
        self.g = np.empty((len(reg.ids), int(keep.sum())), "u1")
        pos = np.flatnonzero(keep)
        def decode(ix):
            buffer = np.empty(packed.shape[1]*4, "u1")
            for i in ix:
                for j in range(4):
                    buffer[j::4] = (packed[i] >> (6-2*j)) & 3
                self.g[i] = buffer[pos]
        with ThreadPoolExecutor(4) as pool:
            list(pool.map(decode, np.array_split(np.arange(len(reg.ids)), 4)))
        print("Filtered grid", self.g.shape, int(self.tv.sum()), "transversions", flush=True)


def reference(reg, bg):
    rng = np.random.default_rng(2026)
    groups = defaultdict(list)
    for i in bg:
        r = reg.rows[i]
        if (int(r["snps_1240k"]) >= 250000 and not restricted(reg.ids[i])
                and math.isfinite(number(r["lat"]))):
            groups[r["country"]].append(i)
    ids = []
    for k in sorted(groups):
        rng.shuffle(groups[k])
        ids.extend(groups[k][:22])
    rng.shuffle(ids)
    return np.sort(ids[:500])


def calibrate(panel, reg, files, out):
    sys.path.insert(0, str(files["screen"].parent))
    import stage2_jewish_and_historical_screen as primary
    require(files["screen"].resolve() == Path(primary.__file__).resolve(), "calibration code")
    ref = reference(reg, panel.bg)
    size = len(reg.ids)
    def rows(ix):
        return primary.pairwise_block_R(panel.g, panel.h, panel.tv, panel.slices, ix, ref)[:6]
    with ThreadPoolExecutor(4) as pool:
        parts = list(pool.map(rows, np.array_split(np.arange(size), 12)))
    loc = np.array([r["locality"] for r in reg.rows])
    lat, lon = [np.radians([number(reg.rows[i][k]) for i in ref]) for k in ("lat", "lon")]
    p, q = np.triu_indices(len(ref), 1)
    h = (np.sin((lat[p]-lat[q])/2)**2 +
         np.cos(lat[p])*np.cos(lat[q])*np.sin((lon[p]-lon[q])/2)**2)
    far = 12742*np.arcsin(np.sqrt(h)) >= 1000
    result, logs = [], []
    for key, offset, floor, distant in [("all", 0, 3000, 10000), ("tv", 3, 600, 2000)]:
        ov, exp, ratio = [np.concatenate([a[k] for a in parts]) for k in range(offset, offset+3)]
        base = np.full(size, np.nan)
        for i in range(size):
            mask = (loc[ref] != loc[i]) & (ov[i] >= floor) & np.isfinite(ratio[i])
            if mask.sum() >= 20:
                base[i] = np.median(ratio[i, mask])
        median = np.nanmedian(base[ref])
        base[~np.isfinite(base)] = median
        ok = far & (ov[ref[p], q] >= distant) & np.isfinite(ratio[ref[p], q])
        i, j = ref[p[ok]], q[ok]
        x = ratio[i, j] / (base[i]*base[ref[j]]/median)
        e = exp[i, j].astype("d")
        high = e >= np.percentile(e, 75)
        def mad(v):
            return 1.4826*np.median(np.abs(v-np.median(v)))
        noise = max(1e-5, mad(x[high])**2 - 1/np.median(e[high]))
        center = np.median(x)
        scale = mad((center-x)/np.sqrt(1/e+noise))
        result.append((base, median, center, noise, scale))
        logs.append(dict(markers=key, sites=int(panel.tv.sum()) if offset else len(panel.f),
                         reference=len(ref), distant=len(x), baseline=round(median, 8),
                         center=round(center, 8), floor_sd=round(math.sqrt(noise), 8),
                         scale=round(scale, 8)))
    save(out, "calibration", logs)
    print("Calibration", logs, flush=True)
    return result


def per_chromosome(panel, aa, bb):
    """N, expected and observed mismatches for every chromosome, in both marker sets."""
    def one(slab):
        c, lo, hi = slab
        g = panel.g[aa, lo:hi]
        h, tv = panel.h[lo:hi], panel.tv[lo:hi]
        stats = np.empty((2, 3, len(aa), len(bb)), "d")
        # Mismatch = (joint calls minus signed genotype product) / 2.
        for start in range(0, len(bb), 512):
            stop = min(len(bb), start+512)
            b = panel.g[bb[start:stop], lo:hi]
            for k, ix in enumerate((slice(None), tv)):
                a1, b1 = g[:, ix], b[:, ix]
                ma, mb = (a1 != 3).astype("f"), (b1 != 3).astype("f")
                xa, xb = (a1.astype("f")-1)*ma, (b1.astype("f")-1)*mb
                n = ma @ mb.T
                stats[k, 0, :, start:stop] = n
                stats[k, 1, :, start:stop] = (ma*h[ix]) @ mb.T
                stats[k, 2, :, start:stop] = (n - xa @ xb.T)*.5
        return stats
    with ThreadPoolExecutor(4) as pool:
        return np.stack(list(pool.map(one, panel.slices)))


def ratios(stats, calibration, a, b):
    scores = {}
    for name, (n, e, d), (base, median, center, noise, scale) in zip(
            ("all", "tv"), stats, calibration, strict=True):
        factor = base[a]*base[b]/median
        r = d / np.maximum(e, 1e-9) / factor
        z = (center-r) / (scale*np.sqrt(1/np.maximum(e, 1)+noise))
        scores.update({name+"_n": n, name+"_factor": factor, name+"_r": r, name+"_z": z})
    scores["ok"] = (scores["all_n"] >= 3000) & (scores["tv_n"] >= 600)
    return scores


def drops(by_chr):
    e, d = by_chr[:, 0, 1], by_chr[:, 0, 2]
    x = np.where(e >= 30, d / np.maximum(e, 1), np.nan)
    valid = np.isfinite(x).any(axis=0)
    top = np.ones(x.shape[1])
    top[valid] = np.nanpercentile(x[:, valid], 75, axis=0)
    z = (1 - x / np.maximum(top, 1e-9)) * np.sqrt(e/.70)
    z = np.where((e >= 50) & np.isfinite(z), np.maximum(0, z), 0)
    return np.partition(z, -3, axis=0)[-3:].sum(0)


def screens(panel, reg, calibration, out):
    starts = sorted(reg.starts)
    others = list(reg.people)
    aa = np.array([reg.index[k] for k in starts])
    bb = np.array([reg.index[k] for k in others])
    ai = {name: i for i, name in enumerate(starts)}
    bi = {name: i for i, name in enumerate(others)}
    i, j = np.array([(ai[a], bi[b]) for a, b in reg.pairs]).T
    by_chr = per_chromosome(panel, aa, bb)[:, :, :, i, j]
    # Advanced indexing keeps the pair dimension last.
    require(by_chr.shape == (22, 2, 3, len(i)), by_chr.shape)
    total = by_chr.sum(0)
    full = ratios(total, calibration, aa[i], bb[j])
    full["drop"] = drops(by_chr)
    reduced = total.copy()
    for c in range(1, 23):
        active = {x for x in reg.starts if c in reg.chroms[x]}
        if active:
            omit = np.array([a in active or b in active for a, b in reg.pairs])
            reduced[:, :, omit] -= by_chr[c-1][:, :, omit]
    masked = ratios(reduced, calibration, aa[i], bb[j])
    checks = []
    for k in np.linspace(0, len(i)-1, 24, dtype=int):
        a, b = reg.pairs[k]
        for label, omitted, s in [("full", set(), total), ("held", reg.omitted(a, b), reduced)]:
            x, y = panel.g[aa[i[k]]], panel.g[bb[j[k]]]
            m = (x != 3) & (y != 3) & ~np.isin(panel.ch, sorted(omitted))
            for t, idx in enumerate((m, m & panel.tv)):
                xi, yi = x[idx]*.5, y[idx]*.5
                direct = [idx.sum(), panel.h[idx].sum(dtype="d"), (xi+yi-2*xi*yi).sum()]
                measured = s[t, :, k]
                require(np.allclose(direct, measured, rtol=.00001, atol=.0001), (a, b, direct, measured))
                checks.append(dict(start=a, other=b, panel=label, markers=("all", "tv")[t],
                                   n=int(direct[0]), mismatches=direct[2],
                                   expected=round(direct[1], 6), fast_expected=round(measured[1], 6)))
    save(out, "arithmetic", checks)
    tech = []
    for control in reg.tech:
        a, b = control["iid1"], control["iid2"]
        u, v = reg.index[a], reg.index[b]
        s = per_chromosome(panel, np.array([u]), np.array([v])).sum(0)[:, :, 0, 0]
        z = ratios(s, calibration, u, v)
        row = dict(first=a, second=b)
        for key in ("all", "tv"):
            ov, r = int(z[key+"_n"]), round(float(z[key+"_r"]), 4)
            require(ov == int(control["ov_"+key]) and abs(r-float(control["Rdc_"+key])) < .00011,
                    (a, b, key, ov, r))
            row["overlap_"+key], row["ratio_"+key] = ov, r
        tech.append(row)
    save(out, "duplicates", tech)
    return full, masked
