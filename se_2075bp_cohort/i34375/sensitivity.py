"""Depth-conditioned conflict check and dependence on marker spacing in the read test."""

import numpy as np

from common import CORE, OUT, TRIO, WORK, read, write
from copies import pileup, read_lk, scores, table
from diploid import thin


def predict_conflict(p, counts):
    """Probability of >=5 reads, unanimous and opposite in A and B, given observed depths."""
    ab = counts[:, :2, :]
    n = ab.sum(2)
    mask = (n >= 5).all(1)
    u = np.array([0.01, 0.5, 0.99])
    ref = (1 - u) ** n[mask, :, None]
    alt = u ** n[mask, :, None]
    disagree = ref[:, 0, :, None] * alt[:, 1, None, :] + alt[:, 0, :, None] * ref[:, 1, None, :]
    opposite = (ab[mask].min(2) == 0).all(1) & (ab[mask].argmax(2).sum(1) == 1)
    for model, prob in table(p[mask], 2).items():
        rate = (disagree * prob).sum((1, 2))
        # Independent-marker approximation to the distribution of the conflict count.
        mass = np.array([1.0])
        for r in rate:
            mass = np.convolve(mass, [1 - r, r])
        yield dict(
            model=model,
            covered=int(mask.sum()),
            observed=int(opposite.sum()),
            expected=round(rate.sum(), 3),
            low=int((mass.cumsum() < 0.025).sum()),
            high=int((mass.cumsum() < 0.975).sum()),
        )


def contrast(d, f, source, counts, trim):
    valid = (counts.sum(2) > 0).all(1) & (f >= 0.05) & (f <= 0.95)
    ll = read_lk(counts)
    cm = d["cm"]
    for label, mask in [("all", valid), ("tv", valid & d["tv"])]:
        for part, sub in [
            ("whole", mask),
            ("omit4", mask & (d["bp"] < CORE[1] + 0.75 * (CORE[2] - CORE[1] + 1))),
        ]:
            # Alternate left/right greedy spacing, then random subsets retained before spacing.
            rng = np.random.default_rng(34375)
            margins = []
            for i in range(102):
                use = sub if i < 2 else sub & (rng.random(len(cm)) < 0.8)
                if i % 2:
                    keep = len(cm) - 1 - thin(-cm[::-1], use[::-1])
                else:
                    keep = thin(cm, use)
                _, log = scores(f[keep], ll[keep])
                v = log.sum(0)
                margins.append(v[-1] - max(v[:-1]))
            margin = np.array(margins[2:])
            yield dict(
                source=source,
                trim=trim,
                markers=label,
                part=part,
                left=round(margins[0], 3),
                right=round(margins[1], 3),
                resamples=len(margin),
                positive=int((margin > 0).sum()),
                q10=round(np.quantile(margin, 0.1), 3),
                median=round(np.median(margin), 3),
                q90=round(np.quantile(margin, 0.9), 3),
            )


def main():
    d = dict(np.load(WORK / "core22.npz"))
    names = [r["person"] for r in read(OUT / "people.tsv")]
    ix = [names.index(s) for s in TRIO]
    full = np.stack([pileup(name, 22, d) for name in TRIO], axis=2)
    refs = np.delete(d["raw"], ix, axis=1)
    n = (refs < 3).sum(1)
    f = np.where(n >= 10, ((refs == 2).sum(1) + 0.5) / (n + 1), np.nan)
    # Also keep a smoothed medieval diploid frequency for markers outside the capture grid.
    ref_gp = np.delete(d["gp"], ix, axis=1)
    imputed = (0.5 + (ref_gp[:, :, 1] + 2 * ref_gp[:, :, 2]).sum(1)) / (1 + 2 * ref_gp.shape[1])
    rows, sites, tests = [], [], []
    for t, trim in enumerate([2, 5]):
        counts = full[t]
        for label, freq in [
            ("reference", d["af"]),
            ("medieval_observed", f),
            ("medieval_imputed", imputed),
        ]:
            tests.extend(contrast(d, freq, label, counts, trim))
            mask = np.isfinite(freq)
            for r in predict_conflict(np.clip(freq[mask], 0.001, 0.999), counts[mask]):
                rows.append(dict(trim=trim, source=label, **r))
        c = counts[:, :2, :]
        bad = (c.min(2) == 0).all(1) & (c.sum(2) >= 5).all(1) & (c.argmax(2).sum(1) == 1)
        for i in np.where(bad)[0]:
            for j, name in enumerate(TRIO):
                gp = d["gp"][i, ix[j]]
                sites.append(
                    dict(
                        trim=trim,
                        bp=d["bp"][i],
                        ref=d["ref"][i],
                        alt=d["alt"][i],
                        person=name,
                        ref_reads=counts[i, j, 0],
                        alt_reads=counts[i, j, 1],
                        p_ref=gp[0],
                        p_het=gp[1],
                        p_alt=gp[2],
                    )
                )
    write(OUT / "depth_model.tsv", rows)
    write(OUT / "disagreements.tsv", sites)
    write(OUT / "spacing.tsv", tests)


if __name__ == "__main__":
    main()
