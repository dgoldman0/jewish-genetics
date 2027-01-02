"""Inject fixed-interval copies one at a time into the completed full-window search."""

import numpy as np
from common import read, write

from prepare import OUT, WORK, N, inside
from survey import frequencies, scalar


def main():
    d = dict(np.load(WORK / "interval.npz"))
    a = np.load(WORK / "reconstruction.npz")
    calls = np.load(WORK / "calls.npy", mmap_mode="r")
    panel = read(WORK / "people.tsv")
    w = inside(d, N) & (a["allele"] >= 0) & (calls < 3).any(0)
    bp = d["bp"][w]
    tv = d["tv"][w]
    even = ((bp.astype(np.int64) - N[0]) * 10 // (N[1] - N[0] + 1)) % 2 == 0
    x = np.ascontiguousarray(calls[:, w])
    f = frequencies(panel, x)
    has = np.array([r["status"] == "search" for r in panel])
    modes = {"combined": np.ones(len(bp), bool), "ancient": a["base"][w] >= 0}
    for mask in modes.values():
        for test, minimum in [(even, 50), (~even, 50), (~even & tv, 12)]:
            has &= (x[:, mask & test] < 3).sum(1) >= minimum
    rng = np.random.default_rng(42368)
    ids = rng.choice(np.flatnonzero(has), 2000, replace=False)
    probs = f[ids]
    actual = x[ids]
    allele = 2 * a["allele"][w]
    donor = rng.random(actual.shape) < 0.5
    limits = read(OUT / "limits.tsv")
    top = read(OUT / "candidates.tsv")
    rows = []
    for truth, span in [("absent", bp < 0), ("first_half", bp <= sum(N) // 2), ("full", bp > 0)]:
        # Keep actual nonmatching backgrounds, including any real unrecognized copies.
        observed = np.where(donor & span & (actual != 3), allele, actual)
        final = np.ones(len(ids), bool)
        for key, mask in modes.items():
            cutoff = float(
                next(
                    r["discovery"]
                    for r in top
                    if r["template"] == key and r["window"] == "full" and r["rank"] == "25"
                )
            )
            threshold = max(
                float(r["p95"])
                for r in limits
                if r["template"] == key and r["window"] in ["full", "any"]
            )
            dis, hid, tr = [
                scalar(observed[:, s], probs[:, s], allele[s] // 2)
                for s in [mask & even, mask & ~even, mask & ~even & tv]
            ]
            rank = dis > cutoff
            pos = rank & (hid > 0) & (tr > 0)
            final &= pos & (np.minimum(dis, hid) > threshold)
            rows.append(
                dict(
                    added=truth,
                    template=key,
                    trials=len(ids),
                    eligible=has.sum(),
                    nominated=rank.sum(),
                    positive=pos.sum(),
                    over_limit=(pos & (np.minimum(dis, hid) > threshold)).sum(),
                    both=final.sum() if key == "ancient" else "NA",
                )
            )
    write(OUT / "detection.tsv", rows)


if __name__ == "__main__":
    main()
