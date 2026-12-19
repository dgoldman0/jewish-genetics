"""Version 1. Conditional distributions over historical recipients.

Input rows are participants from one comparison series. Each column is one
historical individual. Only training data enter fit() or predict().
"""
from dataclasses import dataclass

import numpy as np


def normalize(a):
    return a / a.sum(axis=1, keepdims=True)


@dataclass(frozen=True)
class Placement:
    counts: np.ndarray
    pooled: np.ndarray
    panel: np.ndarray
    weights: np.ndarray

    def predict(self, graph_cm=None):
        """Distribute each training event across recipients, then add four panel events."""
        w = self.weights
        if graph_cm is not None:
            g = np.asarray(graph_cm, dtype=float)
            if (g.shape != w.shape or not np.isfinite(g).all() or (g < 0).any()
                    or g.diagonal().any() or not np.array_equal(g, g.T)):
                raise ValueError("Expected symmetric nonnegative sharing with zero diagonal")
            w = w * (1 + np.minimum(g / 40, 1))
        # For person i and training recipient j, the normalizer is sum_k q_ik w_jk.
        borrowed = (self.counts / (self.panel @ w.T)) @ w
        return normalize(self.panel * (4 + borrowed))


def fit(counts, panels, strata):
    """Fit pooled and modern-panel frequencies, excluding the focal participant."""
    x = np.asarray(counts, dtype=float)
    if (x.shape != (len(panels), len(strata)) or not x.size or
            not np.isfinite(x).all() or (x < 0).any() or (x != np.floor(x)).any()):
        raise ValueError("Expected a nonempty participant by recipient count matrix")
    pooled = normalize(x.sum(axis=0) - x + .5)
    peers = np.equal.outer(panels, panels)
    np.fill_diagonal(peers, False)
    panel = normalize(peers @ x + 10 * pooled)
    return Placement(x, pooled, panel, 1.0 + np.equal.outer(strata, strata))


def losses(prediction, withheld):
    """Average bits over each person's events. Unscored people have NaN loss."""
    y = np.asarray(withheld, dtype=float)
    if (prediction.shape != y.shape or (prediction <= 0).any()
            or not np.allclose(prediction.sum(axis=1), 1) or (y < 0).any()
            or not np.isfinite(y).all()):
        raise ValueError("Invalid predictions or withheld counts")
    total = y.sum(axis=1)
    bits = -(y * np.log2(prediction)).sum(axis=1)
    return np.divide(bits, total, out=np.full_like(bits, np.nan), where=total > 0)


def shuffle_test(fitted, graph, withheld, strata, seed, draws=999):
    """Relabel the same graph within strata. Lower conditional loss is better."""
    rng = np.random.Generator(np.random.PCG64(seed))
    blocks = [np.flatnonzero(np.asarray(strata) == s) for s in sorted(set(strata))]
    order = np.arange(len(strata))
    observed = np.nanmean(losses(fitted.predict(graph), withheld))
    count = 0
    for _ in range(draws):
        for block in blocks:
            order[block] = rng.permutation(block)
        permuted = fitted.predict(graph[np.ix_(order, order)])
        count += np.nanmean(losses(permuted, withheld)) <= observed + 1e-12
    return (1 + count) / (1 + draws)


def interval(gains, panels, seed, draws=2000):
    """Paired percentile interval conditional on the fitted predictions."""
    rng = np.random.Generator(np.random.PCG64(seed))
    totals = np.zeros(draws)
    for label in sorted(set(panels)):
        group = gains[(np.asarray(panels) == label) & np.isfinite(gains)]
        if len(group):
            totals += rng.choice(group, size=(draws, len(group))).sum(axis=1)
    return np.percentile(totals / np.isfinite(gains).sum(), [2.5, 97.5])
