"""Descriptive single-copy scores and conditional replacement experiments."""
import numpy as np

from matching import cover, fingerprint, neighbors

PARTS = ("all", "ts", "tv", "left", "right", "left_ts", "left_tv", "right_ts", "right_tv")
QUARTERS = ("q1", "q2", "q3", "q4")
REPLICATES = 20
SEED = 101640


def masks(tv, quarter):
    left = quarter < 2
    return dict(all=np.ones_like(tv), ts=~tv, tv=tv, left=left, right=~left,
                left_ts=left & ~tv, left_tv=left & tv, right_ts=~left & ~tv, right_tv=~left & tv,
                **{name: quarter == i for i, name in enumerate(QUARTERS)})


def decimal(x):
    return f"{x:.9f}" if np.isfinite(x) else "NA"


class Scores:
    def __init__(self, region, people, roots, fixed, allele, controls=None):
        self.people = people
        sites = fixed & region.projected
        raw = np.ascontiguousarray(region.raw[:, sites])
        self.hit = raw == allele[sites]
        self.called = raw >= 0
        self.masks = masks(region.tv[sites], region.quarter[sites])
        self.size = {k: self.called[:, cols].sum(axis=1) for k, cols in self.masks.items()}
        n = self.size["all"]
        self.covered = np.array([cover(n[i], self.size["tv"][i], [self.size[q][i] for q in QUARTERS])
                                 for i in range(len(people))])
        self.controls = neighbors(people, roots, n, self.covered) if controls is None else controls
        self.eligible = self.covered & np.array([p["issues"] == "ok" and len(peers) >= 30
                                               for p, peers in zip(people, self.controls)])
        self.background = self.eligible & np.array([p["group"] != "carrier" for p in people])
        ext = np.where(allele[sites], region.freq[sites], 1-region.freq[sites])
        self.prior = ext
        self.fit(ext)
        self.score()

    def fit(self, prior):
        q0 = np.empty_like(self.called, dtype=float)
        for i, pool in enumerate(self.controls):
            matches = self.hit[pool].sum(axis=0, dtype=np.uint16)
            typed = self.called[pool].sum(axis=0, dtype=np.uint16)
            q0[i] = .01 + .98 * (matches + 10*prior)/(typed + 10)
        q1 = (.99 + q0)/2
        # Log ratio at a typed site is intercept + slope * match.
        self.intercept = np.log((1-q1)/(1-q0)) * self.called
        self.slope = np.log(q1/q0) * self.called - self.intercept
        self.expected = self.intercept + self.slope*q0
        self.difference = self.slope * (q1-q0)

    def score(self):
        self.ll, self.scaled, self.base, self.delta = {}, {}, {}, {}
        observed = self.intercept + self.slope*self.hit
        for k, cols in self.masks.items():
            self.ll[k] = observed @ cols.astype(float)
            self.base[k] = self.expected @ cols.astype(float)
            self.delta[k] = self.difference @ cols.astype(float)
            self.scaled[k] = np.divide(self.ll[k]-self.base[k], self.delta[k],
                                       out=np.full(len(self.people), np.nan), where=self.delta[k] > 0)
        self.cut = {}
        for k in ("ts", "left_ts", "right_ts"):
            self.cut[k] = np.array([np.max(self.scaled[k][pool], initial=-np.inf)
                                    for pool in self.controls])
        transition = (self.ll["ts"] > 0) & (self.scaled["ts"] > self.cut["ts"])
        self.discover = self.eligible & transition
        signal = transition.copy()
        for k in ("tv", "left", "right", "all"):
            signal &= self.ll[k] > 0
        self.whole = self.eligible & signal
        self.low = ~self.covered & np.array([p["issues"] == "ok" and len(pool) >= 30
                                            for p, pool in zip(self.people, self.controls)])
        self.low_signal = self.low & signal
        self.half = {}
        for side in ("left", "right"):
            ts = side + "_ts"
            self.half[side] = (self.eligible & (self.ll[ts] > 0) & (self.ll[side+"_tv"] > 0)
                               & (self.scaled[ts] > self.cut[ts]))

    def row(self, i):
        p, pool = self.people[i], self.controls[i]
        row = {k: p[k] for k in ("master_id", "genetic_id", "group", "representative", "technology",
                                 "issues", "date_check")}
        row.update(coverage=int(self.covered[i]), peers=len(pool),
                   peer_sha256=fingerprint(self.people, pool), eligible=int(self.eligible[i]))
        for k in self.masks:
            row["n_"+k] = self.size[k][i]
            row["ll_"+k] = decimal(self.ll[k][i])
            row["s_"+k] = decimal(self.scaled[k][i])
        row["agreements"] = int(self.hit[i].sum())
        for k in self.cut:
            row["top_"+k] = decimal(self.cut[k][i])
        for k in ("ts", "tv", "all"):
            other = self.background.copy()
            other[i] = False
            if self.eligible[i]:
                row["rank_"+k] = 1 + int((self.scaled[k][other] >= self.scaled[k][i]).sum())
                row["peer_rank_"+k] = 1 + int((self.scaled[k][pool] >= self.scaled[k][i]).sum())
            else:
                row["rank_"+k] = row["peer_rank_"+k] = "NA"
        row.update(compared=int(self.background.sum()) + int(not self.background[i]),
                   discovery=int(self.discover[i]), whole=int(self.whole[i]),
                   left_only_test=int(self.half["left"][i]), right_only_test=int(self.half["right"][i]))
        return row

    def simulate(self):
        # Mask and background stay fixed for every trial. One random draw chooses
        # a correct insertion (.495), a flipped insertion (.005), or the original call.
        rng = np.random.default_rng(SEED)
        names = ("ts", "tv", "left", "right", "all")
        cols = np.stack([self.masks[k] for k in names], axis=1).astype(float)
        results = []
        for i, p in enumerate(self.people):
            if p["group"] != "additional" or p["master_id"] != p["representative"]:
                continue
            draws = rng.random((REPLICATES, self.hit.shape[1]))
            hits = (draws < .495) | ((draws >= .5) & self.hit[i])
            ll = (self.intercept[i] + self.slope[i]*hits) @ cols
            limit = self.base["ts"][i] + self.cut["ts"][i]*self.delta["ts"][i]
            discover = (ll[:, 0] > limit) & (ll[:, 0] > 0)
            signal = discover & np.all(ll[:, 1:] > 0, axis=1)
            results.append(dict(master_id=p["master_id"], markers=self.size["all"][i],
                                eligible=int(self.eligible[i]), replicates=REPLICATES,
                                transition_passes=int(discover.sum()) if self.eligible[i] else 0,
                                recoveries=int(signal.sum()) if self.eligible[i] else 0,
                                observed=int(self.whole[i])))
        return results
