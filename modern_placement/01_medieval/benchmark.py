"""Separate the two chromosome halves before fitting any probabilities or edges."""
from pathlib import Path
import sys

import numpy as np

from sources import check, COMBINED

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import model

PRUNE = {'I13869.AG', 'I14853.AG', COMBINED, 'ROQ13', 'I14851.AG', 'I14903.AG'}
VARIANTS = ('primary', 'long', 'omit_pair', 'prune', '1240k', 'measured', 'tv_positive')


def matrices(ids, nodes, calls, graph, variant):
    """Each half has its own participant counts and its own medieval graph."""
    check(variant in VARIANTS, variant)
    keys = list(nodes)
    if variant == 'omit_pair':
        keys = [k for k in keys if k not in ('ROQ7', COMBINED)]
    if variant == 'prune':
        keys = [k for k in keys if k not in PRUNE]
    if variant == '1240k':
        keys = [k for k in keys if nodes[k]['assay'] == '1240k']
    if variant in ('measured', 'tv_positive'):
        keys.remove(COMBINED)  # No observed-marker comparisons for this recipient.
    rows = {i: j for j, i in enumerate(ids)}
    cols = {k: j for j, k in enumerate(keys)}
    cutoff = 12 if variant == 'long' else 8
    hits = np.zeros((22, len(ids), len(keys)), dtype=bool)
    for c in calls:
        if c.index not in rows or c.recipient not in cols or c.span.cm < cutoff:
            continue
        if variant in ('measured', 'tv_positive') and not c.markers:
            continue
        if variant == 'tv_positive' and float(c.markers['tv_adv']) <= 0:
            continue
        hits[c.span.chrom - 1, rows[c.index], cols[c.recipient]] = True
    edges = np.zeros((22, len(keys), len(keys)))
    for (a, b), spans in graph.items():
        if a in cols and b in cols:
            for s in spans:
                if s.cm >= cutoff:
                    edges[s.chrom - 1, cols[a], cols[b]] += s.cm
                    edges[s.chrom - 1, cols[b], cols[a]] += s.cm
    halves = [(hits[h::2].sum(axis=0), edges[h::2].sum(axis=0)) for h in (0, 1)]
    return [nodes[k]['stratum'] for k in keys], halves


def evaluate(people, nodes, calls, graph):
    scores, individual = [], []
    for name, prefix, size, offset in [('Jewish', 'Jewish_', 148, 0), ('Control', 'Control_', 177, 100)]:
        ids = [i for i, p in enumerate(people) if p['category'].startswith(prefix)]
        panels = [people[i]['group'] for i in ids]
        check(len(ids) == size, 'Modern series')
        for variant in VARIANTS:
            strata, halves = matrices(ids, nodes, calls, graph, variant)
            for h, train in enumerate(('odd', 'even')):
                x, edges = halves[h]
                y, _ = halves[1-h]
                fitted = model.fit(x, panels, strata)
                predictions = dict(pooled=fitted.pooled, panel=fitted.panel,
                                   group=fitted.predict(), network=fitted.predict(edges))
                loss = {k: model.losses(p, y) for k, p in predictions.items()}
                both = (x.sum(axis=1) > 0) & (y.sum(axis=1) > 0)
                gains = loss['group'] - loss['network']
                lo = hi = tail = None
                if variant == 'primary':
                    seed = 3401 + h + offset
                    lo, hi = model.interval(gains, panels, seed + 1000)
                    tail = model.shuffle_test(fitted, edges, y, strata, seed)
                    for j, i in enumerate(ids):
                        individual.append(dict(index=i, panel=panels[j], train=train,
                                               train_events=x[j].sum(), test_events=y[j].sum(),
                                               **{k+'_bits': v[j] for k, v in loss.items()}))
                mean = {k: np.nanmean(v) if y.any() else np.nan for k, v in loss.items()}
                scores.append(dict(series=name, variant=variant, train=train, participants=len(ids),
                                   recipients=len(strata), train_pairs=np.count_nonzero(edges)//2,
                                   train_events=x.sum(), test_events=y.sum(),
                                   scored=(y.sum(axis=1) > 0).sum(), both=both.sum(),
                                   **{k+'_bits': v for k, v in mean.items()},
                                   gain_vs_panel=mean['panel']-mean['network'],
                                   gain_vs_group=mean['group']-mean['network'],
                                   low95=lo, high95=hi, shuffle_tail=tail))
    return scores, individual


def decision(scores):
    rows = {(r['variant'], r['train']): r for r in scores if r['series'] == 'Jewish'}
    checks = []
    for train in ('odd', 'even'):
        r = rows['primary', train]
        checks.extend([(train, 'beats_panel', r['gain_vs_panel'] > 0),
                       (train, 'beats_group', r['gain_vs_group'] > 0),
                       (train, 'pruned_gain', rows['prune', train]['gain_vs_group'] > 0),
                       (train, 'transversion_gain', rows['tv_positive', train]['gain_vs_group'] > 0)])
    checks.append(('odd', 'shuffle_tail_at_most_0.05', rows['primary','odd']['shuffle_tail'] <= .05))
    checks.append(('both', 'promising_for_follow_up', all(ok for _, _, ok in checks)))
    return [dict(train=direction, criterion=k, passed='yes' if v else 'no') for direction,k,v in checks]
