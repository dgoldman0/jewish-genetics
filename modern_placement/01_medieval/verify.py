"""Offline audit of source identity, benchmark, family examples and rendered outputs."""
import argparse
from collections import Counter
from hashlib import sha256
import math
from pathlib import Path

import numpy as np

from figures import figures, FIG
from profiles import common_span
from run import compute, encode
from sources import OUT, check, Span, tables, pair
import model


def toy():
    panels = ['a', 'a', 'b']
    strata = ['x', 'y', 'y']
    g = np.array([[0, 20, 0], [20, 0, 100], [0, 100, 0]])
    x = np.array([[1, 0, 0], [0, 0, 0], [0, 3, 0]])
    fitted = model.fit(x, panels, strata)
    p = fitted.predict(g)
    check(np.allclose(p.sum(axis=1), 1) and np.all(p > 0), 'Probability support')
    check(np.allclose(p[1], fitted.panel[1]), 'No training matches')
    check(np.allclose(fitted.panel[2], fitted.pooled[2]), 'Singleton panel')
    check(np.allclose(fitted.predict(g.clip(max=40)), p), 'Cap')
    check(np.allclose(fitted.predict(g*0), fitted.predict()), 'Empty graph')
    check(np.isnan(model.losses(p, x)[1]), 'Unscored participant')
    x[0] = [0, 33, 0]
    check(np.array_equal(fitted.panel[0], model.fit(x, panels, strata).panel[0]), 'Self exclusion')
    a, b = Span(1, 0, 12, 100, 220, 12), Span(1, 8, 22, 180, 320, 14)
    check(common_span(a,b,a)['cm'] == 4, 'Exact overlap boundary')
    for c in [Span(2, 0, 12, 100, 220, 12), Span(1, 0, 12, 50, 170, 12),
              Span(1, 0, 11.99, 100, 220, 11.99)]:
        check(common_span(a,b,c) is None, 'Missing common interval')


def audit_losses(t, result):
    """Recalculate all primary losses directly from archival calls and scalar weights."""
    meta = t['people']
    strata = {n['recipient']:n['stratum'] for n in result['recipients']}
    ids = list(strata)
    events = {(r['index'], r['recipient'], r['chrom']) for r in result['call_index']}
    expected = {(i, label) for i in range(len(meta)) for label in ('odd', 'even')}
    for direction, parity in [('odd', 1), ('even', 0)]:
        # Re-read the original graph, independent of the model's matrix builders.
        cm = Counter()
        for r in t['graph']:
            if int(r['ch']) % 2 == parity:
                cm[pair(r)] += float(r['length_cm'])
        by_person = [Counter() for _ in meta]
        withheld = [[] for _ in meta]
        for i, k, ch in events:
            if ch % 2 == parity:
                by_person[i][k] += 1
            else:
                withheld[i].append(k)
        for row in result['participant_losses']:
            if row['train'] != direction:
                continue
            i = row['index']
            expected.remove((i, direction))
            check(row['test_events'] == len(withheld[i]) and
                  row['train_events'] == sum(by_person[i].values()), 'Event split')
            if not withheld[i]:
                check(all(math.isnan(row[k+'_bits']) for k in ('pooled','panel','group','network')),
                      'No score without a withheld event')
                continue
            pooled, panel = Counter(), Counter()
            for other, label in enumerate(meta):
                if other == i:
                    continue
                if label['category'].split('_')[0] == meta[i]['category'].split('_')[0]:
                    pooled.update(by_person[other])
                if label['group'] == meta[i]['group']:
                    panel.update(by_person[other])
            def normalize(weights):
                z = sum(weights.values())
                return {k:v/z for k,v in weights.items()}
            base = normalize({k:pooled[k]+.5 for k in ids})
            q = normalize({k:panel[k]+10*base[k] for k in ids})
            def conditional(network):
                totals = {k:4*q[k] for k in ids}
                for source, n in by_person[i].items():
                    w = {}
                    for k in ids:
                        w[k] = q[k] * (2 if strata[source] == strata[k] else 1)
                        if network:
                            w[k] *= 1 + min(cm[tuple(sorted((k, source)))], 40)/40
                    for k, v in normalize(w).items():
                        totals[k] += n*v
                return normalize(totals)
            for key, dist in [('pooled',base), ('panel',q), ('group',conditional(False)),
                              ('network',conditional(True))]:
                loss = -sum(math.log2(dist[k]) for k in withheld[i])/len(withheld[i])
                check(abs(loss - row[key+'_bits']) < 1e-11, f'Scalar replay {key}/{i}')
    check(not expected, 'Missing participant losses')


def audit_profiles(t, result):
    counts = Counter(r['index'] for r in result['call_index'])
    for row in result['person_profiles']:
        if row['scale'] == 'all':
            check(counts[row['index']] == row['calls'], 'Profile totals')
    check(len(counts) == 108 and sum(counts.values()) == 826, 'Modern matches')
    coverage = {r['series']:r for r in result['coverage'] if r['panel']=='All'}
    for series, values in [('Jewish', (84,58,38,19,24)), ('Control', (24,2,2,0,0))]:
        check(tuple(coverage[series][k] for k in ('any_match','both_halves','both_sites',
              'overlap_people','overlap_events')) == values, series)
    check(len(result['recipients']) == 31 and len(result['scores']) == 28, 'Coverage')
    check(len(result['overlaps']) == 24 and result['decision'][-1]['passed']=='no', 'Pilot result')
    seen = set()
    for hit in result['overlaps']:
        key = (hit['index'], hit['a'], hit['b'], hit['chrom'])
        check(key not in seen, 'Repeated family overlap')
        seen.add(key)
        a,b = [t['calls'][hit['call_'+side]-1] for side in ('a','b')]
        check(a['mod_iid'] == b['mod_iid'] and a['med_id']==hit['a'] and b['med_id']==hit['b'],
              'Person or recipient changed')
        source = t['graph'] if hit['method']=='phased' else t['refined']
        spans = [s for s in source if pair(s)==(hit['a'],hit['b'])
                 and s['ch']==a['ch']==b['ch']==str(hit['chrom'])]
        def covers(s):
            common = [a,b,s]
            lo = max(float(r['start_cm']) for r in common)
            hi = min(float(r['end_cm']) for r in common)
            return (lo == hit['start_cm'] and hi == hit['end_cm'] and hi-lo >= 4
                    and max(int(r['start_bp']) for r in common) == hit['start_bp']
                    and min(int(r['end_bp']) for r in common) == hit['end_bp'])
        check(any(map(covers, spans)), 'Original coordinates')
    # Both archived medieval callers cover the illustrated overlap.
    example, = [h for h in result['overlaps'] if h['b']=='ROQ7']
    check(any(pair(r) == (example['a'],example['b']) and int(r['ch']) == example['chrom']
              and float(r['start_cm']) <= example['start_cm'] < example['end_cm'] <= float(r['end_cm'])
              for r in t['graph']), 'Phased coverage of the cross-site example')


def verify(fam):
    toy()
    for file, digest in [('inputs','9bfc5aef0ea034729b70a114c66d77eec0fcd3bf6e50d19e8f4029a2467b471c'),
                         ('call_index','2b067337603408830d2feafb81fcce3fac3dcb51345400e5609b97218b0d8ee6')]:
        check(sha256((OUT/(file+'.tsv')).read_bytes()).hexdigest()==digest, file)
    results = compute(fam)
    for key, rows in results.items():
        check(encode(rows)==(OUT/(key+'.tsv')).read_bytes(), f'Table changed: {key}')
    t = tables()
    audit_losses(t, results)
    audit_profiles(t, results)
    for name, content in figures().items():
        check((FIG/name).read_text(encoding='utf-8') == content, name)
    mode = 'verified public .fam' if fam else 'frozen public index, no .fam read'
    print(f'PASS ({mode}). Reproduced 10 tables, 28 comparisons, 650 participant rows and two figures.')


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--fam', type=Path, help='Also reconstruct the index from the public .fam')
    verify(ap.parse_args().fam)
