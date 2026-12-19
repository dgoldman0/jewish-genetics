"""Audit the frozen public tables and expose a common set of intervals."""
from collections import Counter, defaultdict
import csv
from dataclasses import dataclass
from hashlib import sha256
from itertools import combinations
from pathlib import Path

HERE = Path(__file__).resolve().parent
OUT = HERE / 'outputs'
ROOT = HERE.parents[1]
COMBINED, DUPLICATE = 'I14852.AG.TW', 'I14852.AG'


def read(path):
    with path.open(encoding='utf-8', newline='') as f:
        return list(csv.DictReader(f, delimiter='\t'))


def check(ok, issue):
    if not ok:
        raise ValueError(issue)


def checked(path, entry):
    data = path.read_bytes()
    check(len(data) == int(entry['size_bytes']) and sha256(data).hexdigest() == entry['sha256'],
          f"Source changed: {entry['key']}. Register a new version before use.")


def tables():
    result = {}
    for entry in read(OUT / 'inputs.tsv'):
        key = entry['key']
        if key == 'fam':
            result[key] = entry
        else:
            path = ROOT / entry['source']
            checked(path, entry)
            result[key] = read(path)
    return result


def recipients(t):
    """Retain one passing row per person and the sample-specific date and assay."""
    strata = {}
    for r in t['pairs']:
        for n in ('1', '2'):
            key, group = r['iid'+n], r['stratum'+n]
            if key != DUPLICATE:
                check(strata.setdefault(key, group) == group, key)
    check(len({k.split('.')[0] for k in strata}) == len(strata) == 31, 'Medieval roster')
    damage = {r['sample_id']: r for r in t['damage']}
    spain = {r['person']: r for r in t['burials']}
    germany = {r['id']: r for r in t['erfurt'] if r['group'] in ('Erfurt_ME', 'Erfurt_EU')}
    combined = next(r for r in t['combined'] if r['id'] == COMBINED)
    check(set(strata) == set(spain) | set(germany) | {COMBINED}, 'Source coverage')
    nodes = {}
    for key, group in sorted(strata.items()):
        audit = damage[key]
        ct = float(audit['ct_5p_pos1_pct'])
        if key in spain:
            r = spain[key]
            check(r['source_pass'] == 'YES' and r['build'] == 'GRCh37'
                  and r['date'] == 'July 1348 CE' and float(r['read_ct_pct']) == ct
                  and min(float(r[k]) for k in ('capture_ct_pct', 'shotgun_ct_pct')) > 0, key)
            check(group == {'western':'Tarrega_West', 'Iberian':'Tarrega_Iberian'}[r['group']], key)
            assay, site, warning = 'capture + shotgun', 'Tàrrega', 'NA'
            mt, x, hapcon = f"[{r['mt_low']},{r['mt_high']}]", 'NA', 'NA'
        elif key == COMBINED:
            r = combined
            check(r['source_pass'] == 'Pass' and float(r['release_damage']) > 0
                  and float(r['audit_ct_pct']) == ct and group == 'Erfurt_I14852', key)
            assay, site, warning = r['assay'], 'Erfurt', r['warning']
            mt, x, hapcon = r['release_mt_match'], r['source_x'], 'n/a (female)'
        else:
            r = germany[key]
            check(r['group'] == group and r['assessment'] == 'Pass'
                  and r['aadr_date'].startswith(r['date']) and float(r['damage']) > 0, key)
            assay, site, warning = r['assay'], 'Erfurt', r['warnings']
            mt, x, hapcon = r['mt_match'], r['angsd_x'], r['hapcon_x']
        if site == 'Erfurt':
            check(assay == ('1240k,Twist1.4M' if key.endswith('.AG.TW') else '1240k')
                  and '.AG' in key and x.startswith(('n/a', '[')), key)
        check(r['date'].endswith('CE') and ct > 0 and float(mt[1:].split(',')[0]) > .90, key)
        nodes[key] = dict(recipient=key, site=site, date=r['date'], stratum=group,
                          build='GRCh37', assay=assay, audited_ct_pct=ct, mt_match=mt,
                          x_estimate=x, hapcon=hapcon, warning=warning,
                          coverage_x=audit['aut_cov_est'])
    return nodes


@dataclass(frozen=True)
class Span:
    chrom: int
    start: float
    end: float
    bp1: int
    bp2: int
    cm: float

    @classmethod
    def parse(cls, r):
        span = cls(int(r['ch']), float(r['start_cm']), float(r['end_cm']),
                   int(r['start_bp']), int(r['end_bp']), float(r.get('len_cm') or r['length_cm']))
        check(1 <= span.chrom <= 22 and 0 < span.bp1 < span.bp2 and span.cm >= 8
              and abs(span.end - span.start - span.cm) < .016, f'Interval {span}')
        return span


def pair(r):
    return tuple(sorted((r['iid1'], r['iid2'])))


def network(t, nodes):
    graph, refined = defaultdict(list), defaultdict(list)
    expected = set(combinations(sorted(nodes), 2))
    for r in t['graph']:
        if DUPLICATE not in pair(r):
            check(r['ibd_type'] == 'IBD1' and pair(r) in expected, pair(r))
            graph[pair(r)].append(Span.parse(r))
    for r in t['refined']:
        if DUPLICATE not in pair(r):
            check(pair(r) in expected and int(r['raw_n_tv']) > 0, pair(r))
            refined[pair(r)].append(Span.parse(r))
    strong = {}
    for r in t['pairs']:
        key = pair(r)
        if DUPLICATE in key:
            continue
        expected.remove(key)
        spans = graph.get(key, [])
        check(len(spans) == int(r['ancibd_n8'])
              and abs(sum(s.cm for s in spans) - float(r['ancibd_sum8'])) < .02, key)
        if float(r['uhmm_sum8']) >= 250:
            if key in refined:
                check(len(refined[key]) == int(r['uhmm_n8'])
                      and abs(sum(s.cm for s in refined[key]) - float(r['uhmm_sum8'])) < .1, key)
            strong[key] = ('unphased', refined[key]) if key in refined else ('phased', spans)
    check(not expected and len(strong) == 6, 'Incomplete pair register')
    return graph, strong


@dataclass(frozen=True)
class Call:
    index: int
    recipient: str
    span: Span
    markers: dict | None


def index_calls(t, fam):
    """Rebuild from the checked public sample file or replay the compact join."""
    if fam is None:
        rows = read(OUT / 'call_index.tsv')
        check([int(r['call']) for r in rows] == list(range(1, 827)), 'Call order')
        indices = [int(r['index']) for r in rows]
    else:
        checked(fam, t['fam'])
        labels = [line.split()[1] for line in fam.read_text().splitlines()]
        lookup = {labels[int(p['row'])]: int(p['index']) for p in t['people']}
        check(len(lookup) == 325, 'Public sample labels')
        indices = [lookup[r['mod_iid']] for r in t['calls']]
    names = {}
    for r, i in zip(t['calls'], indices, strict=True):
        check(0 <= i < 325 and names.setdefault(r['mod_iid'], i) == i, 'Index mismatch')
    check(len(names) == len(set(indices)), 'Duplicate sample key')
    return indices


def participants(t, nodes, fam=None):
    people = t['people']
    check([int(r['index']) for r in people] == list(range(325)), 'Public roster')
    sizes = Counter(p['group'] for p in people)
    check(len(sizes) == 21 and len(t['calls']) == 826 and len(t['markers']) == 802, 'Panel size')
    gates = {g['gate']:g['value'] for g in t['gates']}
    check(float(gates['af_reconciliation_r_aj']) < .96 and
          'ge12=2' in gates['fpr_target_eb_Control_Europe_ge8'], 'Caller caveats')
    markers = iter(t['markers'])
    calls, groups = [], defaultdict(list)
    for r, i in zip(t['calls'], index_calls(t, fam), strict=True):
        subject, k, s = people[i], r['med_id'], Span.parse(r)
        check(subject['group'] == r['target_group'] and subject['category'] == r['category']
              and k in nodes, f'Modern join {i}/{k}')
        a = None
        if k != COMBINED:
            a = next(markers)
            other = Span(int(a['chrom']), float(a['start_cm']), float(a['end_cm']),
                         int(a['start_bp']), int(a['end_bp']), float(a['cm']))
            check(int(a['index']) == i and a['person'] == k and other == s
                  and a['panel'] == subject['panel'] and int(a['n']) >= int(a['tv_n']) > 0,
                  f'Marker join {i}/{k}')
        c = Call(i, k, s, a)
        calls.append(c)
        groups[k, subject['group']].append(c)
    check(next(markers, None) is None and len(set((c.index, c.recipient, c.span) for c in calls)) == 826,
          'Marker coverage or repeated calls')
    expected = {(k, g) for k in nodes for g in sizes}
    for r in t['counts']:
        k, g = r['med_id'], r['target_group']
        if k == DUPLICATE:
            continue
        expected.remove((k, g))
        group = groups[k, g]
        check(sizes[g] == int(r['n_modern']) and len(group) == int(r['n_segs_ge8'])
              and len({c.index for c in group}) == int(r['n_mod_with_ge8'])
              and sum(c.span.cm >= 12 for c in group) == int(r['n_segs_ge12'])
              and abs(sum(c.span.cm for c in group) - sizes[g]*float(r['mean_cm_ge8'])) < .003, (k,g))
    check(not expected, 'Missing searches')
    return people, calls
