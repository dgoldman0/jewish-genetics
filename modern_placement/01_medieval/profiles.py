"""Descriptive placement and same-locus comparisons. No network propagation."""
from collections import defaultdict
from itertools import product


def summaries(indices, calls, keys):
    subset = [c for i in indices for c in calls[i] if c.recipient in keys]
    cm = sum(c.span.cm for c in subset)
    pairs = len(indices) * len(keys)
    measured = [c.markers for c in subset if c.markers is not None]
    result = dict(people=len(indices), recipients=len(keys), comparisons=pairs,
                  matched_people=len({c.index for c in subset}),
                  matched_pairs=len({(c.index, c.recipient) for c in subset}),
                  chromosomes=len({c.span.chrom for c in subset}),
                  calls=len(subset), events=len({(c.index, c.recipient, c.span.chrom) for c in subset}),
                  cm=cm, cm_per_pair=cm/pairs, measured=len(measured))
    for prefix in ('', 'tv_'):
        n = sum(int(a[prefix+'n']) for a in measured)
        delta = sum(float(a[prefix+'adv']) for a in measured)
        result[prefix+'markers'] = n
        result[prefix+'advantage'] = delta/n if n else None
    return result


def profiles(people, nodes, calls):
    by_person, panels, groups = defaultdict(list), defaultdict(list), defaultdict(set)
    for c in calls:
        by_person[c.index].append(c)
    for i, r in enumerate(people):
        panels[r['group']].append(i)
    for k, n in nodes.items():
        groups['all', 'All'].add(k)
        groups['site', n['site']].add(k)
        groups['stratum', n['stratum']].add(k)
    panel, individual = [], []
    for label, indices in panels.items():
        for (scale, group), keys in groups.items():
            info = dict(panel=label, category=people[indices[0]]['category'], scale=scale, group=group)
            stats = summaries(indices, by_person, keys)
            panel.append(dict(**info, **stats))
            for i in indices:
                obs = summaries([i], by_person, keys)
                peer_cm = (stats['cm']-obs['cm']) / ((len(indices)-1)*len(keys))
                individual.append(dict(index=i, **info, **obs, peer_cm_per_pair=peer_cm))
    return panel, individual


def coverage(people, calls, nodes, details):
    """Count people directly, including those with no event on either half."""
    groups, odd, even, sites = defaultdict(set), set(), set(), defaultdict(set)
    for i, record in enumerate(people):
        series = record['category'].split('_')[0]
        groups[series, 'All'].add(i)
        groups[series, record['group']].add(i)
    for c in calls:
        (odd if c.span.chrom % 2 else even).add(c.index)
        sites[nodes[c.recipient]['site']].add(c.index)
    return [dict(series=s, panel=p, people=len(ids),
                 any_match=len(ids & (odd | even)), both_halves=len(ids & odd & even),
                 tarrega=len(ids & sites['Tàrrega']), erfurt=len(ids & sites['Erfurt']),
                 both_sites=len(ids & sites['Tàrrega'] & sites['Erfurt']),
                 overlap_people=len(ids & {r['index'] for r in details}),
                 overlap_events=sum(r['index'] in ids for r in details))
            for (s,p),ids in groups.items()]


def common_span(*spans):
    if len({s.chrom for s in spans}) != 1:
        return None
    a, b = max(s.start for s in spans), min(s.end for s in spans)
    bp1, bp2 = max(s.bp1 for s in spans), min(s.bp2 for s in spans)
    if round(b-a, 6) < 4 or bp2 <= bp1:
        return None
    return dict(chrom=spans[0].chrom, start_cm=a, end_cm=b, start_bp=bp1, end_bp=bp2, cm=b-a)


def overlaps(people, calls, strong):
    matches = defaultdict(lambda: defaultdict(list))
    for number, c in enumerate(calls, 1):
        matches[c.recipient][c.index].append((number, c))
    pairs, details = [], []
    for (a,b), (method, spans) in strong.items():
        both = matches[a].keys() & matches[b].keys()
        best = {}
        for i in sorted(both):
            for (na, left), (nb, right), s in product(matches[a][i], matches[b][i], spans):
                hit = common_span(left.span, right.span, s)
                if hit and hit['cm'] > best.get((i,s.chrom), {}).get('cm', 0):
                    best[i,s.chrom] = dict(index=i, panel=people[i]['group'], a=a, b=b,
                                           method=method, call_a=na, call_b=nb, **hit)
        details.extend(best.values())
        for series in ('Jewish', 'Control'):
            def member(i):
                return people[i]['category'].startswith(series+'_')
            pairs.append(dict(a=a, b=b, method=method, intervals=len(spans), series=series,
                              matched_a=sum(map(member, matches[a])),
                              matched_b=sum(map(member, matches[b])),
                              matched_both=sum(map(member, both)),
                              same_locus_people=len({i for i,_ in best if member(i)}),
                              same_locus_events=sum(member(i) for i,_ in best)))
    return pairs, details
