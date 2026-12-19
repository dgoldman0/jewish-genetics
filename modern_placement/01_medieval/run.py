"""Rebuild the registered pilot from public tables and the public sample roster."""
import argparse
import csv
from io import StringIO
from math import isfinite
from pathlib import Path

from benchmark import PRUNE, evaluate, decision
from profiles import profiles, overlaps, coverage
from sources import OUT, tables, recipients, network, participants, check


def cell(x):
    if x is None or (isinstance(x, float) and not isfinite(x)):
        return 'NA'
    if isinstance(x, float):
        return f'{x:.8f}'.rstrip('0').rstrip('.') if abs(x) >= 5e-9 else '0'
    return str(x)


def encode(rows):
    buf = StringIO()
    writer = csv.DictWriter(buf, fieldnames=list(rows[0]), delimiter='\t', lineterminator='\n')
    writer.writeheader()
    for row in rows:
        writer.writerow({k: cell(v) for k, v in row.items()})
    return buf.getvalue().encode()


def compute(fam=None):
    t = tables()
    nodes = recipients(t)
    graph, strong = network(t, nodes)
    check(all(len(set(pair) & PRUNE) == 1 for pair in strong), 'Pruning set')
    people, calls = participants(t, nodes, fam)
    panel, person = profiles(people, nodes, calls)
    pairs, details = overlaps(people, calls, strong)
    scores, predictions = evaluate(people, nodes, calls, graph)
    index = [dict(call=j, index=c.index, recipient=c.recipient, chrom=c.span.chrom,
                  start_bp=c.span.bp1, end_bp=c.span.bp2, cm=c.span.cm,
                  tv_markers=c.markers['tv_n'] if c.markers else None,
                  tv_adv_sum=c.markers['tv_adv'] if c.markers else None)
             for j,c in enumerate(calls, 1)]
    return dict(recipients=list(nodes.values()), call_index=index, panel_profiles=panel,
                coverage=coverage(people, calls, nodes, details),
                person_profiles=person, pairs=pairs, overlaps=details, scores=scores,
                participant_losses=predictions, decision=decision(scores))


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--fam', type=Path, required=True, help='Public Behar 2013 khazar3 .fam file')
    outputs = compute(ap.parse_args().fam)
    for key, rows in outputs.items():
        (OUT / (key+'.tsv')).write_bytes(encode(rows))
        print(key, len(rows))
