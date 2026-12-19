"""Render a self-contained browser and a to-scale illustration using checked tables."""
from collections import defaultdict
import json

from sources import HERE, OUT, read, tables, check

FIG = HERE / 'figures'
CROSS = {'ROQ7', 'I14852.AG.TW'}


def illustration(t, overlaps):
    hit, = [o for o in overlaps if {o['a'], o['b']} == CROSS]
    a, b = (t['calls'][int(hit['call_'+key])-1] for key in ('a','b'))
    r, = [s for s in t['refined'] if {s['iid1'], s['iid2']} == CROSS and s['ch'] == hit['chrom']
          and float(s['start_cm']) <= float(hit['start_cm']) < float(hit['end_cm']) <= float(s['end_cm'])]
    check(a['med_id'] == hit['a'] and b['med_id'] == hit['b'] and hit['index'] == '46'
          and hit['chrom'] == '12', 'Example changed')
    x = lambda cm: 322 + 23 * (float(cm) - 94)
    left, right = x(hit['start_cm']), x(hit['end_cm'])
    svg = ['''<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1060 340" width="1060" height="340" role="img" aria-labelledby="title desc">
<title id="title">Chromosome 12 in public profile 46 and the Tàrrega–Erfurt pair</title>
<desc id="desc">The three intervals overlap from 106.803 to 115.448 centimorgans. Sharing the same copy of the DNA remains unverified.</desc>
<rect width="1060" height="340" fill="#ffffff"/>
<g font-family="Arial, sans-serif" fill="#17334a">
<text x="28" y="40" font-weight="bold" font-size="23">Chromosome 12 · Eastern Ashkenazi profile 46</text>
<text x="28" y="68" font-size="16">The shaded region marks the intersection of three candidate segments.</text>''',
           f'<rect x="{left:.2f}" y="114" width="{right-left:.2f}" height="149" fill="#fce6c0"/>',
           f'<text x="{(left+right)/2:.2f}" y="105" font-size="17" font-weight="bold" text-anchor="middle" fill="#8c4506">{hit["cm"]} cM</text>']
    for tick in range(96,125,4):
        svg.extend([f'<path d="M{x(tick)} 114v157" stroke="#dfdfdf"/>',
                    f'<text x="{x(tick)}" y="292" font-size="15" text-anchor="middle">{tick}</text>'])
    for y, label, row, color in [(135, 'ROQ7 and I14852', r, '#203e57'),
                                 (187, 'Profile 46 and ROQ7', b, '#167775'),
                                 (239, 'Profile 46 and I14852', a, '#167775')]:
        l, u = x(row['start_cm']), x(row['end_cm'])
        svg.extend([f'<text x="28" y="{y+6}" font-size="17">{label}</text>',
                    f'<rect x="{l:.2f}" y="{y-8}" width="{u-l:.2f}" height="16" rx="3" fill="{color}"/>'])
    svg.append(f'''<path d="M{left:.2f} 114v149 M{right:.2f} 114v149" stroke="#ae5b0f" stroke-width="1.7" stroke-dasharray="4 3"/>
<text x="28" y="322" font-size="15">ROQ7 · Tàrrega</text>
<text x="178" y="322" font-size="15">I14852 · Erfurt</text>
<text x="1012" y="322" font-size="15" text-anchor="end">Genetic position in centimorgans (cM)</text></g></svg>''')
    return '\n'.join(svg)+'\n'


def figures():
    t = tables()
    overlaps = read(OUT / 'overlaps.tsv')
    svg = illustration(t, overlaps)
    # Keep the browser offline and omit original modern identifiers.
    def compact(rows, fields):
        return [[r[f] for f in fields.split()] for r in rows]
    people = defaultdict(list)
    for row in t['people']:
        people[row['group']].append(int(row['index']))
    data = dict(people=people,
                coverage=read(OUT / 'coverage.tsv'),
                panels=compact(read(OUT / 'panel_profiles.tsv'),
                               'panel group calls cm_per_pair matched_people measured'),
                profiles=compact(read(OUT / 'person_profiles.tsv'),
                                 'index group calls cm_per_pair peer_cm_per_pair measured'),
                nodes=compact(read(OUT / 'recipients.tsv'), 'recipient site date stratum'),
                calls=compact(read(OUT / 'call_index.tsv'), 'index recipient chrom cm tv_markers tv_adv_sum'),
                overlaps=compact(overlaps, 'index a b chrom cm'),
                scores=[s for s in read(OUT / 'scores.tsv') if s['series']=='Jewish' and s['variant']=='primary'])
    data_json = json.dumps(data, separators=(',', ':'), ensure_ascii=False).replace('<', r'\u003c')
    page = (HERE/'viewer.html.in').read_text().replace('@@DATA@@', data_json).replace('@@SVG@@', svg)
    return {'chromosome12.svg': svg, 'explorer.html': page}


if __name__ == '__main__':
    for name, text in figures().items():
        (FIG/name).write_text(text, encoding='utf-8')
