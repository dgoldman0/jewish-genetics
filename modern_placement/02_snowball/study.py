"""The registered search intervals, public identifiers and prior contacts."""
import csv
from collections import defaultdict
from dataclasses import dataclass
from hashlib import sha256
from itertools import combinations
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
OUT = HERE / 'outputs'


def require(condition, message):
    if not condition:
        raise ValueError(message)


def digest(path):
    h = sha256()
    with path.open('rb') as fp:
        for block in iter(lambda: fp.read(1 << 22), b''):
            h.update(block)
    return h.hexdigest()


def read(path):
    with path.open(encoding='utf-8', newline='') as fp:
        return list(csv.DictReader(fp, delimiter='\t'))


def save(name, rows, fields=None):
    rows = list(rows)
    with (OUT / (name + '.tsv')).open('w', newline='', encoding='utf-8') as fp:
        w = csv.DictWriter(fp, fieldnames=fields or list(rows[0]), delimiter='\t', lineterminator='\n')
        w.writeheader()
        w.writerows(rows)


def inputs(cache=None):
    files, tables = {}, {}
    manifest = read(OUT / 'inputs.tsv')
    require(len(manifest) == len({r['key'] for r in manifest}) == 44, 'Input count')
    for row in manifest:
        repo = row['location'] == 'repo'
        if cache is None and not repo:
            continue
        path = (ROOT if repo else cache) / row['source']
        require(path.stat().st_size == int(row['size_bytes']) and digest(path) == row['sha256'], path)
        if repo:
            tables[row['key']] = read(path)
        else:
            files[row['key']] = path
    return tables, files


def modern(i):
    return f'M{int(i):03d}'


@dataclass(frozen=True)
class Start:
    seed: str
    arm: str
    chrom: int
    left: int
    right: int
    members: tuple
    recovery: str = ''

    def record(self):
        return dict(seed=self.seed, arm=self.arm, chrom=self.chrom, start_bp=self.left,
                    end_bp=self.right, members=','.join(self.members), recovery=self.recovery or 'NA')


def design(t):
    panel = {modern(r['index']):r['group'] for r in t['people']}
    medieval = sorted(r['recipient'] for r in t['recipients'])
    later = [r for r in t['roster'] if r['role']=='BG_HISTORICAL' and 1400 <= float(r['date_ce']) <= 1850]
    ids = list(panel) + medieval + [r['genetic_id'] for r in later]
    require(list(panel) == [modern(i) for i in range(325)] and len(medieval)==31
            and len(set(ids))==len(ids)==684 and len({r['master_id'] for r in later})==328, 'Rosters')
    starts, contacts = [], defaultdict(list)

    def add(key, arm, row, members, recovery=''):
        lo = int(row.get('start_bp') or row['start'])
        hi = int(row.get('end_bp') or row['end'])
        require(set(members) <= set(ids) and 0 < lo < hi, key)
        s = Start(key, arm, int(row['chrom']), lo, hi, tuple(members), recovery)
        starts.append(s)
        for a,b in combinations(members, 2):
            contacts[a,b].append((s.chrom, lo, hi))
    for i,r in enumerate(t['overlaps'], 1):
        add(f'F{i:02}', 'medieval', r, (r['a'], r['b']), modern(r['index']))
    for i,r in enumerate((x for x in t['italy'] if x['method']=='pool' and x['group']=='IA'
                          and x['passes']=='True'), 1):
        add(f'B{i:02}', 'modern', r, (modern(r['left']), modern(r['right'])))
    q, = [r for r in t['quartet'] if r['method']=='pool' and r['focus']=='True']
    add('Q07', 'modern', q, tuple(modern(i) for i in q['indices'].split(',')))
    for ch in ('5','15'):
        r, = [x for x in t['trios'] if x['chrom']==ch and x['segment'] in ('12','47')]
        add('B' + ch.zfill(2) + 'core', 'modern', r,
            (modern(r['profile_a']),modern(r['profile_b'])), r['person'])
    for r in t['call_index']:
        m,k = modern(r['index']), r['recipient']
        contacts[m,k].append((int(r['chrom']),int(r['start_bp']),int(r['end_bp'])))
        if k.startswith('ROQ') and not panel[m].startswith('CTRL_'):
            add('T'+r['call'].zfill(3), 'joint', r, (m,k))
    for r in t['graph'] + t['refined']:
        contacts[r['iid1'],r['iid2']].append((int(r['ch']),int(r['start_bp']),int(r['end_bp'])))
    require(len(starts)==len({s.seed for s in starts})==163, 'Starting intervals')
    prior = {}
    for s in starts:
        known = set()
        for (a,b), intervals in contacts.items():
            if (a in s.members or b in s.members) and any(
                    c==s.chrom and lo<=s.right and s.left<=hi for c,lo,hi in intervals):
                known.update((a,b))
        prior[s.seed] = known.difference(s.members)
    return starts, ids, prior
