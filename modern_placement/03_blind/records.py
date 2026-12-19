"""Registered inputs, medieval coordinates and compact ledgers."""
import sys
import csv
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
OUT = HERE/'outputs'
WORK = HERE/'work'
sys.path.insert(0, str(HERE.parent/'02_snowball'))
from study import read, digest, require

MANIFEST = '58d5912db3fce401935598585a8f52e1561cac7075dfe5f3c8d79545c678181e'
COUNTRIES = ('France','Germany','Greece','Italy','Lebanon','Spain','Turkey')
ARRAYS = ('Behar','Bray')


def save(name, rows, fields=None):
    rows = list(rows)
    with (OUT/(name+'.tsv')).open('w',encoding='utf8',newline='') as f:
        w = csv.DictWriter(f,fields or list(rows[0]),delimiter='\t',lineterminator='\n')
        w.writeheader()
        w.writerows(rows)


def table(key):
    return read(OUT/(key+'.tsv'))


def sources(cache=None):
    require(digest(OUT/'inputs.tsv')==MANIFEST,'Manifest')
    t, files = {},{}
    for r in table('inputs'):
        repo = r['location']=='repo'
        if not repo and cache is None:
            continue
        p = (ROOT if repo else cache)/r['source']
        require(p.stat().st_size==int(r['size_bytes']) and digest(p)==r['sha256'],p)
        files[r['key']] = p
        if repo and p.suffix=='.tsv':
            t[r['key']] = read(p)
    return t,files


def roster(t):
    medieval = sorted(r['recipient'] for r in t['recipients'])
    other = [r for r in t['roster'] if r['role']=='BG_HISTORICAL' and r['country'] in COUNTRIES
             and 1100<=float(r['date_ce'])<=1450 and int(r['snps_1240k'])>=200000
             and r['assessment']=='Pass']
    require(len(medieval)==31 and len(other)==len({r['master_id'] for r in other})==68,'Burials')
    return medieval+[r['genetic_id'] for r in other]


def segments(t):
    pairs = {frozenset((r['a'],r['b'])) for r in t['overlaps']}
    pairs.add(frozenset(('ROQ2','ROQ13')))
    old = [(int(r['chrom']),int(r['start_bp']),int(r['end_bp'])) for r in t['starts']]
    old += [(int(r['chrom']),int(r['start']),int(r['end'])) for r in t['calls']]
    allrows = [r for r in t['graph'] if frozenset((r['iid1'],r['iid2'])) in pairs]
    require(len(old)==216 and len(allrows)==219 and len(pairs)==6,'Prior searches')
    kept = []
    for r in allrows:
        c,l,h = map(int,(r['ch'],r['start_bp'],r['end_bp']))
        if not any(c==k and l<=b and a<=h for k,a,b in old):
            a,b = sorted((r['iid1'],r['iid2']))
            kept.append((c,l,h,a,b,float(r['start_cm']),float(r['end_cm'])))
    last,right,region = 0,0,0
    out = []
    for i,(c,l,h,a,b,left_cm,right_cm) in enumerate(sorted(kept),1):
        if c!=last or l>right:
            region += 1
            right = 0
        last,right = c,max(h,right)
        out.append(dict(segment=f'S{i:02}',region=f'R{region:02}',chrom=c,a=a,b=b,
                        start_bp=l,end_bp=h,start_cm=left_cm,end_cm=right_cm))
    require(len(out)==54 and region==39 and len({r['chrom'] for r in out})==22,'New intervals')
    return out


def recoveries(t):
    return [dict(segment=f'P{i:02}',region=f'P{i:02}',chrom=int(r['chrom']),a=r['a'],b=r['b'],
                 start_bp=int(r['start_bp']),end_bp=int(r['end_bp']),start_cm=float(r['start_cm']),
                 end_cm=float(r['end_cm'])) for i,r in enumerate(t['overlaps'],1)]
