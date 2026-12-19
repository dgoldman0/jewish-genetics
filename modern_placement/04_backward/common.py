"""Public inputs, array order and checks shared across this study."""
import csv
import hashlib
from pathlib import Path
import subprocess
import sys
import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
OUT = HERE / 'outputs'
WORK = HERE / 'work'
sys.path.insert(0, str(HERE.parent / '03_blind'))
from records import require, read, digest

MANIFEST = 'cd4dc0ad61cb4303cd014a77eb41ba07f1a8edc8085789d63ceb71ba9ab055a8'
SERIES = ('AA','AB','BB')
N = (1449,467)
PERIOD = ('1400-1850','851-1399','501-850','-500-500')


def save(key, rows, fields=None):
    rows = list(rows)
    with (OUT / (key+'.tsv')).open('w', encoding='utf8', newline='') as f:
        w = csv.DictWriter(f, fields or list(rows[0]), delimiter='\t', lineterminator='\n')
        w.writeheader()
        w.writerows(rows)


def table(key):
    return read(OUT / (key+'.tsv'))


def sources(cache=None):
    require(digest(OUT/'inputs.tsv')==MANIFEST, 'Manifest integrity')
    tables,files = {},{}
    for r in table('inputs'):
        local = r['location']=='repo'
        if not local and cache is None:
            continue
        p = (ROOT if local else cache) / r['source']
        require(p.stat().st_size==int(r['size_bytes']) and digest(p)==r['sha256'],p)
        files[r['key']] = p
        if local and p.suffix=='.tsv':
            tables[r['key']] = read(p)
    return tables,files


def grid(files, t):
    with np.load(files['matrix']) as z:
        require(list(z['genetic_id'])==[r['genetic_id'] for r in t['roster']], 'Historical order')
        vals = [z[k] for k in ('chrom','bp37','is_tv','cm')]
        f = z['af_eur']
    for val,r in zip(vals,t['map'],strict=True):
        require(hashlib.sha256(val.tobytes()).hexdigest()==r['sha256'],r['source'])
    return *vals,f


def compile_tool(name):
    WORK.mkdir(exist_ok=True)
    obj = WORK / (name+'.so')
    subprocess.run(['g++','-std=c++17','-O3','-march=native','-fopenmp','-fPIC','-shared',
                    str(HERE/(name+'.cpp')),'-o',str(obj)], check=True)
    return str(obj)


def code(i):
    return f'A{i:04}' if i<N[0] else f'B{i-N[0]:04}'


def strata(t,i,j):
    if i>=N[0]:
        return 'Bray'
    def group(k):
        row = t['labels'][k]
        return (row['broad'],row['population'])
    p = group(i)
    jew = p[0]=='Other_Jewish_Diaspora'
    if j>=N[0]:
        return 'cross_diaspora' if jew else 'cross_other'
    q = group(j)
    return ('diaspora' if jew or q[0]=='Other_Jewish_Diaspora' else 'other')+('_same' if p==q else '_different')


def windows(ch,cm,bp):
    result = []
    for c in range(1,23):
        ix = np.flatnonzero(ch==c)
        mc = cm[ix]
        require((np.diff(mc)>=0).all(), ('genetic map',c))
        for start in range(int(np.ceil(mc.min())),int(mc.max())-11,4):
            left,mid,right = np.searchsorted(mc,[start,start+6,start+12])+ix[0]
            if left==right:
                continue
            if any(c==k and bp[left]<=b and bp[right-1]>=a for k,a,b in
                   [(6,25000000,35000000),(8,7000000,13000000)]):
                continue
            result.append(dict(window='W%04d'%(len(result)+1),chrom=c,start_cm=start,end_cm=start+12,
                               start_bp=bp[left],end_bp=bp[right-1],left=left,mid=mid,right=right))
    return result
