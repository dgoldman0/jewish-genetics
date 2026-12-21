"""Stage the public analysis sources and pin the external cache identities."""
from pathlib import Path
from hashlib import sha256
import csv
import subprocess

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
WORK, OUT = HERE/'work', HERE/'outputs'
REF = WORK/'inputs'
BASE = 'cc51a75f6da3469da781b26103d05ac557fa27f1'
PLAN = 'e90475eacc61086b49ea2041c473dede6cb120d5e68522c399387ea62e8c5c48'
SON, MOM, GIRL = 'I14853.AG', 'I14850.AG', 'I14898.AG'
TYPES = ('repeat','different','new','conflict')
TARGETS = {'old_678':'I13863.AG.TW','old_525':'I14852.AG.TW',
           'old_365':'I13867.AG','old_366':'I14852.AG.TW'}
SIX = ('I14741.AG.TW','I14851.AG')
BRAY = (14,19,210,136)


def check(ok,label):
    if not ok:
        raise ValueError(label)


def digest(path):
    h = sha256()
    with path.open('rb') as f:
        for block in iter(lambda:f.read(2**20),b''):
            h.update(block)
    return h.hexdigest()


def read(p):
    with p.open(encoding='utf8',newline='') as f:
        return list(csv.DictReader(f,delimiter='\t',strict=True))


def save(p,rows):
    rows = list(rows)
    with p.open('x',encoding='utf8',newline='') as f:
        w = csv.DictWriter(f,fieldnames=list(rows[0]),delimiter='\t',lineterminator='\n')
        w.writeheader()
        w.writerows(rows)


def stage():
    check(digest(HERE/'DESIGN.md')==PLAN,'plan')
    REF.mkdir(exist_ok=True,parents=True)
    inventory = []
    def pin(key,name,revision=BASE):
        data = subprocess.check_output(['git','-C',ROOT,'show',revision+':'+name])
        p = REF/key
        if not p.exists():
            p.write_bytes(data)
        check(p.read_bytes()==data,key)
        inventory.append(dict(key=key,source=name,accession='jewish-genetics '+revision,
                              size_bytes=str(len(data)),sha256=digest(p)))
    names = {'sources.py':'15_erfurt_transmissions/sources.py',
             'ledger':'15_erfurt_transmissions/outputs/inputs.tsv',
             'sister':'15_erfurt_transmissions/outputs/sister.tsv',
             'products':'15_erfurt_transmissions/outputs/products.tsv',
             'burials':'15_erfurt_transmissions/outputs/identity.tsv',
             'historical':'16_erfurt_search/outputs/historical.tsv',
             'prior':'16_erfurt_search/outputs/prior.tsv',
             'bounds':'16_erfurt_search/outputs/boundary_votes.tsv',
             'direct_rules':'16_erfurt_search/follow.py',
             'aligned':'18_erfurt_dating/outputs/inputs.tsv',
             'windows':'04_backward/outputs/windows.tsv',
             'kin':'19_erfurt_pedigree/outputs/comparison.tsv',
             'array_rules':'17_erfurt_phase/stage.py'}
    for key,name in names.items():
        pin(key,'modern_placement/'+name)
    for r in read(REF/'ledger'):
        k = r['key']
        if k in ('quality','map','replay','partition','imputation','archaeology'):
            pin(k,r['source'],r['accession'])
            check(r['sha256']==inventory[-1]['sha256'],k)
        elif k in ('matrix','annotation','snp','reserved') or k.startswith('h5_'):
            inventory.append(r)
    for r in read(REF/'products'):
        if r['family']=='A':
            inventory.append(dict(key=r['file'],source=r['file'],accession='Study 15 '+BASE,
                                  size_bytes=r['size_bytes'],sha256=r['sha256']))
    r, = [r for r in read(REF/'aligned') if r['key']=='archived6']
    inventory.append(dict(key=r['key'],source=r['source'],accession=r['accession'],
                          size_bytes='1526809',sha256=r['sha256']))
    check(len(set(r['key'] for r in inventory))==len(inventory)==68,'inventory')
    return inventory


if __name__=='__main__':
    inv = stage()
    p = OUT/'inputs.tsv'
    if not p.exists():
        save(p,inv)
    check(read(p)==inv,'sources')
    print(len(inv),digest(p))
