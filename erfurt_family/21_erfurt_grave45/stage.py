"""Pin public data identities, the earlier windows and the experimental likelihood code."""
import csv
from pathlib import Path
from hashlib import sha256
import subprocess

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
WORK, OUT = HERE/'work', HERE/'outputs'
REF = WORK/'inputs'
BASE = 'aedddbc078dd29c38e64316bc1df6bc298d903eb'
TOOL = 'cbf3c53ef5d2d75bc9f9ebb3f617ee4976099569'
PLAN = '67a816ac6e223e4a2d78b278ab6f8d878bf4b7d8749d236fa40daecaa1b6553f'
IDS = ('I14853.AG','I14850.AG','I14898.AG','I13867.AG')
RESERVED = (1,4,5)
TRAIN = tuple(i for i in range(1,23) if i not in RESERVED)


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
    check(digest(HERE/'DESIGN.md')==PLAN,'registration')
    items = []
    def fetch(repo,rev,name,key):
        p = REF/key
        data = subprocess.check_output(['git','-C',repo,'show',rev+':'+name])
        p.parent.mkdir(exist_ok=True,parents=True)
        if not p.exists():
            p.write_bytes(data)
        check(p.read_bytes()==data,key)
        items.append(dict(key=key,source=name,accession=repo.name+' '+rev,
                          size_bytes=str(len(data)),sha256=digest(p)))
    for key,name in {
        'quality':'modern_placement/04_backward/outputs/quality.tsv',
        'people':'modern_placement/19_erfurt_pedigree/outputs/people.tsv',
        'old_grid':'modern_placement/19_erfurt_pedigree/outputs/maps.tsv',
        'burials':'modern_placement/20_erfurt_daughter/outputs/people.tsv',
        'windows':'modern_placement/20_erfurt_daughter/outputs/family.tsv',
        'archive':'modern_placement/20_erfurt_daughter/outputs/inputs.tsv',
        'groups':'tarrega_erfurt_kinship/06_historical_archival_cross_check/outputs/erfurt_bioarchaeology_isotopes.tsv',
        'map':'medieval_tsarfat/03_demographic_separation/outputs/map_inputs.tsv'
    }.items():
        fetch(ROOT,BASE,name,key)
    repo = ROOT.parent/'genetic-network-discovery'
    names = subprocess.check_output(['git','-C',repo,'ls-tree','-r','--name-only',TOOL,'--',
                                     'genetic_kinship'],text=True).splitlines()
    for name in names:
        if '/tests/' not in name and name.endswith(('.cpp','.py')):
            fetch(repo,TOOL,name,name)
    items.extend(r for r in read(REF/'archive') if r['key'] in ('matrix','annotation'))
    check(len({r['key'] for r in items})==len(items)==24,'source count')
    return items


if __name__=='__main__':
    rows = stage()
    file = OUT/'inputs.tsv'
    if not file.exists():
        save(file,rows)
    check(read(file)==rows,'inputs')
    print(len(rows),digest(file))
