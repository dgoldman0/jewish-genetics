"""Prepare pinned public records, code, coordinate maps and acquisition digests."""
from pathlib import Path
import csv
from hashlib import sha256
import subprocess
import sys

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
WORK, OUT = HERE/'work', HERE/'outputs'
REF = WORK/'inputs'
sys.path.insert(0,str(REF))
BASE = '0237f72472f4e76371ac482024f001848da83b56'
TOOL = 'b078a96a3d67dc598d79c556248e9bbf055d7e9a'
NET = 'b59af6799ba6c975182ffeed129177ad12a593dc'
RELEASE = '393ff1c403a9613b0b9c4381fd9216e3447b06d8bf5b285e8a927c086eada34c'
PLAN = '6d775bb945681dba0e829e52deff8bb29db55f10147cf8451da73e61df46bd12'
YCHECK = '8bee80874ac68883d531f8b25f826f9eeea7bdfc60f10fd86de3e23e3e419fb9'
IDS = S,M,D,W,G = ('I14853.AG','I14850.AG','I14898.AG','I13867.AG','I13865.AG')
H = 'I14904.AG'
MALES = S,G,H
HOLD = (1,4,5,6,9,12,19,22)
TRAIN = tuple(c for c in range(1,23) if c not in HOLD)
LEAF = 'https://raw.githubusercontent.com/genid/Yleaf/eaf7b30fd50ec015360f2e0d64b23be7e0929d2f/yleaf/data/hg19/new_positions.txt'
TREE = 'https://www.yfull.com/tree/R-Z2103/'
YSHA = 'ac90cda4de31922cee6955052c4397b492a912d19395a5cace062dc82b4f4bc0'
EXTERNAL = {
    'public.ind': (13994513,1017460,'c7500f8d337a42833d034800f989e1c6419855a6427769cc74de9d0a8bf76f98'),
    'public.snp': (13994514,77679819,'1189e253b82058822fddabc4966c1448dea70373a96c40106e720bedd93b55bf'),
    'a/header': (13994829,48,'bd1412e2d645eb4173f3452803eb10c33e804089931eee21f7041939d99fc022'),
    'a/'+S: (13994829,308254,'bd843823f9df657d29a0e5f8711cdf7242ac12ecd74a053e87356d8c0be1a6de'),
    'a/'+G: (13994829,308254,'3fbee3d2cc5ee1d3ea965ed1ff3f3c176761ab3e0d6fb0b1f978838d38e367de'),
    'a/'+H: (13994829,308254,'b8eb0e3dad1cecd6e55d6531624ad365d117697cb3ab991c2f6556ea240bdf9d'),
    'new_positions.txt': (0,9548973,'1c259a8a093fbe11a604ad971c5002d5bf1e7b579fec9fa0b641c2979ef96af0')
}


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
    check(digest(HERE/'DESIGN.md')==PLAN and digest(HERE/'Y_CHECK.md')==YCHECK,'plans')
    rows = []
    def pin(repo,rev,source,key):
        p = REF/key
        data = subprocess.check_output(['git','-C',repo,'show',rev+':'+source])
        p.parent.mkdir(exist_ok=True,parents=True)
        if not p.exists():
            p.write_bytes(data)
        check(p.read_bytes()==data,key)
        rows.append(dict(key=key,source=source,accession=repo.name+' '+rev,size_bytes=str(len(data)),sha256=digest(p)))
    for key,name in {
        'sources.py':'15_erfurt_transmissions/sources.py','archive':'15_erfurt_transmissions/outputs/inputs.tsv',
        'historic':'16_erfurt_search/outputs/historical.tsv','earlier':'16_erfurt_search/outputs/direct_tests.tsv',
        'people':'21_erfurt_grave45/outputs/people.tsv','helper.py':'21_erfurt_grave45/models.py'
    }.items():
        pin(ROOT,BASE,'modern_placement/'+name,key)
    pin(ROOT,BASE,'tarrega_erfurt_kinship/03_diploid_imputation_ancibd/outputs/ancibd_segments.tsv','segments')
    for r in read(REF/'archive'):
        k = r['key']
        if k in ('quality','map','replay','partition','archaeology'):
            pin(ROOT,r['accession'],r['source'],k)
            check(rows[-1]['sha256']==r['sha256'],k)
        elif k in ('annotation','matrix','snp','reserved','h5_5'):
            rows.append(r)
    repo = ROOT.parent/'genetic-network-discovery'
    for name in subprocess.check_output(['git','-C',repo,'ls-tree','-r','--name-only',TOOL,'--',
                                         'genetic_network','genetic_kinship'],text=True).splitlines():
        if '/tests/' not in name and name.endswith(('.cpp','.py')):
            pin(repo,TOOL,name,name)
    for k,source in [('panel','jewish.jsonl'),('births','context/jewish/pedigrees.jsonl'),
                     ('register','context/jewish/people.tsv')]:
        pin(ROOT.parent/'genetic-networks',NET,'releases/'+RELEASE+'/'+source,k)
    for k,(number,n,h) in EXTERNAL.items():
        src = LEAF if not number else 'https://dataverse.harvard.edu/api/access/datafile/'+str(number)
        ref = 'AADR v66.p1 GRCh37 doi:10.7910/DVN/FFIDCW' if number else 'Yleaf eaf7b30 hg19'
        rows.append(dict(key=k,source=src,accession=ref,size_bytes=str(n),sha256=h))
    rows.append(dict(key='tree',source=TREE,accession='YFull v14.08.00',size_bytes='888586',sha256=YSHA))
    # The final two inputs belong to the original-read supplement.
    for person in (S,G):
        r, = read(OUT/(person+'_file.tsv'))
        rows.append(dict(key='bam_'+person,source=r['url'],accession=r['study']+' '+r['run']+' '+r['md5'],
                         size_bytes=r['bytes'],sha256=r['sha256']))
    check(len({r['key'] for r in rows})==len(rows),'source keys')
    return rows


if __name__=='__main__':
    file = OUT/'inputs.tsv'
    rows = stage()
    if not file.exists():
        save(file,rows)
    check(read(file)==rows,'inventory')
    print(len(rows),digest(file))
