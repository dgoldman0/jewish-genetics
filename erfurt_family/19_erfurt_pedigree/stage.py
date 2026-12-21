"""Reconstruct the public data ledger and stage exact source revisions for the compute host."""
from pathlib import Path
from hashlib import sha256
from subprocess import check_output
import csv

BASE = 'f37df9fa7d3ca0f295f0eb1829c5e85ed15d0f10'
JOINT = 'cb9f3eeb30a7cbbe24beda6885eba7b9278627b7'
BUILDER = '81b142b9a2b3b5b1f0e74605fb9001f22bbb62a1'
PLAN = '10b35bd67ba74f824c4d936a81cfc102bf95e351ea9aacb2c9fd9cd007293e4c'
HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
OUT, WORK = HERE/'outputs', HERE/'work'
REF = WORK/'inputs'
IDS = ('I14853.AG','I14850.AG','I14898.AG')
FULL, HALF = 'parent_siblings','branches_1_1'


def design_sha():
    """Check the registered wording with the relative links it had at registration."""
    text = (HERE / "DESIGN.md").read_bytes()
    text = text.replace(b'](../../network_registry/family/README.md)',
                        b'](../13_family_evidence/README.md)')
    return sha256(text).hexdigest()


def check(value, label):
    if not value:
        raise ValueError(label)


def digest(path):
    h = sha256()
    with path.open('rb') as f:
        for block in iter(lambda:f.read(2**20), b''):
            h.update(block)
    return h.hexdigest()


def read(path):
    with path.open(encoding='utf8', newline='') as f:
        return list(csv.DictReader(f, delimiter='\t',strict=True))


def save(path, rows):
    rows = list(rows)
    with path.open('x', encoding='utf8', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]),delimiter='\t',lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)


def stage():
    check(design_sha() == PLAN, 'plan')
    inventory = []

    def fetch(repo, rev, name, key):
        path = REF/key
        data = check_output(['git','-C',repo,'show',rev+':'+name])
        path.parent.mkdir(exist_ok=True,parents=True)
        if not path.exists():
            path.write_bytes(data)
        check(path.read_bytes()==data, key)
        inventory.append(dict(key=key, source=name, accession=repo.name+' '+rev,
                              size_bytes=str(len(data)), sha256=digest(path)))

    mp = 'modern_placement/'
    for key,name in {
        'hidden':mp+'13_family_evidence/outputs/hidden.tsv',
        'evidence':mp+'13_family_evidence/outputs/pedigrees.jsonl',
        'identity':mp+'15_erfurt_transmissions/outputs/identity.tsv',
        'quality':mp+'04_backward/outputs/quality.tsv',
        'maps':'medieval_tsarfat/03_demographic_separation/outputs/map_inputs.tsv',
        'cache':mp+'17_erfurt_phase/outputs/inputs.tsv'
    }.items():
        fetch(ROOT,BASE,name,key)
    builder = ROOT.parent/'genetic-network-discovery'
    fetch(builder,BUILDER,'applications/jewish/update/outputs/panel.jsonl','panel')
    joint = ROOT.parent/'adna-cross-site-kinship'
    for repo,rev,prefix,drop in ((builder,BUILDER,'genetic_network/',''),
                                 (joint,JOINT,'03_adaptive_kinship/joint/','03_adaptive_kinship/')):
        names = check_output(['git','-C',repo,'ls-tree','-r','--name-only',rev,'--',prefix],
                             text=True).splitlines()
        for name in names:
            if name.endswith(('.py','.cpp')):
                fetch(repo,rev,name,name.removeprefix(drop))
    rows = [r for r in read(REF/'cache') if r['key'] in ('matrix','annotation')]
    check(len(rows)==2, 'public archives')
    return inventory+rows


if __name__=='__main__':
    inv = stage()
    OUT.mkdir(exist_ok=True)
    p = OUT/'inputs.tsv'
    if not p.exists():
        save(p,inv)
    check(read(p)==inv,'input manifest')
    print(len(inv),digest(p))
