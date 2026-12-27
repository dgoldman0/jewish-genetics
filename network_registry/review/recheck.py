"""Fixed GRCh37 intervals and AADR identity controls. Run on the public compute copy."""
import argparse
import csv
from itertools import combinations
from pathlib import Path
import subprocess
import sys
import tempfile

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
H = ROOT / 'historical_network'
OUT = HERE / 'outputs'
S10 = H / '10_network_update'
sys.path.insert(0, str(S10))
import common as rules
import measure

S06 = H / '06_replay/outputs'
S11 = H / '11_calibration/outputs'
S22 = H / '22_levant_medieval_jewish_geva/outputs'
KIN = ROOT / 'medieval_jewish_kinship/outputs'
read, save, require = rules.read, rules.save, rules.require
TARGETS = [
    ('06/490', 'I13863.AG.TW', 'I14736.AG', 7, 137095766, 150477464),
    ('06/18', 'I14847.AG', 'I14897.AG.TW', 1, 240850793, 249210707),
]


def intervals(matrix):
    people = read(S10 / 'outputs/people.tsv')
    direct = {r['person']: r['direct'] for r in people}
    roster = KIN / 'historical_roster.tsv'
    capture = next(r for r in read(roster) if r['genetic_id'] == 'I14847.AG')
    people.append(dict(person='capture', direct=capture['genetic_id'], idx=capture['idx']))
    with tempfile.TemporaryDirectory() as tmp:
        measure.WORK = Path(tmp)
        for tag, path in [('roster', roster), ('map', ROOT / 'medieval_tsarfat/03_demographic_separation/outputs/map_inputs.tsv'),
                          *((k, S06 / (k+'.tsv')) for k in ['partition', 'check', 'audit'])]:
            (measure.WORK / (tag+'.tsv')).symlink_to(path)
        data = measure.grid(matrix, people)
        ctl = measure.replicate(data)
    save(OUT/'replay.tsv', [dict(**ctl, matrix=rules.MATRIX, numpy=np.__version__)])
    catalog = read(S11 / 'catalog.tsv')
    obs = {r['ref']: r for r in read(S11 / 'observations.tsv') if r['replaced'] == 'original'}
    extended = read(S22 / 'stage1_cluster_mj_extensions.tsv')
    result = []
    for ref, a, b, chrom, lo, hi in TARGETS:
        match = [r for r in extended if {r['mj1'],r['mj2']} == {a,b} and
                 tuple(int(r[k]) for k in ('chrom','start_bp','end_bp')) == (chrom,lo,hi)]
        require(len({(r['start_cm'],r['end_cm'],r['length_cm']) for r in match}) == 1, ref)
        old = next(r for r in catalog if r['ref'] == ref)
        require({old['left'],old['right']} == {a,b} and int(old['chrom']) == chrom, ref)
        other = [r for r in catalog if {r['left'],r['right']} == {a,b} and r['hard'] == '0' and r['ref'] != ref]
        left, right = int(old['start_bp']), int(old['end_bp'])
        require(lo < left <= hi and hi <= right, 'Unexpected flank')
        spans = [('previous', left, right, int(old['minimum'])), ('extended', lo, hi, 12),
                 ('added_left', lo, left-1, 12)]
        for first in ([a,'capture'] if a == 'I14847.AG' else [a]):
            for kind, start, end, minimum in spans:
                rows = [dict(chrom=chrom,start_bp=start,end_bp=end)]
                if kind == 'added_left':
                    rows.append(dict(chrom=chrom,start_bp=lo,end_bp=hi))
                rows.extend(r for r in other if float(r['length_cm']) >= minimum)
                counts = measure.counts_for(data,first,b,rows)
                for split in ['check','audit']:
                    value = counts[split][0]
                    if first == a and kind == 'previous':
                        prior = obs[ref]
                        require(all(float(prior[split+'_'+k]) == value[k] for k in rules.FIELDS)
                                and prior[split] == value['result'], ref+' old comparison changed')
                    result.append(dict(ref=ref, first=a if first == 'capture' else direct[a],
                                       second=direct[b], assay='supplement' if first=='capture' else 'registered',
                                       chrom=chrom, span=kind, start_bp=start, end_bp=end,
                                       partition=split, **value))
    save(OUT/'erfurt.tsv', result)


def extract(folder):
    paths = [folder / name for name in ('2M.geno.zst','v66.p1_2M_compatibility.aadr.patch.PUB.ind',
            'v66.p1_1240K.aadr.PUB.anno','v66.p1_2M_compatibility.aadr.patch.PUB.snp')]
    meta = read(KIN/'inputs.tsv')[:3]
    expected = [r['sha256'] for r in meta] + [next(r['sha256'] for r in read(S22/'inputs.tsv')
                                                   if r['key'] == 'aadr_2m_snp')]
    for path, digest in zip(paths,expected,strict=True):
        require(rules.digest(path) == digest, path.name)
    geno, ind, anno, snp = paths
    ids = [line.split()[0] for line in ind.read_text().splitlines()]
    require(len(ids) == len(set(ids)) == 23098, 'AADR individual order')
    with snp.open() as f:
        grid = [(int(s[1]),(s[4] in 'AG') != (s[5] in 'AG'),s[4] in 'ACGT' and s[5] in 'ACGT')
                for line in f if (s := line.split())]
    chrom, tv, valid = np.array(grid,dtype='i2').T
    use = (chrom >= 1) & (chrom <= 22) & (valid == 1)
    people = set(who for _,triple in TRIPLES for who in triple)
    with anno.open() as f:
        info = {s[0]:s for s in csv.reader(f,delimiter='\t') if s[0] in people}
    require(set(info) == people, 'annotations')
    save(OUT/'identity_samples.tsv', [dict(id=s[0], master=s[2], skeleton=s[3], tissue=s[4], date=s[12],
        assay=s[20], method=s[21], sites=s[26], sex=s[30], Y=s[34], mt=s[38], mt_interval=s[39],
        damage=s[40], libraries=s[45], status=s[47], warnings=s[48], publication=s[7], accession=s[8])
        for _,s in sorted(info.items())])
    calls = {}
    with subprocess.Popen(['zstdcat',str(geno)],stdout=subprocess.PIPE) as worker:
        header = worker.stdout.read(48).split(b'\0')[0].split()
        require(header[0] == b'TGENO' and list(map(int,header[1:3])) == [len(ids),len(grid)], 'AADR dimensions')
        n = (len(grid)+3)//4
        for who in ids:
            raw = worker.stdout.read(n)
            require(len(raw)==n, 'short TGENO record')
            if who in people:
                packed = np.frombuffer(raw,dtype='u1')
                g = ((packed[:,None] >> np.array([6,4,2,0],dtype='u1')) & 3).ravel()[:len(grid)]
                calls[who] = g
        require(not worker.stdout.read(1) and worker.wait()==0, 'TGENO stream')
    save(OUT/'reference.tsv', [dict(file=p.name,bytes=p.stat().st_size,sha256=h,
         source='AADR v66.p1 GRCh37 doi:10.7910/DVN/FFIDCW') for p,h in zip(paths,expected,strict=True)])
    return calls, chrom, use, tv.astype(bool)


TRIPLES = [('AT-590B',('IAG001.AG','I12978.AG','YAG001.AG')),
           ('AT-626-628',('KUM001.AG','I12977.AG','KUR001.AG')),
           ('grave21',('I13863.AG','I13863.TW','I14736.AG')),
           ('grave33',('I14897.AG','I14897.TW','I14736.AG')),
           ('grave17',('I14847.AG','I14847.SG','I14736.AG'))]


def identity(folder):
    calls, chrom, use, tv = extract(folder)
    results=[]
    for tag,triple in TRIPLES:
        valid = use & np.logical_and.reduce([calls[s] < 3 for s in triple])
        for first,second in combinations(triple,2):
            x,y = calls[first],calls[second]
            mismatch = np.where((x==1)|(y==1),.5,(x!=y).astype(float))
            for sites,mask in [('all',valid),('tv',valid & tv)]:
                n = np.bincount(chrom[mask],minlength=23)
                d = np.bincount(chrom[mask],weights=mismatch[mask],minlength=23)
                for c in range(23):
                    results.append(dict(group=tag,a=first,b=second,markers=sites,chrom=c or 'all',
                        overlap=n[c] if c else n.sum(), differences=d[c] if c else d.sum()))
    save(OUT/'identity_counts.tsv',results)


if __name__ == '__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('matrix',type=Path)
    parser.add_argument('archive',type=Path)
    args=parser.parse_args()
    OUT.mkdir(parents=True,exist_ok=True)
    intervals(args.matrix)
    identity(args.archive)
