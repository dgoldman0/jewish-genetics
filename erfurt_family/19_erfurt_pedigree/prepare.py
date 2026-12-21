"""Use the archived public marker grid and replay the hidden sibling search."""
import csv
import os
from hashlib import sha256
from pathlib import Path
import sys

import numpy as np
from stage import design_sha, HERE, REF, OUT, WORK, IDS, FULL, HALF, PLAN, check, digest, read, save

PUB = Path.home()/'jewish-genetics'
MANIFEST = '3f64bcaab4f8c151c730a4080c31bedf988611e8fffcf9fa62be032320662df1'


def validate():
    check(PUB in HERE.parents and os.getpriority(os.PRIO_PROCESS,0)>=15 and
          os.environ.get('OPENBLAS_NUM_THREADS')=='1','workstation')
    check(design_sha()==PLAN and digest(OUT/'inputs.tsv')==MANIFEST, 'registered inputs')
    files = {}
    for r in read(OUT/'inputs.tsv'):
        key = r['key']
        p = REF/key
        if key=='matrix':
            p = PUB/r['source']
        if key=='annotation':
            p = PUB.parent/'adna-cross-site-kinship/02_pacific/work'/r['source']
        check(p.stat().st_size==int(r['size_bytes']) and digest(p)==r['sha256'],key)
        files[key] = p
    return files


def replay(out):
    from genetic_network.model import Panel, decode
    from genetic_network.pedigrees.search import report
    panel = Panel.read(REF/'panel')
    records = [decode(line) for line in (REF/'evidence').read_text().splitlines()]
    ends = IDS[::2]
    rows = []
    for mode, evidence in (('segments',[]),('families',records)):
        t = report(panel,between=ends,records=evidence,hide=[ends])
        via = sorted(r['b'] for r in t['candidates'][0] if r['known']==2)
        old, = [r for r in read(REF/'hidden') if (r['panel'],r['mode'],r['a'],r['b'])==('main',mode,*ends)]
        check(int(old['intermediaries'])==len(via) and old['via']==(','.join(via) or 'none'),mode)
        rows.append(dict(mode=mode,hidden='-'.join(ends),via=old['via'],count=len(via)))
    save(out/'search.tsv',rows)
    t = report(panel,trio=IDS,records=records,hide=[ends])
    models = t['models'][0]
    check(len(models)==70 and {r['model'] for r in models if r['feasible']}=={FULL,HALF},'feasible histories')
    save(out/'models.tsv',models)
    return panel


def metadata(files,panel,out):
    rows = [r for r in read(files['quality']) if r['role']=='FOCAL_ERFURT']
    who = {r['id']:r for r in rows}
    check(len(who)==len(rows)==33,'Erfurt sample count')
    with files['annotation'].open(encoding='utf-8-sig',errors='replace') as f:
        ann = {r[0].strip():[x.strip() for x in r] for r in csv.reader(f,delimiter='\t') if r and r[0].strip() in who}
    family = {r['sample']:r for r in read(files['identity'])}
    info = []
    for person,q in who.items():
        a = ann[person]
        check(a[47].lower()==q['release'].lower()=='pass' and q['build']=='GRCh37' and
              a[2]==person.split('.')[0] and a[12]==q['full_date'] and a[21]==q['assay'] and
              [a[i] for i in (39,40,42,43,48)]==[q[k] for k in ('mt','damage','x','hapcon','warning')],person)
        role = 'reference'
        if person in IDS:
            role = ('son','mother','daughter')[IDS.index(person)]
            f = family[person]
            check(f['assay']==q['assay']==panel.people[person]['assay']=='1240k' and
                  q['exclude']=='none' and f['date']==q['full_date']==panel.people[person]['date'] and
                  all(f[k]==q[k] for k in ('mt','damage','x','hapcon','warning','build')),person)
        elif person=='I13869.AG':
            role = 'omit_family'
        elif q['exclude']!='none':
            role = 'omit_quality'
        info.append(dict(id=person,role=role,age=family[person]['age'] if person in IDS else 'NA',
                         date=q['full_date'],**{k:q[k] for k in ('assay','build','snps1240k','coverage',
                         'release','damage','mt','x','hapcon','warning','review','exclude','source')}))
    check(len({a[2] for a in ann.values()})==33,'distinct people')
    refs = [r['id'] for r in info if r['role']=='reference']
    strict = [x for x in refs if who[x]['assay']=='1240k']
    check(len(refs)==28 and len(strict)==21 and set(IDS).isdisjoint(refs),'reference panel')
    save(out/'people.tsv',info)
    return who,dict(erfurt=refs,capture=strict)


def arrays(files,who,refs):
    people = list(IDS)+refs['erfurt']
    indices = [int(who[k]['idx']) for k in people]
    with np.load(files['matrix'],allow_pickle=False) as z:
        c,b,m,t = [z[k] for k in ('chrom','bp37','cm','is_tv')]
        for row,v in zip(read(files['maps']),(c,b,t,m),strict=True):
            check(sha256(v.tobytes()).hexdigest()==row['sha256'],row['source'])
        check(z['genetic_id'][indices].tolist()==people and len(c)==1145078,'archive order')
        packed = z['packed_mat'][indices]
    use = ~(((c==6)&(b>=25000000)&(b<=35000000))|((c==8)&(b>=7000000)&(b<=13000000)))
    check(np.array_equal(np.unique(c),np.arange(1,23)) and
          ((np.diff(b)>0)|(np.diff(c)>0)).all(),'marker order')
    unpack = ((np.arange(256)[:,None]>>np.array([6,4,2,0]))&3).astype('u1')
    data = {}
    for person,p in zip(people,packed,strict=True):
        x = unpack[p].ravel()[:len(c)][use]
        check(not (x==1).any(),('single allele',person,int((x==1).sum())))
        data[person] = np.where(x==3,2,x//2).astype('u1')
    raw = dict(chrom=c[use],cm=m[use].astype('f8'),bp=b[use],tv=t[use],
               calls=np.column_stack([data[k] for k in IDS]))
    for key,peers in refs.items():
        sample = np.stack([data[k] for k in peers])
        counts = [(sample==i).sum(axis=0,dtype='i2') for i in (1,0)]
        yield key,dict(raw,ones=counts[0],zeros=counts[1])


def main(dest):
    files = validate()
    sys.path.insert(0,str(REF))
    from joint.markers import eligible,select,audit
    dest.mkdir()
    panel = replay(dest)
    who,refs = metadata(files,panel,dest)
    checks = []
    for name,d in arrays(files,who,refs):
        keep = eligible(d['ones'],d['zeros'],d['calls'])
        d = {k:v[keep] for k,v in d.items()}
        maps = select(d)
        for idx in maps.values():
            check(len(np.unique(d['chrom'][idx]))==22,'chromosomes')
        obs = dest/(name+'.npz')
        np.savez(obs,release=panel.digest,people=IDS,assays=['1240k']*3,marker_stage='unspaced',**d)
        checks.append(dict(panel=name,peers=len(refs[name]),eligible=int(keep.sum()),
                           input_sha256=digest(obs),**audit(d,maps)))
        print(name,len(refs[name]),int(keep.sum()),{k:len(x) for k,x in maps.items()})
    save(dest/'maps.tsv',checks)


if __name__=='__main__':
    main(WORK/sys.argv[1])
