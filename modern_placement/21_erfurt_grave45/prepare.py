"""Assemble the public four-person observation set and replay the previous trio grids."""
import csv
import os
from hashlib import sha256
from pathlib import Path
import sys

import numpy as np
from stage import HERE, REF, OUT, WORK, IDS, PLAN, RESERVED, TRAIN, check, digest, read, save
from models import OBSERVED, catalogue

PUB = Path.home()/'jewish-genetics'
MANIFEST = '1986d2aa84b203d57404a286b97033a344046929a6240f1c92bede925ad30f20'
sys.path.insert(0,str(REF))


def validate():
    check(PUB in HERE.parents and os.getpriority(os.PRIO_PROCESS,0)>=15 and
          os.environ.get('OPENBLAS_NUM_THREADS')=='1','workstation')
    check(digest(HERE/'DESIGN.md')==PLAN and digest(OUT/'inputs.tsv')==MANIFEST,'registered inputs')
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


def metadata(files,out):
    q = {r['id']:r for r in read(files['quality']) if r['role']=='FOCAL_ERFURT'}
    prev = {r['id']:r for r in read(files['people'])}
    prior = {r['id']:r for r in read(files['burials'])}
    group = {r['sample_id']:r for r in read(files['groups'])}
    with files['annotation'].open(encoding='utf-8-sig',errors='replace') as f:
        ann = {r[0].strip():[x.strip() for x in r] for r in csv.reader(f,delimiter='\t') if r and r[0].strip() in q}
    check(q.keys()==prev.keys()==ann.keys() and len({a[2] for a in ann.values()})==len(q)==33,'IDs')
    people = []
    for k in [*IDS,*sorted(set(prev)-set(IDS))]:
        a,s,g = ann[k],prev[k],group[k.split('.')[0]]
        check(a[47].lower()==q[k]['release'].lower()=='pass' and s['build']=='GRCh37' and
              a[2]==g['sample_id'] and a[12]==s['date']==q[k]['full_date'] and a[21]==s['assay'] and
              [a[i] for i in (39,40,42,43,48)]==[s[t] for t in ('mt','damage','x','hapcon','warning')] and
              all(q[k][t]==v for t,v in s.items() if t not in ('role','age','date')),k)
        role = 'omit_relative' if k=='I14854.AG' else s['role']
        if k in IDS:
            role = OBSERVED[IDS.index(k)]
            f = prior[k]
            check(f['age']==g['estimated_age'] and f['grave']==g['grave'] and f['assay']=='1240k' and
                  f['exclude']=='none' and all(f[t]==s[t] for t in set(f)&set(s)-{'role','age'}),k)
        control = role=='reference' and s['assay']=='1240k' and int(s['snps1240k'])>=400000
        people.append(dict(s,role=role,control=int(control),age=g['estimated_age'],grave=g['grave'].split()[0],
                           sex=g['sex'],subgroup=g['subgroup']))
    save(out/'people.tsv',people)
    save(out/'histories.tsv',catalogue(people[:4]))
    return q,people,[r['id'] for r in prev.values() if r['role']=='reference']


def arrays(files,who,ids):
    indices = [int(who[k]['idx']) for k in ids]
    with np.load(files['matrix'],allow_pickle=False) as z:
        c,b,m,t = [z[k] for k in ('chrom','bp37','cm','is_tv')]
        for row,v in zip(read(files['map']),(c,b,t,m),strict=True):
            check(sha256(v.tobytes()).hexdigest()==row['sha256'],row['source'])
        check(z['genetic_id'][indices].tolist()==ids and len(c)==1145078,'archive order')
        packed = z['packed_mat'][indices]
    use = ~(((c==6)&(b>=25000000)&(b<=35000000))|((c==8)&(b>=7000000)&(b<=13000000)))
    check(np.array_equal(np.unique(c),np.arange(1,23)) and
          ((np.diff(b)>0)|(np.diff(c)>0)).all(),'marker order')
    unpack = ((np.arange(256)[:,None]>>np.array([6,4,2,0]))&3).astype('u1')
    data = {}
    for person,p in zip(ids,packed,strict=True):
        x = unpack[p].ravel()[:len(c)][use]
        check(not (x==1).any(),('single allele',person))
        data[person] = np.where(x==3,2,x//2).astype('u1')
    return dict(chrom=c[use],cm=m[use].astype('f8'),bp=b[use],tv=t[use]),data


def subset(d,i):
    return {k:v[i] for k,v in d.items()}


def counts(d,refs):
    return dict(d,ones=(refs==1).sum(axis=1,dtype='i2'),zeros=(refs==0).sum(axis=1,dtype='i2'))


def main(dest):
    files = validate()
    from genetic_kinship.markers import eligible,select,audit
    dest.mkdir()
    who,people,old = metadata(files,dest)
    refs = [r['id'] for r in people if r['role']=='reference']
    check(set(old)-{IDS[-1],'I14854.AG'}==set(refs) and len(refs)==26,'references')
    raw,x = arrays(files,who,list(IDS[:3])+old)
    def stack(keys):
        return np.column_stack([x[k] for k in keys])
    grids = []
    for row in read(files['old_grid']):
        r = [k for k in old if row['panel']=='erfurt' or who[k]['assay']=='1240k']
        d = counts(dict(raw,calls=stack(IDS[:3])),stack(r))
        d = subset(d,eligible(d['ones'],d['zeros'],d['calls']))
        info = dict(peers=len(r),eligible=len(d['cm']),**audit(d,select(d)))
        check(all(str(v)==row[k] for k,v in info.items()),'trio replay')
        grids.append(dict(split='trio_replay',panel=row['panel'],**info))
    panel = stack(refs)
    d = counts(dict(raw,calls=stack(IDS)),panel)
    keep = eligible(d['ones'],d['zeros'],d['calls'])
    for split,chrom in [('train',TRAIN),('reserved',RESERVED)]:
        i = keep & np.isin(d['chrom'],chrom)
        for key,cols in [('erfurt',list(range(len(refs)))),
                         ('capture',[j for j,k in enumerate(refs) if who[k]['assay']=='1240k'])]:
            if key=='capture' and split=='reserved':
                continue
            a = panel[i][:,cols]
            v = counts(subset(d,i),a)
            v = subset(v,eligible(v['ones'],v['zeros'],v['calls']))
            maps = select(v)
            grids.append(dict(split=split,panel=key,peers=len(cols),eligible=len(v['chrom']),**audit(v,maps)))
            np.savez(dest/(split+'_'+key+'.npz'),**v)
            if key=='erfurt' and split=='train':
                np.savez(dest/'peers.npz',panel=a,ids=refs)
    save(dest/'grids.tsv',grids)
    for g in grids:
        print(*[g[k] for k in ('split','panel','peers','eligible','all_sites','tv_sites')])


if __name__=='__main__':
    main(WORK/sys.argv[1])
