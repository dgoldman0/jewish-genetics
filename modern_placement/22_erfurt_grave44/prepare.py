"""Verify the two public archive grids and the Erfurt records on the workstation."""
import os
import sys
import csv
from pathlib import Path
import numpy as np
from stage import (HERE,REF,OUT,WORK,PLAN,YCHECK,IDS,S,M,D,W,G,H,MALES,EXTERNAL,
                   read,save,check,digest)
import sources

PUB = Path.home()/'jewish-genetics'
MANIFEST = '0c40a1ef753a8df8a820afb87d82d2aae082d7ce09bb84c913f1cc7ad046a9ed'


def files():
    check(PUB in HERE.parents and os.getpriority(os.PRIO_PROCESS,0)>=15 and
          os.environ.get('OPENBLAS_NUM_THREADS')=='1','workstation')
    check(digest(HERE/'DESIGN.md')==PLAN and digest(HERE/'Y_CHECK.md')==YCHECK and
          digest(OUT/'inputs.tsv')==MANIFEST,'registered files')
    f = {}
    for r in read(OUT/'inputs.tsv'):
        k,name = r['key'],r['source']
        if k.startswith('bam_'):
            continue  # The separate read pass verifies these during acquisition.
        if k=='tree':
            continue  # Public hierarchy checked on the staging machine.
        p = REF/k
        if k=='annotation':
            p = PUB.parent/'adna-cross-site-kinship/02_pacific/work'/name
        elif k=='snp':
            p = PUB/'shared_public'/name
        elif k in ('matrix','h5_5'):
            p = PUB/name
        elif k=='reserved':
            p = PUB/'placement_replay.BrNbnCHA'/name
        elif k in EXTERNAL:
            p = WORK/k
            if k.startswith('a/'):
                check(digest(WORK/'b'/p.name)==r['sha256'],'range copy')
        check(p.stat().st_size==int(r['size_bytes']) and digest(p)==r['sha256'],k)
        f[k] = p
    return f


def people(f,out):
    prev = read(f['people'])
    who = {r['id']:r for r in read(f['quality']) if r['role']=='FOCAL_ERFURT'}
    burial = {r['sample_id']:r for r in read(f['archaeology'])}
    panel = {r['id']:r for r in read(f['register']) if 'Erfurt' in r['site']}
    h = {r['id']:r for r in read(f['historic']) if r['id'] in who and r['capture'] and r['exclude']=='none'}
    with f['annotation'].open(encoding='utf-8-sig',errors='replace') as a:
        ann = {r[0].strip():[x.strip() for x in r] for r in csv.reader(a,delimiter='\t') if r and r[0].strip() in who}
    check(len(who)==len(prev)==len(ann)==len(burial)==33 and set(panel)<=set(who),'archive identities')
    records = []
    for r in prev:
        k = r['id']
        a,q,b = ann[k],who[k],burial[k.split('.')[0]]
        check(a[2]==b['sample_id'] and a[12]==r['date']==q['full_date'] and r['age']==b['estimated_age']
              and a[21]==r['assay'] and r['sex']==b['sex'] and r['build']=='GRCh37'
              and a[47].lower()==r['release'].lower()=='pass'
              and [a[i] for i in (39,40,42,43,48)]==[r[t] for t in ('mt','damage','x','hapcon','warning')],k)
        if k in panel:
            check(all(panel[k][t]==r[t] for t in ('date','assay','sex','build','warning')) and
                  panel[k]['master_id']==a[2],k)
        if k in h:
            check(h[k]['capture'].split('.')[0]==a[2] and h[k]['build']==r['build'] and float(h[k]['gp99'])>=.65,k)
        if k in IDS or k==H:
            check(k in panel and r['assay']=='1240k' and r['exclude']=='none',k)
        records.append(dict(id=k,grave=r['grave'],age=r['age'],sex=r['sex'],group=r['subgroup'],
                            panel=int(k in panel),imputed=int(k in h),capture=h[k]['capture'] if k in h else '',publication_mt=b['mtdna'],
                            publication_Y=b['ydna'],reported_mt=a[38],terminal=a[34],automatic=a[35],manual=a[36],
                            **{t:r[t] for t in ('date','assay','build','snps1240k','damage','mt','x',
                                                'hapcon','warning','review','release','exclude')}))
    save(out/'people.tsv',records)
    ids = [r['id'] for r in records]
    refs = [r['id'] for r in prev if r['role']=='reference' and r['id'] not in (G,'I14848.AG')]
    check(len(refs)==24 and not set(refs)&set(IDS),'frequency group')
    sources.PEOPLE = tuple(ids)
    aliases = {r['direct']:r['person'] for r in read(f['replay']) if r['panel']=='medieval'}
    check(all(aliases[k]==r['capture'] for k,r in h.items()),'assay aliases')
    sources.IMPUTED = tuple(sorted(k for k in h if aliases[k]==k))
    print('Erfurt',len(ids),'network',len(panel),'imputed',len(h),'refs',len(refs))
    return {k:int(who[k]['idx']) for k in ids},refs,{k:aliases[k] for k in sorted(h)}


def prepare(out):
    f = files()
    out.mkdir()
    indices,refs,aliases = people(f,out)
    t = {k:read(f[k]) for k in ('partition','map','replay')}
    raw = sources.load_panel(f,t,indices)
    check(all(np.isin(x,(0,2,3)).all() for x in raw['direct'].values()),'single allele')
    sources.IMPUTED = tuple(aliases.values())
    d = sources.align(5,f['h5_5'],raw)
    ids = tuple(aliases)
    print('chromosome 5',len(d['keep']),int(d['keep'].sum()))
    np.savez(out/'family.npz',ids=ids,**{k:d[k] for k in ('bp','cm','keep','tv','part')},
             **{k:np.stack([d[k][p if k=='obs' else aliases[p]] for p in ids]) for k in ('dose','prob','hap','obs')},
             girl=d['obs'][D])
    all_ids = sources.PEOPLE
    np.savez(out/'data.npz',ids=all_ids,refs=refs,calls=np.stack([raw['direct'][p] for p in all_ids]),
             **{k:raw[k] for k in ('ch','cm','bp','tv','part','first','second')})


if __name__=='__main__':
    prepare(WORK/sys.argv[1])
