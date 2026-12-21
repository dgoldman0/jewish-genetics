"""Check the public inputs and reconstruct maternal exclusions in the Erfurt family."""
import csv
import os
from pathlib import Path
import sys

import numpy as np
from stage import (HERE, OUT, WORK, REF, PLAN, SON, MOM, GIRL, TYPES, TARGETS, SIX,
                   digest, check, read, save)

PUB = Path.home()/'jewish-genetics'
MANIFEST = '4fa2d216b7633104933955ca8f2417cc23ec6bf8b1315a4c1487776bf7bbe8ea'


def validate():
    check(PUB in HERE.parents and os.getpriority(os.PRIO_PROCESS,0)>=15 and
          os.environ.get('OPENBLAS_NUM_THREADS')=='1','workstation')
    check(digest(HERE/'DESIGN.md')==PLAN and digest(OUT/'inputs.tsv')==MANIFEST,'design')
    files = {}
    for r in read(OUT/'inputs.tsv'):
        key, name = r['key'], r['source']
        path = REF/key
        if key=='annotation':
            path = PUB.parent/'adna-cross-site-kinship/02_pacific/work'/name
        elif key=='snp':
            path = PUB/'shared_public'/name
        elif key=='matrix' or key.startswith('h5_'):
            path = PUB/name
        elif key=='reserved':
            path = PUB/'placement_replay.BrNbnCHA'/name
        elif key.startswith('A_'):
            path = PUB/'erfurt_transmissions.QGv1dSnC/work/report_one'/name
        elif key=='archived6':
            path = PUB/'erfurt_phase.7d4e7f3/work/pre3'/name
        check(path.stat().st_size==int(r['size_bytes']) and digest(path)==r['sha256'],key)
        files[key] = path
    return files


def people(files,dest):
    q = {r['id']:r for r in read(REF/'quality') if r['role']=='FOCAL_ERFURT'}
    h = {r['id']:r for r in read(REF/'historical') if r['id'] in q}
    archived = {r['sample']:r for r in read(REF/'burials')}
    labels = {r['sample_id']:r for r in read(REF/'archaeology')}
    gp = {r['sample_id']:float(r['frac_gp99']) for r in read(REF/'imputation')}
    subjects = [SON,MOM,GIRL]
    targets = [k for k in sorted(h) if h[k]['capture']==k and k not in subjects]
    check(len(targets)==15 and set(TARGETS.values()).union(SIX)<=set(targets),'target set')
    samples = subjects+targets
    with files['annotation'].open(encoding='utf-8-sig',errors='replace') as f:
        ann = {r[0].strip():[x.strip() for x in r] for r in csv.reader(f,delimiter='\t')
               if r and r[0].strip() in samples}
    records = []
    for name in samples:
        a, r, s = ann[name], q[name], h[name]
        meta = labels[s['master']]
        check(s['master']==a[2]==name.split('.')[0] and a[12]==s['date']==r['full_date'] and
              a[21]==r['assay']==s['assay']==('1240k,Twist1.4M' if name.endswith('.TW') else '1240k')
              and a[47].lower()==s['release'].lower()==r['release'].lower()=='pass' and
              r['build']==s['build']=='GRCh37' and r['exclude']==s['exclude']=='none',name)
        keys = ('mt','damage','x','hapcon','warning')
        check([a[j] for j in (39,40,42,43,48)]==[r[k] for k in keys]==[s[k] for k in keys],name)
        if name in subjects:
            b = archived[name]
            check(b['grave']==meta['grave'].split()[0] and b['date']==s['date'] and
                  b['age']==meta['estimated_age'] and b['family']==meta['within_erfurt_family'],name)
        if name!=GIRL:
            check(s['capture']==name and gp[name]>=.65 and abs(gp[name]-float(s['gp99']))<.0001,name)
        role = (('son','mother','daughter')[subjects.index(name)] if name in subjects else 'target')
        records.append(dict(role=role,grave=meta['grave'],age=meta['estimated_age'],**s))
    check(len(set(r['master'] for r in records))==18,'distinct people')
    save(dest/'people.tsv',records)
    return targets,{k:int(q[k]['idx']) for k in samples}


def reproduce(d,files,sister):
    c = d['c']
    product = files[f'A_{c:02}.npy']
    z = np.load(product,allow_pickle=False)
    a,b = d['dose'][SON],d['dose'][MOM]
    keep = d['keep']&(d['prob'][SON]>=.99)&(d['prob'][MOM]>=.99)
    state = np.select([abs(a-b)==2,(a==1)&(b==1),a==1],[0,1,3],default=2)
    mother = np.where(state<2,-1,np.where(a==1,b//2,a//2))
    father = np.where(state<2,-1,a-mother)
    values = dict(chrom=np.full(len(a),c),bp37=d['bp'],cm=d['cm'],ref=d['ref'],alt=d['alt'],tv=d['tv'],
                  child_dose=a,sampled_dose=b,child_gp=d['prob'][SON],sampled_gp=d['prob'][MOM],
                  child_observed=d['obs'][SON]<3,sampled_observed=d['obs'][MOM]<3,
                  state=state,mother=mother,father=father)
    check(set(values)==set(z.dtype.names),'product fields')
    for key,array in values.items():
        check(np.array_equal(array[keep],z[key]),(key,c))
    girl = d['obs'][GIRL]
    check(np.isin(girl,[0,2,3]).all(),'single allele')
    for r in sister:
        if int(r['chrom'])!=c:
            continue
        use = keep&(girl<3)
        if r['sites']=='tv':
            use &= d['tv']
        if r['span']=='target':
            use &= (d['bp']>=93627639)&(d['bp']<=110701645)
        diff = use&(state==3)
        eq = use&(state==2)&(b!=1)
        expected = (diff.sum(),(diff&(girl!=b)).sum(),eq.sum(),(eq&(girl!=b)).sum())
        check(expected==tuple(map(int,list(r.values())[3:])),('sister counts',r))
    return dict(chrom=c,common=len(a),aligned=int(d['keep'].sum()),girl=int(((girl<3)&d['keep']).sum()),
                archived=len(z),resolved=int((z['state']>=2).sum()),product_sha256=digest(product))


def assemble(d,targets):
    # Retain both positive and uninformative daughter observations for denominators.
    c, bp = d['c'],d['bp']
    usable = np.ones(len(bp),bool)
    if c==6:
        usable &= (bp<25000000)|(bp>35000000)
    if c==8:
        usable &= (bp<7000000)|(bp>13000000)
    keep = d['keep']&(d['obs'][GIRL]<3)&(d['prob'][MOM]>=.99)&(d['dose'][MOM]!=1)
    def stack(k):
        return np.column_stack([d[k][p] for p in targets])
    out = dict(chrom=np.full(len(bp),c,'i1'),usable=usable,son=d['dose'][SON],mother=d['dose'][MOM],
               daughter=d['obs'][GIRL],son_gp=d['prob'][SON],mother_gp=d['prob'][MOM],
               direct_son=d['obs'][SON],direct_mother=d['obs'][MOM],observed=stack('obs'),
               imputed=np.where(stack('prob')>=.99,stack('dose'),3))
    for k in ('bp','cm','ref','alt','tv','part'):
        out[k] = d[k]
    # Remove h5py string metadata before saving one-byte allele codes.
    for k in ('ref','alt'):
        clean = np.empty(len(bp),dtype='S1')
        clean[:] = out[k]
        check(np.array_equal(clean[keep],out[k][keep]),'allele storage')
        out[k] = clean
    return {k:v[keep] for k,v in out.items()}


def classify(z,floor=.99,masked=True):
    # The new-position category always requires absence from the original 0.99 map.
    m,s = z['mother'],z['son']
    ok = (z['mother_gp']>=floor) & (z['usable'] if masked else True)
    high = ok & (z['son_gp']>=floor)
    groups = dict(repeat=high&(s==1),different=high&(s==m),new=ok&(z['son_gp']<.99),
                  conflict=high&(abs(s-m)==2))
    assigned = z['daughter']!=m
    check((sum(groups.values())<=1).all(),'overlapping classes')
    if floor==.99:
        check(np.array_equal(sum(groups.values()),ok.astype(int)),'missing classes')
    return groups,assigned


def tally(z):
    for floor,masked in ((.99,False),(.99,True),(.999,True)):
        groups,assigned = classify(z,floor,masked)
        for tag,subset in [('all',True),('tv',z['tv'])]:
            for kind,mask in groups.items():
                use = mask&subset
                yes = use&assigned
                maternal = z['direct_mother']<3
                mom_ok = z['direct_mother']==z['mother']
                son_seen = (z['direct_son']<3)&(kind in ('different','conflict'))
                son_ok = (z['direct_son']==z['son'])&son_seen
                yield dict(gp=floor,mask=int(masked),markers=tag,kind=kind,eligible=int(use.sum()),
                           matched_mother=int((use&~assigned).sum()),assigned=int(yes.sum()),
                           mother_seen=int((yes&maternal).sum()),mother_conflict=int((yes&maternal&~mom_ok).sum()),
                           son_hom_seen=int((yes&son_seen).sum()),son_conflict=int((yes&son_seen&~son_ok).sum()),
                           both_hom_supported=int((yes&mom_ok&son_ok).sum()),
                           mother_supported=int((yes&mom_ok).sum()))


def main(dest):
    files = validate()
    dest.mkdir()
    targets,indices = people(files,dest)
    sys.path.insert(0,str(REF))
    import sources as old
    old.PEOPLE = (SON,MOM,GIRL,*targets)
    old.IMPUTED = (SON,MOM,*targets)
    tables = {k:read(files[k]) for k in ('partition','replay','map')}
    x = old.load_panel(files,tables,indices)
    sister = read(REF/'sister')
    check(len(sister)==46,'prior sister checks')
    records,blocks = [],[]
    for c in range(1,23):
        d = old.align(c,files['h5_'+str(c)],x)
        records.append(reproduce(d,files,sister))
        blocks.append(assemble(d,targets))
    save(dest/'alignment.tsv',records)
    z = {k:np.concatenate([b[k] for b in blocks]) for k in blocks[0]}
    summary = list(tally(z))
    save(dest/'transmissions.tsv',summary)
    groups,assigned = classify(z)
    keys = z['chrom'].astype('i8')*10**9+z['bp']
    allkeys = x['ch'].astype('i8')*10**9+x['bp']
    loc = np.searchsorted(allkeys,keys)
    check(np.array_equal(allkeys[loc],keys),'addresses')
    z['loc'] = loc
    for r in read(REF/'windows'):
        i,j = int(r['left']),int(r['right'])-1
        check(x['ch'][i]==x['ch'][j]==int(r['chrom']) and
              x['bp'][i]==int(r['start_bp']) and x['bp'][j]==int(r['end_bp']),r['window'])
    reserved = (x['direct'][GIRL]<3)&(x['part']>0)
    eligible = assigned & (groups['repeat']|groups['different']|groups['new'])
    omitted = np.zeros(len(allkeys),bool)
    omitted[loc[eligible]] = True
    data = dict(key=allkeys,part=x['part'],tv=x['tv'],omit=omitted,
                direct=np.stack([x['direct'][p] for p in (GIRL,*targets)],axis=1))
    np.savez(dest/'checks.npz',**{k:v[reserved] for k,v in data.items()})
    np.savez(dest/'observations.npz',**z)
    exports = []
    for name in ['checks.npz','observations.npz']:
        exports.append(dict(file=name,rows=int(reserved.sum()) if name=='checks.npz' else len(keys),
                            sha256=digest(dest/name)))
    kind = np.select([groups[k] for k in TYPES[:3]],TYPES[:3],default='held')
    for c in range(1,23):
        use = (z['chrom']==c)&eligible
        a = np.rec.fromarrays([z['bp'][use],z['cm'][use],z['ref'][use],z['alt'][use],z['tv'][use],
                               z['daughter'][use]//2,kind[use],z['mother_gp'][use],z['son_gp'][use]],
                              names='bp37,cm,ref,alt,tv,allele_alt,class_name,mother_gp,son_gp')
        p = dest/f'daughter_{c:02}.npy'
        np.save(p,a,allow_pickle=False)
        check(np.array_equal(np.load(p,allow_pickle=False),a),'transmission file')
        exports.append(dict(file=p.name,rows=len(a),sha256=digest(p)))
    save(dest/'products.tsv',exports)
    for r in summary:
        if r['mask'] and r['gp']==.99:
            print(r['markers'],r['kind'],r['eligible'],r['assigned'],r['both_hom_supported'])


if __name__=='__main__':
    main(WORK/sys.argv[1])
