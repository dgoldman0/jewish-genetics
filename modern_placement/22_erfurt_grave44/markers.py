"""Audit the three transposed 1240k rows and score only observed, oriented Y markers."""
import sys
from collections import defaultdict
from itertools import combinations
import numpy as np
from stage import WORK,OUT,MALES,check,digest,read,save
from branches import TIPS


def load(prep):
    with np.load(prep/'data.npz',allow_pickle=False) as z:
        return dict(z)


def main(prep,out):
    out.mkdir()
    d = load(prep)
    check(digest(OUT/'tree.tsv')=='839b4bc6ab5130b8f30159154d176736c4aaf432636d7940138ab2c778f10ddc','tree')
    parents = {r['node']:r['parent'] for r in read(OUT/'tree.tsv')}
    paths = {}
    for person,tip in zip(MALES,TIPS,strict=True):
        path = set()
        while tip:
            path.add(tip)
            tip = parents[tip]
        paths[person] = path
    samples = [r.split() for r in (WORK/'public.ind').read_text().splitlines()]
    check(len(samples)==23089 and (WORK/'a/header').read_bytes().split()[:3]==[b'TGENO',b'23089',b'1233013'],'header')
    raw = {}
    for person in MALES:
        x = np.fromfile(WORK/'a'/person,dtype='u1')
        raw[person] = ((x[:,None]>>np.array([6,4,2,0]))&3).astype('u1').ravel()[:1233013]
    # Compare every same-position nonmissing autosomal observation after allele harmonization.
    grid = d['ch'].astype('i8')*10**9+d['bp']
    ys = []
    autos = []
    with (WORK/'public.snp').open('rb') as f:
        for j,line in enumerate(f):
            name,c,_,pos,a,b = line.split()
            c,pos = int(c),int(pos)
            if 1<=c<=22:
                autos.append((c*10**9+pos,j,a,b))
            if c==24 and 2649521<=pos<=59034049:
                ys.append((pos,j,a.decode(),b.decode()))
    check(j+1==1233013 and len(ys)==len({x[0] for x in ys}),'SNP inventory')
    a = np.array(autos,dtype=[('key','i8'),('j','i4'),('a','S1'),('b','S1')])
    _,i,k = np.intersect1d(grid,a['key'],return_indices=True)
    normal = (d['first'][i]==a['a'][k])&(d['second'][i]==a['b'][k])
    reverse = (d['first'][i]==a['b'][k])&(d['second'][i]==a['a'][k])
    audits = []
    y = np.array([r[1] for r in ys])
    for p in MALES:
        row, = [i for i,r in enumerate(samples) if r[:2]==[p,'M']]
        x = raw[p][a['j'][k]]
        v = d['calls'][d['ids'].tolist().index(p),i]
        ok = (normal^reverse)&(v<3)&(x<3)
        bad = ok&(v!=np.where(reverse,2-x,x))
        b = raw[p][y]
        print(p,int(ok.sum()),int(bad.sum()),len(b),np.bincount(b))
        check(ok.sum()>300000 and not bad.any(),'autosomal alignment')
        start = 48+row*308254
        audits.append(dict(id=p,tip=TIPS[MALES.index(p)],row_index=row,start_byte=start,end_byte=start+308253,
                           autosomal_joint=int(ok.sum()),autosomal_conflicts=int(bad.sum()),y_sites=len(b),
                           y_called=int(np.isin(b,[0,2]).sum()),y_mixed=int((b==1).sum()),y_missing=int((b==3).sum())))
    save(out/'range_audit.tsv',audits)
    # Exclude ambiguous positions even when only one of the conflicting names is on the path.
    reference = defaultdict(lambda: defaultdict(set))
    target = {r[0] for r in ys}
    with (WORK/'new_positions.txt').open() as f:
        for line in f:
            chrom,name,branch,bp,change,anc,der = line.rstrip().split('\t')
            pos = int(bp)
            if pos in target:
                reference[pos][branch,anc,der,change].add(name)
    evidence,pairs = [],[]
    for pos,j,a,b in ys:
        if len(reference[pos])!=1:
            continue
        ((branch,anc,der,change),names), = reference[pos].items()
        if (branch not in parents or {a,b}!={anc,der} or anc==der or change!=anc+'->'+der
                or not {a,b}<=set('ACGT')):
            continue
        states = {p:{2:a,0:b,1:'mixed',3:'missing'}[raw[p][j]] for p in MALES}
        tv = int(''.join(sorted([a,b])) not in ('AG','CT'))
        evidence.append(dict(bp37=pos,branch=branch,markers=','.join(sorted(names)),ancestral=anc,
                             derived=der,tv=tv,**states))
    save(out/'y_sites.tsv',evidence)
    summaries = []
    for p in MALES:
        for node in parents:
            rows = [r for r in evidence if r['branch']==node]
            for tag in ('all','tv'):
                use = [r for r in rows if tag=='all' or r['tv']]
                summaries.append(dict(id=p,branch=node,on_path=int(node in paths[p]),markers=tag,
                                      sites=len(use),derived=sum(r[p]==r['derived'] for r in use),
                                      ancestral=sum(r[p]==r['ancestral'] for r in use),
                                      missing=sum(r[p] in ('mixed','missing') for r in use)))
    save(out/'y_branches.tsv',summaries)
    for x,z in combinations(MALES,2):
        for tag in ('all','tv'):
            sites = [j for _,j,a,b in ys if (tag=='all' or ''.join(sorted((a,b))) not in ('AG','CT'))
                     and a!=b and {a,b}<=set('ACGT')]
            u,v = raw[x][sites],raw[z][sites]
            keep = np.isin(u,[0,2])&np.isin(v,[0,2])
            support = []
            for p,q in ((x,z),(z,x)):
                rows = [r for r in evidence if r['branch'] in paths[p]-paths[q] and
                        r[p]==r['derived'] and r[q]==r['ancestral'] and (tag=='all' or r['tv'])]
                support.append(len(rows))
            pairs.append(dict(a=x,b=z,markers=tag,joint=int(keep.sum()),discordant=int((keep&(u!=v)).sum()),
                              a_specific=support[0],b_specific=support[1],path_differences=sum(support)))
            print(x,z,tag,pairs[-1]['joint'],pairs[-1]['discordant'],support)
    save(out/'y_pairs.tsv',pairs)


if __name__=='__main__':
    main(*(WORK/x for x in sys.argv[1:]))
