"""Post-fit sensitivity to a recorded relative and attribution of the chromosome 12 score."""
import sys
import numpy as np
from stage import WORK, HERE, IDS, RESERVED, TRAIN, read, save, digest, check
from models import OBSERVED, NAMES, decide, contrasts
from prepare import validate, counts, arrays, subset
from fit import comparison, load, select, compare, relative, score_selected, sizes, audit
from controls import matched
from predict import FREEZE
from genetic_kinship.markers import eligible

ADDENDUM = 'ef74f1f3b12fef7d219d31b32194b3e748dc988f7c835b72a22241ad8b4e8496'


def influence(comp,d,maps,dest):
    rows = []
    for mode,i in maps.items():
        j = i[d['chrom'][i]==12]
        for hide in ((),(0,),(1,),(2,),(3,),(0,2)):
            x = d['calls'].copy()
            if hide:
                x[:,list(hide)] = 2
            s = score_selected(comp,d,x,j)
            rows.append(dict(markers=mode,hidden=','.join(OBSERVED[t] for t in hide) or 'none',
                             **sizes(dict(d,calls=x),j),**relative(s)))
    save(dest/'influence.tsv',rows)


def main(prep,first,dest):
    files = validate()
    check(digest(HERE/'SENSITIVITY.md')==ADDENDUM and digest(first/'choices.tsv')==FREEZE,'sensitivity plan')
    dest.mkdir()
    comp = comparison()
    influence(comp,*load(prep),dest)
    people = read(prep/'people.tsv')
    excluded = 'I14848.AG'
    group = {r['sample_id']:r['within_erfurt_family'] for r in read(files['groups'])}
    check(all('I14855' in group[v] for v in ('I14848','I14854')),'related references')
    ids = [r['id'] for r in people if r['role']=='reference' and r['id']!=excluded]
    check(len(ids)==25 and 'I14855.AG' in ids and 'I14854.AG' not in ids,'restricted references')
    q = {r['id']:r for r in read(files['quality']) if r['role']=='FOCAL_ERFURT'}
    raw,x = arrays(files,q,list(IDS)+ids+[excluded])
    panel = np.column_stack([x[k] for k in ids])
    rows = []
    for split,chrom in [('train',TRAIN),('reserved',RESERVED)]:
        d,_ = load(prep,split)
        ok = np.isin(raw['chrom'],chrom)
        full = counts(dict(raw,calls=np.column_stack([x[k] for k in IDS])),np.column_stack((panel,x[excluded])))
        i = ok & eligible(full['ones'],full['zeros'],full['calls'])
        check(all(np.array_equal(full[k][i],d[k]) for k in d),'replay before removing I14848')
        for key,cols in [('erfurt',list(range(len(ids)))),
                         ('capture',[j for j,k in enumerate(ids) if q[k]['assay']=='1240k'])]:
            if key=='capture' and split=='reserved':
                continue
            a = panel[i][:,cols]
            v = counts(d,a)
            keep = eligible(v['ones'],v['zeros'],v['calls'])
            v = subset(v,keep)
            maps = select(v)
            fits = compare(comp,v,maps)
            for mode,f in fits.items():
                check(set(f.chromosomes)<=set(chrom),'split')
                # The reserved scores are read only at the original frozen choices.
                s = f.scores()
                rows.append(dict(split=split,panel=key,peers=len(cols),markers=mode,
                                 eligible=len(v['cm']),**sizes(v,maps[mode]),
                                 indices_sha256=audit(v,maps)[mode+'_indices_sha256'],**relative(s)))
                if split=='train':
                    print(len(cols),mode,f.sites,contrasts(s),decide(s)['groups'])
            if key=='erfurt' and split=='train':
                matched(comp,v,people,ids,a[keep],dest,'sensitivity_')
    save(dest/'sensitivity.tsv',rows)


if __name__=='__main__':
    main(*(WORK/v for v in sys.argv[1:]))
