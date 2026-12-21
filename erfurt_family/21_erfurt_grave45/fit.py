"""Score the 19 chromosomes first. Freeze the winning history in each group for prediction."""
import sys
import numpy as np

from stage import WORK, TRAIN, digest, read, save, check
from models import HISTORIES, NAMES, OBSERVED, ORIGIN, GROUPS, decide, contrasts, best
from prepare import validate, subset
from genetic_kinship.experimental import Pedigree, Comparison
from genetic_kinship.markers import select, audit
from genetic_kinship.diagnostic import likelihoods


def comparison():
    comp = Comparison(OBSERVED,[Pedigree(r['model'],r['links']) for r in HISTORIES])
    check(comp.states==3956 and list(comp.names)==NAMES,'model set')
    return comp


def load(prep,split='train',panel='erfurt'):
    with np.load(prep/(split+'_'+panel+'.npz'),allow_pickle=False) as z:
        d = dict(z)
    maps = select(d)
    row, = [r for r in read(prep/'grids.tsv') if r['split']==split and r['panel']==panel]
    check(all(str(v)==row[k] for k,v in audit(d,maps).items()) and len(d['cm'])==int(row['eligible']),'maps')
    check(set(d['chrom'])<=set(TRAIN) if split=='train' else set(d['chrom']).isdisjoint(TRAIN),'split')
    return d,maps


def compare(comp,d,maps):
    fits,info = comp.fit(dict(d,people=OBSERVED,marker_stage='unspaced'))
    check(info==audit(d,maps),'selected maps')
    for mode,f in fits.items():
        check(f.status=='review_only' and f.sites==len(maps[mode]),'observations')
        dec = decide(f.scores())
        check(set(f.top)==set(dec['top'].split(',')) and
              set(f.retained)==set(dec['retained'].split(',')),'toolkit decision')
    return fits


def relative(s):
    return {k:round(float(s[k]-s[ORIGIN]),9) for k in NAMES}


def sizes(d,i):
    have = d['calls'][i]<2
    return dict(sites=len(i),all_four=int(have.all(axis=1).sum()),
                **{'with_'+k:int((have[:,3]&have[:,j]).sum()) for j,k in enumerate(OBSERVED[:3])})


def score_selected(comp,d,calls,idx):
    a = likelihoods(comp._forward,d,calls,idx,kernel=comp._kernel)
    return dict(zip(NAMES,a.sum(axis=1).tolist(),strict=True))


def main(prep,dest):
    validate()
    dest.mkdir()
    comp = comparison()
    frozen,actual,drop,masked = [],[],[],[]
    for panel in ('erfurt','capture'):
        d,maps = load(prep,panel=panel)
        fits = compare(comp,d,maps)
        for mode,f in fits.items():
            i = maps[mode]
            if panel=='erfurt':
                check(f.chromosomes==TRAIN,'training chromosomes')
            s = f.scores()
            key = dict(panel=panel,markers=mode)
            frozen.append(dict(**key,**decide(s),**{g:best(s,g) for g in GROUPS}))
            actual.append(dict(**key,chrom='total',**sizes(d,i),**relative(s)))
            print(panel,mode,f.sites,contrasts(s),decide(s)['groups'])
            for c in f.chromosomes:
                t = {k:v[c-1] for k,v in f.contributions.items()}
                actual.append(dict(**key,chrom=c,**sizes(d,i[d['chrom'][i]==c]),**relative(t)))
                sub = f.scores(omit=c)
                drop.append(dict(**key,omitted=c,**decide(sub),**contrasts(sub)))
            if panel=='erfurt':
                # Keep the spacing fixed. With the woman hidden, the one-sided
                # extensions have the same observable family as outside_full.
                for j,name in enumerate(OBSERVED):
                    x = d['calls'].copy()
                    x[:,j] = 2
                    t = score_selected(comp,d,x,i)
                    if name=='woman':
                        check(all(abs(t[m]-t[ORIGIN])<1.e-6 for m in NAMES[1:15]),'marginalization')
                    masked.append(dict(markers=mode,hidden=name,**relative(t)))
    save(dest/'training.tsv',actual)
    save(dest/'choices.tsv',frozen)
    save(dest/'omissions.tsv',drop)
    save(dest/'masked.tsv',masked)
    print('Choice digest',digest(dest/'choices.tsv'))


if __name__=='__main__':
    main(*(WORK/v for v in sys.argv[1:]))
