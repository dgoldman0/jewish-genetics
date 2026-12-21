"""Evaluate fixed histories on the three reserved chromosomes and the four original windows."""
import sys
import numpy as np
from stage import WORK, REF, IDS, RESERVED, read, save, digest, check
from models import GROUPS, NAMES
from prepare import validate
from fit import comparison, load, compare, score_selected, sizes, relative

FREEZE = 'fde35e307c7b676e74c62842e0b5752941f4233cc4d3ce86f802d8cf7487b7fd'


def windows():
    result = {}
    for r in read(REF/'windows'):
        if r['id']==IDS[-1]:
            name = r['source']
            x = tuple(int(r[k]) for k in ('chrom','start_bp','end_bp'))
            check(result.setdefault(name,x)==x,name)
    check(sorted(result)==['W0006','W0007','W0200','old_365'],'original windows')
    return result


def main(prep,first,dest):
    validate()
    check(digest(first/'choices.tsv')==FREEZE,'frozen choices')
    choices = {r['markers']:r for r in read(first/'choices.tsv') if r['panel']=='erfurt'}
    dest.mkdir()
    comp = comparison()
    d,maps = load(prep,'reserved')
    fits = compare(comp,d,maps)
    rows,results = [],[]
    for mode,f in fits.items():
        check(f.chromosomes==RESERVED,'reserved maps')
        i = maps[mode]
        def record(region,chrom,idx,s,start='NA',end='NA'):
            scores = relative(s)
            key = dict(markers=mode,region=region,chrom=chrom,start_bp=start,end_bp=end,**sizes(d,idx))
            rows.append(dict(**key,**scores))
            choice = choices[mode]
            summary = {k:scores[choice[k]] for k in ('lead',*GROUPS)}
            results.append(dict(**key,**summary))
            print(mode,region,len(idx),*[round(v,4) for v in summary.values()])
        record('combined',','.join(map(str,RESERVED)),i,f.scores())
        for c in RESERVED:
            record('chr'+str(c),c,i[d['chrom'][i]==c],{m:f.contributions[m][c-1] for m in NAMES})
        for name,(c,start,end) in sorted(windows().items()):
            idx = i[(d['chrom'][i]==c)&(d['bp'][i]>=start)&(d['bp'][i]<=end)]
            check(len(idx)>0,name)
            record(name,c,idx,score_selected(comp,d,d['calls'],idx),start,end)
    save(dest/'reserved.tsv',rows)
    save(dest/'predictions.tsv',results)


if __name__=='__main__':
    main(*(WORK/v for v in sys.argv[1:]))
