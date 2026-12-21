"""Predict paternal inheritance in markers withheld from the selection of bins."""
import sys

import numpy as np
from stage import WORK, read, save, digest, check
from prepare import classify, validate
from rotations import contrasts


def load(src):
    check(digest(src/'products.tsv')=='581ae52e096a2ea83b04e1a4e75ca2f7c8d1e518f49536b4eb9f29fc14f222ac'
          and digest(src/'people.tsv')=='796017d93e2ac92b8f28778be8b4c4fb6f306f9b1422a746bf7dd1ad43a4ac7e',
          'prepared files')
    for r in read(src/'products.tsv'):
        check(digest(src/r['file'])==r['sha256'],r['file'])
    with np.load(src/'observations.npz',allow_pickle=False) as f:
        return {k:f[k] for k in f.files}


def blocks(z,width,gp):
    groups,assigned = classify(z,gp)
    diff,rep = groups['different'],groups['repeat']
    direct = (z['direct_son']==z['son'])&(z['direct_mother']==z['mother'])
    tv = z['tv']
    masks = dict(train_n=diff&~tv,train_different=diff&~tv&assigned,
                 other_n=diff&tv,other_tv=diff&tv&assigned,
                 repeat_n=rep&tv,repeat_tv=rep&tv&assigned,
                 paired_direct=diff&assigned&direct,paired_direct_tv=diff&tv&assigned&direct,
                 new=assigned&groups['new'])
    for chrom in range(1,23):
        use = z['chrom']==chrom
        b = np.floor((z['cm'][use]-1)/width).astype(int)
        origin = int(b.min())
        b -= origin
        n = int(b.max()+1)
        sizes = {k:np.bincount(b[m[use]],minlength=n) for k,m in masks.items()}
        for j in range(n):
            yield dict(gp=gp,width=width,chrom=chrom,start_cm=1+width*(j+origin),
                       **{k:int(v[j]) for k,v in sizes.items()})


def main(src,dest):
    validate()
    z = load(src)
    dest.mkdir()
    details,summary = [],[]
    for width in (4,8):
        for gp in (.99,.999):
            rows = list(blocks(z,width,gp))
            details.extend(rows)
            flags = [r for r in rows if r['train_different']]
            rep = [r for r in flags if r['other_tv']]
            stats = dict(gp=gp,width=width,bins=len(rows),flagged=len(flags),replicated=len(rep),
                         chromosomes=len({r['chrom'] for r in rep}))
            for result in contrasts(rows):
                summary.append(dict(**stats,**result))
                print(stats['gp'],width,len(flags),len(rep),result)
    save(dest/'blocks.tsv',details)
    save(dest/'regions.tsv',summary)


if __name__=='__main__':
    main(*(WORK/x for x in sys.argv[1:]))
