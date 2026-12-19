"""Score frozen starts in an isolated workspace with read-only public caches."""
import argparse
from pathlib import Path
import numpy as np
from study import inputs, design, save
from data import genotypes
from search import trace, dense
from direct import compare


def main(cache):
    t,files = inputs(cache)
    starts,ids,prior = design(t)
    data = genotypes(t,files,ids)
    save('starts',[s.record() for s in starts])
    rng = np.random.default_rng(107193)
    audits, bitmaps, paths, flags, direct = [], [], [], [], []
    for s in starts:
        row, masks, evaluations = trace(data,s,ids,prior[s.seed])
        audits.append(row)
        bitmaps.append(masks)
        paths.extend(evaluations)
        if s.arm=='medieval':
            item, candidates = dense(data,s,ids,rng)
            flags.append(item)
            direct.extend(candidates)
    save('templates',audits)
    save('masks',bitmaps)
    save('paths',paths)
    save('dense_masks',flags)
    save('dense_candidates',direct)
    compare(data, starts, ids, paths)
    print(len(starts), 'starts.',len(paths),'queried candidates.',len(direct),'dense candidates.')
    print('Accepted paths',sum(r['accepted'] for r in paths),'recovered',
          sum(r['accepted'] for r in paths if r['recovery']))
    print('2nd round',sum(r['round']==2 for r in paths))


if __name__=='__main__':
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('cache',type=Path)
    main(ap.parse_args().cache)
