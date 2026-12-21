"""Compare the legacy and independent selections on one fixed historical trio."""
from tempfile import TemporaryDirectory
import sys
import numpy as np
from stage import WORK, REF, FULL, HALF, IDS, check, digest, read, save
from prepare import validate

sys.path.insert(0,str(REF))
from joint.markers import FIELDS, select, trio_scores
from joint.inference import Observations, scores
from joint.model import engine, fit, probabilities, emissions, transitions
from genetic_network.pedigrees.families import families

CANDIDATES = tuple(x for x in families() if x.name in (FULL,HALF))
TOL = .00001
MARGIN = 2.


def load(src,r):
    path = src/(r['panel']+'.npz')
    check(digest(path)==r['input_sha256'],'unspaced data')
    with np.load(path) as z:
        check(z['people'].tolist()==list(IDS) and z['assays'].tolist()==['1240k']*3 and
              z['release'].item()==digest(REF/'panel') and z['marker_stage'].item()=='unspaced','release')
        return {k:z[k] for k in (*FIELDS,'bp')}


def selections(data):
    m = select(data)
    return dict(all=m['all'],legacy=m['all'][data['tv'][m['all']]],revised=m['tv'])


def support(difference):
    return 'full' if difference>MARGIN else 'half' if difference < -MARGIN else 'both'


def observed(fn,data,r,details,comparisons):
    name = r['panel']
    idx = selections(data)['all']
    old = list(scores(fn,Observations(*(data[k][idx] for k in FIELDS)),families()))
    new,audit = trio_scores(fn,data,families())
    check(all(str(v)==r[k] for k,v in audit.items()),'marker indices')
    base = [t for t in old if t['markers']=='all']
    check(base==[t for t in new if t['markers']=='all'] and len(base)==210,'all-marker replay')
    for tag, rows in [('all',base),('legacy',[t for t in old if t['markers']=='tv']),
                      ('revised',[t for t in new if t['markers']=='tv'])]:
        for view in ('direct','arms','joint'):
            block = [t for t in rows if t['view']==view]
            values = {t['model']:t['log_ratio'] for t in block}
            check(len(values)==70 and 'NA' not in values.values(),'missing comparisons')
            delta = round(values[FULL]-values[HALF],7)
            if view=='arms':
                check(block[0]['ac']==0 and abs(delta)<=TOL,'disjoint control')
            key = dict(panel=name,map=tag,view=view)
            winners = [t['model'] for t in block if t['best']]
            comparisons.append(dict(**key, **{k:block[0][k] for k in ('sites','ab','bc','ac')},
                                    full=values[FULL],half=values[HALF],difference=delta,
                                    retained=support(delta),unrestricted=','.join(sorted(winners))))
            for t in block:
                details.append(dict(**key,**{k:t[k] for k in ('model','log_ratio','loss','best')}))
    print(name,[(r['map'],r['view'],r['difference'],r['unrestricted']) for r in comparisons
                if r['panel']==name and r['view']!='arms'],flush=True)


def contrasts(fn, data, indices, calls=None):
    c = data['chrom'][indices]
    q = transitions(c,data['cm'][indices])
    matrix = probabilities(data['ones'][indices],data['zeros'][indices])
    odds = emissions(matrix, data['calls'][indices] if calls is None else calls)
    v = fit(fn,odds,q,CANDIDATES)
    return round(v[FULL]-v[HALF],7)


def omissions(fn,data,summary):
    for tag,indices in selections(data).items():
        row, = [r for r in summary if r['panel']=='erfurt' and r['map']==tag and r['view']=='joint']
        for chrom in range(1,23):
            removed = data['chrom'][indices]==chrom
            kept = contrasts(fn,data,indices[~removed])
            single = contrasts(fn,data,indices[removed])
            check(abs(kept+single-row['difference'])<.000001,'chromosome reset')
            yield dict(map=tag,omitted=chrom,sites=int(removed.sum()),alone=single,
                       difference=kept,retained=support(kept))


def main(src,dest):
    validate()
    dest.mkdir()
    with TemporaryDirectory() as tmp:
        fn = engine(tmp)
        records, details = [], []
        for r in read(src/'maps.tsv'):
            d = load(src,r)
            observed(fn,d,r,details,records)
            if r['panel']=='erfurt':
                save(dest/'omissions.tsv',omissions(fn,d,records))
        save(dest/'scores.tsv',details)
        save(dest/'comparison.tsv',records)


if __name__=='__main__':
    main(*(WORK/x for x in sys.argv[1:]))
