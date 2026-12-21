"""Matched comparisons using only other public Erfurt burials and training chromosomes."""
from hashlib import sha256
import sys
import numpy as np
from stage import WORK, TRAIN, IDS, check, save, read
from models import GROUPS, contrasts, decide
from prepare import validate, counts
from fit import comparison, load, select, compare, relative, sizes


def main(prep,dest):
    validate()
    dest.mkdir()
    comp = comparison()
    d,_ = load(prep)
    with np.load(prep/'peers.npz',allow_pickle=False) as z:
        ids,panel = z['ids'].tolist(),z['panel']
    people = read(prep/'people.tsv')
    check(ids==[r['id'] for r in people if r['role']=='reference'] and IDS[-1] not in ids,'control IDs')
    check(all(np.array_equal(counts(d,panel)[k],d[k]) for k in ('ones','zeros')),'counts')
    matched(comp,d,people,ids,panel,dest)


def matched(comp,d,people,ids,panel,dest,prefix=""):
    rows,pairs = [],[]
    for row in people:
        if row['control']!='1':
            continue
        person = row['id']
        j = ids.index(person)
        reduced = counts(d,np.delete(panel,j,axis=1))
        keep = (d['calls'][:,3]<2)&(panel[:,j]<2)
        key = dict(peer=person,subgroup=row['subgroup'])
        prev,duo = None,{}
        for name,values in [(IDS[-1],d['calls'][:,3]),(person,panel[:,j])]:
            x = d['calls'].copy()
            x[:,3] = np.where(keep,values,2)
            a = dict(reduced,calls=x)
            maps = select(a)
            if prev is not None:
                check(all(np.array_equal(prev[k],v) for k,v in maps.items()),'same map')
            prev = maps
            for mode,f in compare(comp,a,maps).items():
                check(f.chromosomes==TRAIN,'training only')
                i = maps[mode]
                s = f.scores()
                base = dict(**key,markers=mode,**sizes(a,i),indices_sha256=sha256(i.astype('<i8').tobytes()).hexdigest())
                rows.append(dict(**base,target=name,**relative(s)))
                duo[mode,name] = (contrasts(s),decide(s))
        for mode in maps:
            f,g = [duo[mode,name] for name in (IDS[-1],person)]
            pair = dict(**key,markers=mode,grave45_lead=f[1]['lead'],peer_lead=g[1]['lead'],
                        grave45_resolved=f[1]['resolved'],peer_resolved=g[1]['resolved'])
            for side in GROUPS[1:]:
                for label,result in [('grave45',f[0]),('peer',g[0])]:
                    pair[side+'_'+label] = round(result[side]-result['outside'],7)
                pair[side+'_delta'] = round(pair[side+'_grave45']-pair[side+'_peer'],7)
            pairs.append(pair)
        print(person,row['subgroup'],*[round(p[k+'_delta'],2) for p in pairs[-2:] for k in GROUPS[1:3]])
    save(dest/(prefix+'matched.tsv'),rows)
    save(dest/(prefix+'controls.tsv'),pairs)


if __name__=='__main__':
    main(*(WORK/v for v in sys.argv[1:]))
