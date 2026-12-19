"""Direct allele comparisons outside the modern grid for eligible later candidates."""
import numpy as np

from study import save


def compare(data, starts, ids, paths):
    masks = data['mask'] & (data['freq']>=.10) & (data['freq']<=.90)
    masks[data['common']] = False
    q = data['quality']
    by_id = {s.seed:s for s in starts}
    dense = [s for s in starts if s.arm=='medieval']
    results = []
    for path in paths:
        s = by_id[path['seed']]
        j = ids.index(path['target'])-325
        if j<31 or not path['accepted']:
            continue
        people = [k for k in (*s.members,path['parent']) if k in ids[325:356]]
        if not people:
            continue
        overlap = any(x.chrom==s.chrom and x.left<=s.right and x.right>=s.left for x in dense)
        r = q[j]
        controls = [i for i,a in enumerate(q) if i>=31 and i!=j and a['assay']==r['assay']
                    and (int(a['snps1240k'])>=200000)==(int(r['snps1240k'])>=200000)]
        offset = s.chrom*10**9
        lo,hi = np.searchsorted(data['keys'], [offset+s.left,offset+s.right+1])
        ix = np.flatnonzero(masks[lo:hi])+lo
        g = data['raw'][:,ix]
        medieval = g[[ids.index(k)-325 for k in people]]
        n = (medieval<3).sum(0)
        x = np.where(medieval<3,medieval*.5,0.).sum(0)/np.maximum(1,n)
        pair = (n>0) & (g[j]<3)
        values = (x-data['freq'][ix]) * (g[j]*.5-g[controls]*.5)
        site = np.array([q[i]['site']==r['site'] for i in controls],bool)
        for scope, subset in [('class',np.ones(len(site),bool)),('site',site)]:
            for label, use, minimum in [('all',pair,100),('tv',pair & data['tv'][ix],30)]:
                matched = (g[controls]<3) & use
                size = matched.sum(1)
                keep = subset & (size>=minimum)
                delta = (values*matched).sum(1)[keep]/size[keep]
                wins = int((delta>0).sum())
                results.append(dict(seed=s.seed,target=r['id'],medieval=','.join(people),
                                    round=path['round'],dense_overlap=int(overlap),
                                    scope=scope,markers=label,pair_sites=use.sum(),
                                    pool=subset.sum(),usable=len(delta),wins=wins,
                                    ties=(delta==0).sum(),median_difference=(
                                        round(float(np.median(delta)),7) if len(delta) else 'NA'),
                                    reaches_95pct=int(wins>=.95*len(delta)) if len(delta)>=20 else 'NA'))
    save('direct',results)
