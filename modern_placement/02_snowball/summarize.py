"""Rebuild all aggregate results using the compact ledgers alone."""
from collections import Counter, defaultdict
import numpy as np

from study import OUT, design, inputs, read, require, save

SERIES = ('modern','medieval','later')


def unpack(rows, key, n=684):
    arr = np.array([np.frombuffer(bytes.fromhex(x[key]),'u1') for x in rows])
    bits = np.unpackbits(arr,axis=1,bitorder='little').astype(bool)
    require(arr.shape[1]==(n+7)//8 and not bits[:,n:].any(), key)
    return bits[:,:n]


def population(t, ids):
    quality = {r['id']:r for r in read(OUT / 'quality.tsv')}
    rows = []
    for i,k in enumerate(ids):
        r = quality.get(k, {})
        label = r['assay'] if r else t['people'][i]['group']
        block = label
        if i>=356:
            block += '_high' if int(r['snps1240k'])>=200000 else '_low'
        rows.append(dict(id=k, series=r.get('series','modern'), label=label, block=block,
                         country=r.get('country','NA'), full_date=r.get('full_date','NA'),
                         review=r.get('review','NA')))
    return rows


def shuffle(series, pop, e, d, h, rng):
    """Skip ineligible targets within each cycle, preserving a permutation."""
    n = len(pop)
    blocks = defaultdict(list)
    for i,r in enumerate(pop):
        if series==r['series']:
            blocks[r['block']].append(i)
    pool = np.array([x['series']==series for x in pop])
    starts, targets = np.nonzero(e & d & pool)
    maps = np.tile(np.arange(n,dtype=int),(999,1))
    for k in sorted(blocks):
        ix = np.array(blocks[k])
        maps[:,ix] = [rng.permutation(ix) for _ in range(len(maps))]
    dest = maps[:,targets]
    for _ in range(max(map(len,blocks.values()))):
        trial, edge = np.nonzero(~e[starts,dest])
        if not len(trial):
            break
        dest[trial,edge] = maps[trial,dest[trial,edge]]
    require(e[starts,dest].all(), 'Eligible permutation')
    counts = h[starts,dest].sum(axis=1)
    obs = int(h[starts,targets].sum())
    tail = int((counts>=obs).sum())
    p = (tail+1)/1000
    return (dict(series=series,people=int(pool.sum()),blocks=len(blocks),
                 discovery=len(targets),observed=obs,mean=round(float(counts.mean()),3),
                 n_shuffles=len(counts),at_least=tail,upper_tail=p,passes=int(p<=.05/3)),
            [dict(series=series,hits=k,trials=v) for k,v in sorted(Counter(counts).items())])


def permutations(pop, masks, dense, starts):
    e,d,h = (unpack(masks,k) for k in ('eligible','discovery','check'))
    rng = np.random.default_rng(53475)
    results = [shuffle(s,pop,e,d,h,rng) for s in SERIES]
    save('permutations',[r[0] for r in results])
    save('null_counts',[item for r in results for item in r[1]])
    # Post-registration descriptions, with no additional confirmatory tests.
    keep = np.array([s.arm!='modern' for s in starts])[:,None]
    control = np.array([r['label'].startswith('CTRL_') for r in pop])
    subset = []
    for name,pick in [('all',keep),('Jewish panels',keep & ~control),('Comparisons',keep & control)]:
        row,_ = shuffle('modern',pop,e,d & pick,h,np.random.default_rng(53475))
        subset.append(dict(subset=name, discovery=row['discovery'], observed=row['observed'],
                           shuffled_mean=row['mean']))
    save('medieval_starts',subset)
    d,h = (unpack(dense,k,328) for k in ('discovery','check'))
    result, _ = shuffle('later',pop[356:],np.ones_like(d),d,h,np.random.default_rng(53475))
    result.pop('passes')
    save('dense_shuffle',[result])


def counts(starts, pop, masks, paths):
    arms = np.array([s.arm for s in starts])
    series = np.array([r['series'] for r in pop])
    group = np.array([r['label'] for r in pop])
    e,o,u,d,v = (unpack(masks,k) for k in ('eligible','original','possible','discovery','validated'))
    parent = np.zeros_like(v)
    accepted = np.zeros_like(v)
    who = {r['id']:i for i,r in enumerate(pop)}
    number = {s.seed:i for i,s in enumerate(starts)}
    for r in paths:
        if r['round']=='2':
            ij = number[r['seed']],who[r['target']]
            parent[ij] = True
            accepted[ij] = r['accepted']=='1'

    def item(label, target, people, arm='all'):
        pick = people[None,:] & ((arms==arm) | (arm=='all'))[:,None]
        def n(a):
            return int((pick & a).sum())
        return dict(arm=arm,series=target,subset=label,people=people.sum(),searched=n(o),testable=n(o&u),
                    prior_pass=n(v&~e),eligible=n(e),testable_additional=n(e&u),discovery=n(e&d),
                    first=n(e&v),second_proposed=n(e&parent),second=n(e&accepted),
                    prior_second=n(accepted&~e))
    totals = []
    groups = []
    for z in SERIES:
        people = series==z
        totals.extend(item('all',z,people,arm) for arm in ('all','medieval','modern','joint'))
        for label in sorted(set(group[people])):
            groups.append(item(label,z,people & (group==label)))
        if z=='modern':
            control = np.array([k.startswith('CTRL_') for k in group])
            groups.extend([item('Jewish panels',z,people&~control),item('Comparisons',z,control)])
        if z=='later':
            for country in sorted(set(p['country'] for p in pop if p['series']==z)):
                groups.append(item(country,z,np.array([p['country']==country for p in pop]) & people))
    save('summary',totals)
    save('subgroups',groups)


def merge(rows):
    """Tag all overlapping intervals within recipient and chromosome."""
    ends = {}
    labels = {}
    for r in sorted(rows, key=lambda x:(x['target'],x['chrom'],x['start_bp'])):
        k = (r['target'],r['chrom'])
        if r['start_bp']>ends.get(k,0):
            labels[k] = f"{k[0]}/{k[1]}/{r['start_bp']}"
        ends[k] = max(ends.get(k,0),r['end_bp'])
        r['merged'] = labels[k]
    return rows


def describe(starts,pop,paths,dense,extra,t):
    from context import archive, old_comparisons
    annotations = archive(t,extra)
    seats = {r['id']:r for r in pop}
    pos = {s.seed:s for s in starts}
    rows = []
    for r in paths:
        if r['accepted']=='1' and r['prior']=='0':
            s = pos[r['seed']]
            b = seats[r['target']]
            rows.append(dict(**s.record(),partner_panels=','.join(seats[k]['label'] for k in s.members),
                             target=r['target'],round=r['round'],parent=r['parent'],
                             **{k:v for k,v in b.items() if k!='id'},archive=annotations(s,r['target'])))
    save('additions',merge(rows))
    old_comparisons(rows,extra)
    d,u,h,sim = (unpack(dense,k,328) for k in ('discovery','possible','check','simulated'))
    accepted = d & h
    people = pop[356:]
    rows = []
    for i,j in zip(*np.nonzero(accepted)):
        r = people[j]
        s = pos[dense[i]['seed']]
        rows.append(dict(**s.record(), target=r['id'],**{k:v for k,v in r.items() if k!='id'}))
    save('dense_hits',merge(rows))
    sums = []
    for col in ('all','label','country'):
        values = [p.get(col,'total') for p in people]
        for cat in sorted(set(values)):
            keep = np.array(values)==cat
            sums.append(dict(by=col,subset=cat,people=keep.sum(),opportunities=keep.sum()*len(dense),
                             possible=u[:,keep].sum(),discovery=d[:,keep].sum(),
                             accepted=accepted[:,keep].sum(),simulated=sim[:,keep].sum()))
    save('dense_summary',sums)


def main():
    from context import context, maternal
    t,_ = inputs()
    starts,ids,_ = design(t)
    pop = population(t,ids)
    save('population',pop)
    paths,masks,dense = [read(OUT/(name+'.tsv')) for name in ('paths','masks','dense_masks')]
    permutations(pop,masks,dense,starts)
    counts(starts,pop,masks,paths)
    extra = context()
    describe(starts,pop,paths,dense,extra,t)
    maternal(t,ids,extra)


if __name__=='__main__':
    main()
