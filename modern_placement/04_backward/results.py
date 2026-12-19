"""Repeat the historical comparisons from compact membership masks."""
from collections import Counter,defaultdict
import sys
import numpy as np
from common import N,PERIOD,table,save,require,sources
from history import eligible,stratum,lock
from historical_screen import decode


def arrays():
    rows = table('masks')
    n = len(eligible())
    require([r['seed'] for r in rows]==[r['seed'] for r in table('seeds')],'Mask order')
    out = tuple(np.stack([decode(r[k+'_mask'],n) for r in rows]) for k in ('possible','left','right'))
    require(not ((out[1]&out[2])&~out[0]).any(),'Pass without coverage')
    for m,k in zip((*out,out[1]&out[2]),('enough','left','right','both')):
        require(np.array_equal(m.sum(1),[int(r[k]) for r in rows]),k)
    return out


def shuffle(people,group,seed=1190):
    rng = np.random.default_rng(seed)
    sets = defaultdict(list)
    for i,r in enumerate(people):
        sets[group(r)].append(i)
    p = np.empty((len(people),999),'i4')
    size = np.zeros(len(people),int)
    for key,ix in sorted(sets.items()):
        size[ix]=len(ix)
        p[ix]=rng.permuted(np.broadcast_to(np.array(ix)[:,None],(len(ix),999)),axis=0)
    return p,size


def combined(ii,jj,seeds):
    # Merge overlapping windows across all starting pairs, per historical recipient.
    spans = defaultdict(list)
    for i,j in zip(ii,jj):
        s = seeds[i]
        spans[j,s['chrom']].append((int(s['start_bp']),int(s['end_bp'])))
    total=0
    for intervals in spans.values():
        end=-1
        for l,h in sorted(intervals):
            total+=int(l>end)
            end=max(end,h)
    return total


def tests(masks,people,seeds,group=stratum):
    possible,d,h = masks
    n,k = d.shape
    p,sizes = shuffle(people,group)
    movable = sizes>=5
    # Compute the per-start null counts by period. The same donor order is used everywhere.
    trials = np.zeros((len(PERIOD),n,999),'i4')
    period = np.array([PERIOD.index(r['period']) for r in people])
    i,j = np.nonzero(d & movable)
    index = period[j]*n+i
    order = np.argsort(index,kind='stable')
    first = np.r_[0,1+np.flatnonzero(np.diff(index[order]))]
    i,j = i[order],j[order]
    for offset in range(0,999,64):
        part = slice(offset,offset+64)
        scores = h[i[:,None],p[j,part]]
        trials[period[j[first]],i[first],part] = np.add.reduceat(scores,first,axis=0,dtype='i4')
    results,distribution = [],[]
    periods = np.arange(4)
    def row(kind,label,x,bands=periods):
        ix = np.isin(period,bands)&movable
        u = np.ix_(x,ix)
        mask = (d[u]&h[u])
        a,b = np.nonzero(mask)
        a,b = np.flatnonzero(x)[a],np.flatnonzero(ix)[b]
        null = trials[bands][:,x].sum((0,1))
        results.append(dict(kind=kind,label=label,starts=x.sum(),people=ix.sum(),testable=possible[u].sum(),
             discovery=d[u].sum(),matches=len(a),recipients=len(np.unique(b)),merged=combined(a,b,seeds),
             mean=round(float(null.mean()),4),ge=int((null>=len(a)).sum()),p=(1+int((null>=len(a)).sum()))/1000))
        if kind=='primary':
            distribution.extend(dict(count=c,draws=s) for c,s in sorted(Counter(null).items()))
    allrows = np.ones(n,bool)
    row('primary','all',allrows)
    for a,label in enumerate(PERIOD):
        row('period',label,allrows,[a])
    for key in ('grid','stratum','chrom'):
        v = np.array([r[key] for r in seeds])
        for tag in sorted(set(v)):
            row(key if key!='chrom' else 'omit_chromosome',tag,v==tag if key!='chrom' else v!=tag)
    row('prior','outside',np.array([int(x['prior_spans'])==0 for x in seeds]))
    return results,distribution,sizes


def summaries(masks,people,seeds,sizes):
    possible,d,h = masks
    joint = d&h
    irows = {r['seed']:i for i,r in enumerate(seeds)}
    jrows = {r['id']:j for j,r in enumerate(people)}
    hits = table('hits')
    priority = np.zeros_like(d)
    for r in hits:
        i,j = irows[r['seed']],jrows[r['id']]
        require(joint[i,j],r['seed'])
        priority[i,j]=r['priority']==r['balanced']=='1'
    require(len({(r['seed'],r['id']) for r in hits})==joint.sum()==len(hits),'Hit count')
    rows = []
    for k in ['period','role','assay','coverage','country','site']:
        group=defaultdict(list)
        for j,r in enumerate(people):
            group[r[k]].append(j)
        for label,idx in sorted(group.items()):
            z=joint[:,idx]
            rows.append(dict(kind=k,label=label,people=len(idx),opportunities=len(idx)*len(seeds),
                testable=possible[:,idx].sum(),matches=z.sum(),recipients=z.any(0).sum(),
                merged=combined(*np.nonzero(z),seeds),priorities=priority[:,idx].sum(),
                movable=(sizes[idx]>=5).sum()))
    save('historical_groups',rows)
    summary=[]
    for k in ('grid','stratum'):
        for tag in sorted({r[k] for r in seeds}):
            x = np.array([r[k]==tag for r in seeds])
            for attr in ('role','period'):
                for label in sorted({r[attr] for r in people}):
                    y = np.array([r[attr]==label for r in people])
                    u = np.ix_(x,y)
                    summary.append(dict(kind=k,label=tag,group=attr,historical=label,starts=x.sum(),
                        people=y.sum(),testable=possible[u].sum(),matches=joint[u].sum(),
                        recipients=joint[u].any(0).sum(),priorities=priority[u].sum()))
    save('contacts',summary)
    rows = []
    for j,r in enumerate(people):
        rows.append(dict(id=r['id'],peers=sizes[j],enough=possible[:,j].sum(),matches=joint[:,j].sum(),
                         balanced_priority=priority[:,j].sum()))
    save('recipients',rows)


def main():
    lock()
    people,seeds = eligible(),table('seeds')
    masks = arrays()
    records,distribution,sizes = tests(masks,people,seeds)
    save('recurrence',records)
    save('null',distribution)
    summaries(masks,people,seeds,sizes)
    print(records[0])


if __name__=='__main__':
    main()
