"""Conditional second-step comparison using all opportunities outside the two arrays."""
from collections import defaultdict, Counter
from pathlib import Path
import ctypes as C
import sys
import numpy as np
from common import HERE, WORK, PERIOD, compile_tool, read, table, save, require
from history import eligible, stratum
from historical_screen import data,groups,decode


def kernel():
    lib = C.CDLL(compile_tool('exchange')).score
    b,i,d = [np.ctypeslib.ndpointer(dtype=x,flags='C_CONTIGUOUS') for x in ('u1','i4','f8')]
    lib.argtypes = [C.c_int]*3+[b,i,i,i,d,b,b]
    lib.restype = None
    return lib


def assignments(people):
    rng = np.random.default_rng(1347)
    p = np.tile(np.arange(len(people),dtype='i4')[:,None],(1,40))
    pools = defaultdict(list)
    for i,r in enumerate(people):
        pools[stratum(r)+(r['site'],)].append(i)
    use = np.zeros(len(people),bool)
    for key,ix in sorted(pools.items()):
        if len(ix)>=5:
            use[ix] = True
            p[ix,1:] = rng.permuted(np.broadcast_to(np.array(ix)[:,None],(len(ix),39)),axis=0)
    return p,use


def experiment(cache,pilot=False):
    packed,q,tv,_ = data(cache)
    outside = (q>=.05)&(q<=.95)
    outside[np.load(WORK/'both_arrays.npy')] = False
    w = groups()
    people = eligible()
    rows = np.array([int(r['idx']) for r in people],'i4')
    era = np.array([PERIOD.index(r['period']) for r in people])
    by_name = {r['id']:i for i,r in enumerate(people)}
    hits = defaultdict(list)
    for r in table('hits'):
        if r['priority']==r['balanced']=='1':
            hits[r['seed']].append(by_name[r['id']])
    labels = read(HERE.parent/'03_blind'/'outputs'/'labels.tsv')
    p,use = assignments(people)
    fn = kernel()
    obs = defaultdict(Counter)
    amounts = defaultdict(lambda:np.zeros((2,40),'i8'))
    tags = ['all','AA','AB','BB','AA_out_of_region','AA_remaining','either_focal',
            'recent_Erfurt','recent_Tarrega','outside_HU_AT']
    tags += [new+' to '+old for k,old in enumerate(PERIOD) for new in PERIOD[:k]]
    jobs = list(zip(table('seeds'),table('masks'),strict=True))
    if pilot:
        jobs=jobs[::50]
    for seed,r in jobs:
        key = seed['seed']
        if not hits[key]:
            continue
        require(key==r['seed'],'Mask alignment')
        tag = seed['grid']
        far = any(k.startswith('A') and labels[int(k[1:])]['broad']=='OutOfRegion_Strict_Negative_Control'
                  for k in (seed['a'],seed['b']))
        strong = decode(r['left_mask'],len(people))&decode(r['right_mask'],len(people))
        weak = np.flatnonzero(decode(r['weaker_mask'],len(people))&~strong)
        left,_,right = w[seed['window']]
        pos = (np.flatnonzero(outside[left:right])+left).astype('i4')
        newer,older = [],[]
        for j in hits[key]:
            old = weak[era[weak]>era[j]]
            newer.extend([j]*len(old))
            older.extend(old)
        if not newer:
            continue
        a,b = np.array(newer),np.array(older)
        change = use[a]
        ix = np.flatnonzero(change)
        # Include all actual pairs for reconciliation, then test exchangeable ones.
        i = np.r_[a,p[a[ix],1:].ravel()]
        j = np.r_[b,np.repeat(b[ix],39)]
        codes = np.empty(len(i),'u1')
        fn(len(i),len(pos),packed.shape[1],packed,rows[i],rows[j],pos,q[pos],tv[pos].view('u1'),codes)
        for k,(x,y) in enumerate(zip(a,b)):
            group = obs[tag,PERIOD[era[x]],PERIOD[era[y]]]
            group['tested']+=1
            group['enough']+=int(codes[k]>0)
            group['scores']+=int(codes[k]==2)
        trial = np.column_stack([codes[ix],codes[len(a):].reshape(-1,39)])
        for k,(x,y) in enumerate(zip(a[ix],b[ix])):
            g,h = people[x],people[y]
            buckets = ['all',tag,g['period']+' to '+h['period']]
            if tag=='AA':
                buckets.append('AA_out_of_region' if far else 'AA_remaining')
            if g['role']!='BG_HISTORICAL' or h['role']!='BG_HISTORICAL':
                buckets.append('either_focal')
            if g['role']=='FOCAL_ERFURT':
                buckets.append('recent_Erfurt')
            if g['role']=='FOCAL_TARREGA':
                buckets.append('recent_Tarrega')
            if all(z['country'] not in ('Hungary','Austria') for z in (g,h)):
                buckets.append('outside_HU_AT')
            for group in buckets:
                amounts[group][0] += trial[k]>0
                amounts[group][1] += trial[k]==2
    print('Tested and passed:',amounts['all'][:,0],flush=True)
    if pilot:
        return
    for r in table('links'):
        if r['already']=='0':
            counts = obs[r['grid'],r['recent'],r['earlier']]
            require(all(int(r[k])==counts[k] for k in ('tested','enough','scores')),str(r))
    save('exchange',[dict(comparison=label,draw=j,enough=amounts[label][0,j],passed=amounts[label][1,j])
                     for label in tags for j in range(40)])
    summarize()


def summarize():
    sets = defaultdict(list)
    for r in table('exchange'):
        sets[r['comparison']].append(r)
    records = []
    for label,entries in sets.items():
        require([int(r['draw']) for r in entries]==list(range(40)),label)
        x = np.array([int(r['enough']) for r in entries])
        y = np.array([int(r['passed']) for r in entries])
        require((x>=y).all(),'Reassignments')
        values = y[x>0]/x[x>0]*100
        if (x>0).all():
            fields = [round(v,5) for v in (values[0],np.mean(values[1:]),min(values[1:]),max(values[1:]))]
            ge = int((values[1:]>=values[0]).sum())
        else:
            fields,ge = ['NA']*4,'NA'
        records.append(dict(comparison=label,enough=x[0],passed=y[0],observed_pct=fields[0],
                       mean_pct=fields[1],min_pct=fields[2],max_pct=fields[3],ge=ge))
    save('exchange_summary',records)


if __name__=='__main__':
    experiment(Path(sys.argv[-1]),'--pilot' in sys.argv)
