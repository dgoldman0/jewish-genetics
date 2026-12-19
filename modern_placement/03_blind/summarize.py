"""Audit the lock and summarize the prespecified comparisons after reveal."""
from collections import Counter, defaultdict
import numpy as np
from records import ARRAYS, read, table, save, require
from reveal import locked

N = {'Behar':1449,'Bray':467}


def unpack(rows,key,n):
    packed = np.array([np.frombuffer(bytes.fromhex(r[key]),'u1') for r in rows])
    bits = np.unpackbits(packed,axis=1,bitorder='little').astype(bool)
    require(bits.shape[1]==8*((n+7)//8) and not bits[:,n:].any(),key)
    return bits[:,:n]


def exchange(labels):
    groups = defaultdict(list)
    for i,key in enumerate(labels):
        groups[key].append(i)
    rng = np.random.default_rng(14904)
    p = np.empty((999,len(labels)),dtype=np.int32)
    size = np.empty(len(labels),int)
    for key in sorted(groups):
        ix = np.array(groups[key])
        size[ix] = len(ix)
        p[:,ix] = [rng.permutation(ix) for _ in range(999)]
    require((np.sort(p,axis=1)==np.arange(len(labels))).all(),'Permutations')
    return p,size


def number(mask):
    return int(mask.any(axis=0).sum())


def recurrence():
    windows = {r['test']:r for r in table('windows')}
    tests,groups,hits,null,omit,locations = [],[],[],[],[],[]
    meta = table('labels')
    for array in ARRAYS:
        n = N[array]
        labels = [(r['broad'],r['population']) for r in meta] if array=='Behar' else [('Bray','Ashkenazi')]*n
        p,sizes = exchange(labels)
        for kind in ('full','window'):
            info = dict(array=array,kind=kind)
            rows = [r for r in table('screens') if r['array']==array and windows[r['test']]['kind']==kind]
            w = [windows[r['test']] for r in rows]
            regions = np.array([r['region'] for r in w])
            chrom = np.array([int(r['chrom']) for r in w])
            families = np.array([r['a']+'+'+r['b'] for r in w])
            d,h,u = (unpack(rows,k,n) for k in ('discovery','check','opportunity'))
            v = d & h
            require(not (v & ~u).any(),'Check without opportunity')
            for i,j in zip(*np.nonzero(v)):
                hits.append(dict(**info,region=regions[i],test=w[i]['test'],row=j,group=labels[j][0],
                                 population=labels[j][1],chrom=chrom[i],family=families[i]))
            for region in sorted(set(regions)):
                ix = regions==region
                locations.append(dict(**info,region=region,chrom=chrom[ix][0],starts=ix.sum(),
                                      testable_people=number(u[ix]),people=number(v[ix]),passed=v[ix].sum()))
            # A permutation is shared across all windows and full spans.
            i,j = np.nonzero(d)
            sampled = h[i,p[:,j]]
            hashes = np.array([int(r[1:])*n for r in regions])[i]+j

            def tally(keep):
                select = np.flatnonzero(keep)
                if not len(select):
                    return 0,np.zeros(len(p),int)
                order = select[np.argsort(hashes[select])]
                first = np.r_[0,1+np.flatnonzero(np.diff(hashes[order]))]
                counts = np.logical_or.reduceat(sampled[:,order],first,axis=1).sum(1)
                observed = np.unique(hashes[keep & h[i,j]]).size
                return int(observed),counts

            for scope,eligible in [('all',np.ones(n,bool)),('groups_ge10',sizes>=10)]:
                if array=='Bray' and scope!='all':
                    continue
                obs,c = tally(eligible[j])
                tests.append(dict(**info,scope=scope,people=eligible.sum(),starts=len(rows),
                                  template_ok=sum(int(r['usable']) for r in rows),
                                  testable=u[:,eligible].sum(),discoveries=d[:,eligible].sum(),
                                  raw_matches=v[:,eligible].sum(),unique_people=number(v[:,eligible]),
                                  matched_regions=np.unique(regions[v[:,eligible].any(1)]).size,
                                  person_regions=obs,shuffled_mean=round(float(c.mean()),4),
                                  ge_observed=(c>=obs).sum(),p=round((1+int((c>=obs).sum()))/1000,3)))
                null.extend(dict(**info,scope=scope,matches=k,draws=ct) for k,ct in sorted(Counter(c).items()))
            for by,keys in [('pair',families),('chromosome',chrom)]:
                for k in sorted(set(keys)):
                    obs,c = tally(keys[i]!=k)
                    omit.append(dict(**info,without=by,omitted=k,observed=obs,
                                     mean=round(float(c.mean()),4),p=(1+int((c>=obs).sum()))/1000))
            for level in ('broad','population'):
                split = defaultdict(list)
                for j0,lab in enumerate(labels):
                    split[lab if level=='population' else (lab[0],'all')].append(j0)
                for (b,fine),people in sorted(split.items()):
                    x = v[:,people]
                    y = u[:,people]
                    m = sum(number(x[regions==k]) for k in set(regions))
                    opp = sum(number(y[regions==k]) for k in set(regions))
                    groups.append(dict(**info,level=level,broad=b,population=fine,people=len(people),
                                       testable_person_regions=opp,unique_people=number(x),person_regions=m))
    for key,out in [('recurrence',tests),('by_group',groups),('matches',hits),('shuffles',null),
                    ('recurrence_omissions',omit),('by_region',locations)]:
        save(key,out)


def averaged(rows,values,w):
    # Give every chromosome the same final weight and count each region
    # once on that chromosome, even when families share the interval.
    by_region = defaultdict(list)
    for r,x in zip(rows,values,strict=True):
        z = w[r['test']]
        by_region[int(z['chrom']),z['region']].append(x)
    by_chr = defaultdict(list)
    for (c,k),x in by_region.items():
        by_chr[c].append(np.mean(x,axis=0))
    return {c:np.mean(by_chr[c],axis=0) for c in sorted(by_chr)}


def flips(diff):
    rng = np.random.default_rng(14852)
    signs = rng.integers(0,2,(9999,len(diff)))*2-1
    return (1+int(((signs*diff).mean(1)>=diff.mean()-1e-12).sum()))/10000


def bootstrap(values):
    v = np.asarray(values)
    draws = np.random.default_rng(1348).choice(v,(1999,len(v)))
    return [round(float(x),6) for x in np.quantile(draws.mean(1),[.025,.975])]


def summarize_rank():
    w = {r['test']:r for r in table('windows')}
    results,omits,per_chrom = [],[],[]
    for array in ARRAYS:
        subset = [r for r in table('prediction') if r['array']==array and int(r['pool'])>=100]
        for kind in ('all','tv'):
            def calculate(rows):
                scores = [[float(x[k+'_'+kind]) for k in ('pair','a','b')] for x in rows]
                by_chr = averaged(rows,scores,w)
                vals = np.array(list(by_chr.values()))
                gap = vals[:,0]-np.mean(vals[:,1:],axis=1)
                pay = np.mean(vals,axis=0)
                data = dict(array=array,markers=kind,intervals=len(rows),
                            regions=len({w[r['test']]['region'] for r in rows}),chromosomes=len(vals),
                            pair=round(float(pay[0]),8),a=round(float(pay[1]),8),b=round(float(pay[2]),8),
                            single_mean=round(float(pay[1:].mean()),8),gain=round(float(gap.mean()),8),
                            positive=(gap>0).sum(),p=flips(gap))
                return data,by_chr
            data,by_chr = calculate(subset)
            results.append(data)
            for c,a in by_chr.items():
                per_chrom.append(dict(array=array,markers=kind,chrom=c,pair=round(float(a[0]),8),
                                      single=round(float(a[1:].mean()),8),
                                      gain=round(float(a[0]-a[1:].mean()),8)))
            for key in ('pair','chromosome'):
                def group(x):
                    r = w[x['test']]
                    return r['a']+'+'+r['b'] if key=='pair' else r['chrom']
                for k in sorted(set(map(group,subset))):
                    without,_ = calculate([x for x in subset if group(x)!=k])
                    omits.append(dict(without=key,omitted=k,**without))
    save('gain',results)
    save('gain_chromosomes',per_chrom)
    save('gain_omissions',omits)


def summarize_history():
    w = {r['test']:r for r in table('windows')}
    historical,per_chr = [],[]
    for array in ARRAYS:
        rows = [r for r in table('comparisons') if r['array']==array]
        for markers in ('all','tv'):
            groups = defaultdict(list)
            for r in rows:
                if r[markers+'_pp']!='NA':
                    groups[r['kind'],r['comparison']].append(r)
            countries = defaultdict(list)
            def append(k,label,by_chr,intervals):
                v = list(by_chr.values())
                low,high = bootstrap(v)
                historical.append(dict(array=array,markers=markers,kind=k,comparison=label,
                                        intervals=intervals,chromosomes=len(v),positive=sum(x>0 for x in v),
                                        difference_pp=round(float(np.mean(v)),6),low_pp=low,high_pp=high))
                for c,x in sorted(by_chr.items()):
                    per_chr.append(dict(array=array,markers=markers,kind=k,comparison=label,chrom=c,
                                        difference_pp=round(float(x),8)))
            for (k,label),sub in sorted(groups.items()):
                by_chr = averaged(sub,[float(x[markers+'_pp']) for x in sub],w)
                append(k,label,by_chr,len(sub))
                if k=='country':
                    for c,x in by_chr.items():
                        countries[c].append(x)
            append('pooled','available countries',{c:np.mean(v) for c,v in sorted(countries.items())},
                   len({r['test'] for r in rows if r['kind']=='country' and r[markers+'_pp']!='NA'}))
    save('historical',historical)
    save('historical_chromosomes',per_chr)


def main():
    locked()
    recurrence()
    summarize_rank()
    summarize_history()


if __name__=='__main__':
    main()
