"""Whole-person label comparisons off chromosome 7 and exhaustive four-person networks."""
from collections import defaultdict,Counter
from quartet import *

def convert(r):
    return {k:(r[k] if k=='method' else float(r[k]) if k in ('cm','start_cm','end_cm') else int(r[k])) for k in r}

def footprints(rows):
    spans=sorted((r['chrom'],r['start'],r['end']) for r in rows)
    assigned=0
    earlier=0
    end=-1
    for ch,l,h in spans:
        if ch!=earlier or l>end:
            assigned+=1
            earlier=ch
            end=h
        else:
            end=max(end,h)
    return assigned

def networks(rows):
    group=roster()
    index=defaultdict(list)
    for r in rows:
        index[r['i'],r['j']].append(r)
    counts=Counter()
    hits=[]
    for i in [j for j in group if group[j]=='I']:
        for partners in itertools.combinations([j for j in group if group[j]!='I'],3):
            ids=tuple(sorted((i,)+partners))
            key=''.join(sorted(group[v] for v in partners))
            counts[key]+=1
            pairs=[index.get(p,[]) for p in itertools.combinations(ids,2)]
            if not all(pairs):
                continue
            for calls in itertools.product(*pairs):
                if len({v['chrom'] for v in calls})!=1:
                    continue
                l=max(v['start_cm'] for v in calls)
                u=min(v['end_cm'] for v in calls)
                if u-l>=4:
                    hits.append(dict(method=calls[0]['method'],indices=textids(ids),partners=key,
                                     chrom=calls[0]['chrom'],start=max(v['start'] for v in calls),
                                     end=min(v['end'] for v in calls),cm=u-l,focus=ids==FOCUS))
    summary=[]
    for key,n in sorted(counts.items())+[('all',sum(counts.values()))]:
        for cutoff in (4,8):
            z=[r for r in hits if r['cm']>=cutoff and (key=='all' or r['partners']==key)]
            summary.append(dict(method=rows[0]['method'],partners=key,minimum=cutoff,opportunities=n,hits=len(z),
                                groups=len({r['indices'] for r in z}),regions=footprints(z),
                                off7=sum(r['chrom']!=7 for r in z)))
    return hits,summary

def contrast(rows,omit):
    group=roster()
    panel={k:[j for j in group if group[j]==k and j not in omit] for k in 'IFWE'}
    data=[]
    totals=[]
    for k in 'FWE':
        observed=[]
        for i in panel[k]:
            z=[r for r in rows if r['chrom']!=7 and i in (r['i'],r['j']) and
               (r['i'] in panel['I'] or r['j'] in panel['I'])]
            observed.extend(z)
            data.append(dict(method=rows[0]['method'],group=k,index=i,matches=len(z),
                         length=sum(round(1000*r['cm']) for r in z)/1000,occupied=len({(r['i'],r['j']) for r in z})))
        n=len(panel['I'])*len(panel[k])
        totals.append(dict(method=rows[0]['method'],omit=textids(omit) or 'none',group=k,pairs=n,
                    matches=len(observed),per_pair=len(observed)/n,
                    length=sum(round(1000*r['cm']) for r in observed)/1000,
                    cm_per_pair=sum(round(1000*r['cm']) for r in observed)/(1000*n),
                    occupied=len({(r['i'],r['j']) for r in observed}),
                    chromosomes=len({r['chrom'] for r in observed}),regions=footprints(observed)))
    # Rows are ordered France first. Each whole participant carries a
    # vector of contributions to the Italian pairs into every reallocation.
    western=[r for r in data if r['group'] in 'FW']
    f,w,ni=len(panel['F']),len(panel['W']),len(panel['I'])
    masks=np.array(list(itertools.combinations(range(f+w),f)))
    scores=[]
    for feature,scale in [('matches',1),('length',1000),('occupied',1)]:
        x=np.array([round(scale*r[feature]) for r in western])
        chosen=x[masks].sum(1)
        a=chosen*w-(x.sum()-chosen)*f
        diff=a/(scale*ni*f*w)
        tail=np.count_nonzero(abs(a)>=abs(a[0]))
        scores.append(dict(method=rows[0]['method'],omit=textids(omit) or 'none',metric=feature,
                      french=chosen[0]/(scale*ni*f),other=(x.sum()-chosen[0])/(scale*ni*w),
                      difference=diff[0],allocations=len(a),extreme=tail,tail=tail/len(a),
                      low=np.quantile(diff,.025),high=np.quantile(diff,.975)))
    return data,totals,scores

def calculate():
    groups=roster()
    records=list(map(convert,table('segments')))
    data=defaultdict(list)
    for method in ('pool','regularized'):
        rows=[r for r in records if r['method']==method]
        hits,summary=networks(rows)
        data['quartets'].extend(hits)
        data['opportunities'].extend(summary)
        for omit in [(),FOCUS]+[(i,) for i in groups if groups[i] in 'IFW']:
            by,totals,contrasts=contrast(rows,omit)
            if not omit:
                data['by_person'].extend(by)
            data['comparisons'].extend(contrasts)
            if len(omit)!=1:
                data['totals'].extend(totals)
    for method in ('pool','separate','archived','regularized'):
        rows=[r for r in table('endpoints') if r['method']==method]
        passes=[r for r in rows if r['passes']=='True']
        data['intersection'].append(dict(method=method,passes=len(passes),shortest=min(float(r['cm']) for r in rows),
               start=max(int(r['start']) for r in rows),end=min(int(r['end']) for r in rows),
               span=min(float(r['right']) for r in rows)-max(float(r['left']) for r in rows),
               accepted=len(passes)==6))
    counts=[r for r in data['comparisons'] if r['metric']=='matches']
    z=counts[0]
    consistent=all(r['difference']*z['difference']>0 for r in counts)
    data['population_decision']=[dict(primary=z['difference'],tail=z['tail'],consistent=consistent,
                                        passes=consistent and z['tail']<=.05)]
    return data

if __name__=='__main__':
    for k,v in calculate().items():
        save(k,v)
