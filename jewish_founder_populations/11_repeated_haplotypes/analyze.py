"""Summarize counts conditional on genotype assignments, control recovery and genealogies."""
from collections import Counter,defaultdict
import numpy as np
from regions import *
from constraints import bounds

def passed(r):
    return r['passes']=='True'

def choices():
    ass=table('assignments')
    controls=table('exclusive_controls')
    trim=table('trimmed')
    for q in TESTS:
        if q['n_calls']==1:
            continue
        k=q['test']
        data=[r for r in ass if int(r['test'])==k]
        eligible=data[0]['eligible']=='True'
        selected=[r['model'] for r in data if passed(r)]
        check=[r['model'] for r in trim if int(r['test'])==k and passed(r)]
        condition='thin' if not eligible else 'unresolved' if not selected else 'separate' if (
            data[0]['model'] not in selected) else 'common_only' if len(selected)==1 else 'ambiguous'
        u=[r for r in controls if int(r['test'])==k]
        def rate(key,perturbed):
            z=[r for r in u if r['perturb']==str(perturbed)]
            v={r['control']:int(r[key])/int(r['n']) for r in z}
            return v['shared'],max(t for lab,t in v.items() if lab!='shared')
        sens,fp=rate('one',False)
        ex,ef=rate('only_one',False)
        ex1,ef1=rate('only_one',True)
        yield dict(test=k,chrom=q['chrom'],region=q['region'],calls=q['calls'],maximal=q['maximal'],
                   span=data[0]['span'],decision=condition,models=','.join(selected) or 'none',
                   trimmed=','.join(check) or 'none',sensitivity=sens,false_positive=fp,primary_calibrated=sens>=.8 and fp<=.05,
                   exclusive_sensitivity=ex,exclusive_false_positive=ef,perturbed_sensitivity=ex1,perturbed_false_positive=ef1,
                   exploratory_calibrated=min(ex,ex1)>=.8 and max(ef,ef1)<=.05)

def controls():
    for method in ('phase','tree'):
        rows=table('phase_scores') if method=='phase' else table('trees_pair')+table('trees_overlap')
        groups=defaultdict(lambda:defaultdict(list))
        for r in rows:
            groups[int(r['test']),r['kind']][int(r['trial'])].append(r)
        for (test,kind),sets in sorted(groups.items()):
            values=[]
            resolved=[]
            repeats=3 if method=='phase' else 6 if kind=='observed' else 1
            for z in sets.values():
                assert len(z)==repeats
                resolved.append(all(map(passed,z)))
                values.extend(float(r['agreement' if method=='phase' else 'fraction']) for r in z)
            yield dict(test=test,scope=tier(TESTS[test-1]),method=method,kind=kind,n=len(sets),
                       passes=sum(resolved),rate=np.mean(resolved),low=min(values),median=np.median(values),high=max(values))

def summary(rows):
    for scope in ('pair','overlap'):
        for method in ('phase','tree'):
            z=[r for r in rows if r['scope']==scope and r['method']==method]
            for k in sorted({r['kind'] for r in z}):
                sel=[r for r in z if r['kind']==k]
                n=sum(r['n'] for r in sel)
                hits=sum(r['passes'] for r in sel)
                yield dict(scope=scope,method=method,kind=k,tests=len(sel),n=n,hits=hits,rate=hits/n)

def recurrence():
    totals=table('carrier_search')
    candidates=table('candidates')
    for source,scope in itertools.product(('Behar','Bray'),('full','window')):
        for filter_ in ('all','calibrated'):
            z=[r for r in totals if r['array']==source and r['scope']==scope and
               (filter_=='all' or r['calibrated']=='True')]
            ids={r['call'] for r in z}
            sub=[r for r in candidates if r['call'] in ids and r['array']==source and r['scope']==scope]
            yield dict(array=source,scope=scope,filter=filter_,segments=len(ids),events=len(sub),
                       people=len(set(r['person'] for r in sub)),occupied=len(set(r['call'] for r in sub)),
                       regions=len(set(CALLS[int(r['call'])-1]['region'] for r in sub)),
                       trials=sum(int(r['trials']) for r in z),detected=sum(int(r['true']) for r in z),
                       false=sum(int(r['false']) for r in z))

def participation():
    shared={i for r in choices() if r['decision']=='common_only' and r['trimmed']==r['models']
            for i in decode(r['calls'])}
    bray=[r for r in table('extra_markers') if r['scope']=='full' and passed(r)]
    for label,ids in [('all',set(range(1,len(CALLS)+1))),('trios',shared),
                      ('bray_extra',{int(r['call']) for r in bray})]:
        for population in ('italian','ashkenazi','bray'):
            if population=='bray':
                if label!='bray_extra':
                    continue
                counts=Counter(i for r in bray for i in decode(r['people']))
            else:
                counts=Counter(CALLS[i-1][population] for i in ids)
            yield dict(selection=label,panel=population,segments=len(ids),people=len(counts),
                       memberships=sum(counts.values()),repeated=sum(v>1 for v in counts.values()),
                       maximum=max(counts.values()))

def sims():
    for method in ('simulations','retained','independent'):
        data=table(method)
        for k in dict.fromkeys(r['history'] for r in data):
            group=[r for r in data if r['history']==k]
            for condition in ('all','similar'):
                z=[r for r in group if condition=='all' or 40<=int(r['segments'])<=66]
                def vec(u):
                    return np.array([float(r[u]) for r in z])
                counts=vec('segments')
                row=dict(recording=method,history=k,selection=condition,n=len(z),enough=len(z)>=30)
                for u in ('truth','segments','regions','extra','chromosomes','subthreshold'):
                    row['median_'+u]=np.median(vec(u)) if z else 'NA'
                row.update(at_least53=(counts>=53).sum(),at_least41=(vec('regions')>=41).sum(),
                           at_least12extra=(vec('extra')>=12).sum(),joint=((counts>=53)&(vec('regions')>=41)&(vec('extra')>=12)).sum())
                for u in ('truth','segments','overlaps','split_person','common40','common60','common80'):
                    row['total_'+u]=int(vec(u).sum())
                for u in ('simplified','expected_true','expected_detected'):
                    row['total_'+u]=vec(u).sum() if method!='simulations' else 'NA'
                yield row

def conditional_summary(method):
    matches=[r for r in table(method) if 40<=int(r['segments'])<=66]
    first={}
    for r in sorted(matches,key=lambda r:int(r['repeat'])):
        first.setdefault(r['index'],r)
    for name,z in [('all',matches),('first',list(first.values()))]:
        out=dict(series=method,selection=name,n=len(z),backgrounds=len(first),enough=len(z)>=30 and len(first)>=30)
        for key in ('segments','regions','extra','chromosomes','overlaps'):
            vals=[int(r[key]) for r in z]
            for tag,q in [('low',.025),('median',.5),('high',.975)]:
                out[key+'_'+tag]=np.quantile(vals,q) if z else 'NA'
        for key in ('overlaps','split_person','common40','common60','common80','one_40','one_60','one_80'):
            out[key]=sum(int(r[key]) for r in z)
        yield out

def detection_checks():
    for original,updated in (('retained','independent'),('comparable','independent_extra')):
        left,right=table(original),table(updated)
        assert len(left)==len(right)==600
        fields=['history','index','truth','simplified','checks','expected_true','expected_detected']
        if original=='comparable':
            fields.append('repeat')
        for a,b in zip(left,right):
            assert all(a[k]==b[k] for k in fields)
        for history in dict.fromkeys(r['history'] for r in left):
            pairs=[(a,b) for a,b in zip(left,right) if a['history']==history]
            delta=np.array([int(b['segments'])-int(a['segments']) for a,b in pairs])
            yield dict(series=updated,history=history,paired=len(pairs),changed=(delta!=0).sum(),
                       net=delta.sum(),absolute=np.abs(delta).mean(),largest=max(abs(delta)))

def calculate():
    b=list(bounds(table('assignments'),True))
    a=list(bounds(table('assignments')))
    z=[r for r in b if r['min_classes']!='NA']
    choice=list(choices())
    ver=list(controls())
    support=list(summary(ver))
    pred=list(sims())
    gates=[]
    def record(k,v,ok):
        gates.append(dict(test=k,result=v,passes=ok))
    record('interpretable_regions',len(z),len(z)==41)
    record('conditional_classes',f"{sum(r['min_classes'] for r in z)}-{sum(r['max_classes'] for r in z)}",len(z)==41)
    for method in ('tree','phase'):
        for scope in ('pair','overlap'):
            rates={r['kind']:r['rate'] for r in support if r['method']==method and r['scope']==scope}
            record(method+'_'+scope+'_sensitivity',rates['shared'],rates['shared']>=.80)
            neg=max(v for k,v in rates.items() if k not in ('observed','shared'))
            record(method+'_'+scope+'_false_positive',neg,neg<=.05)
    for k in ('primary_calibrated','exploratory_calibrated'):
        common=[r for r in choice if r['decision']=='common_only']
        record(k+'_common_only',sum(r[k] for r in common),all(r[k] for r in common))
    n=sum(r['calibrated']=='True' for r in table('ancient_search') if r['scope']=='full')
    record('erfurt_full_calibrated',n,n==53)
    m=sum(r['enough'] for r in pred if r['recording']=='independent' and r['selection']=='similar')
    record('similar_count_histories',m,m==6)
    record('historical_copy_count','unresolved',False)
    return dict(region_bounds=b,overlap_bounds=a,alternatives=choice,control_recovery=ver,
                recovery=support,recurrence=list(recurrence()),predictions=pred,decisions=gates,
                detection_checks=list(detection_checks()),participation=list(participation()),
                benchmark=[r for name in ('comparable','independent_extra') for r in conditional_summary(name)])

def plot(data):
    from charts import panels,bars,finish,INK,STEEL,TEAL,COPPER
    a,b=panels('When overlapping matches can share one chromosome copy',
               'Genotypes at the shared positions','Second Ashkenazi sample',
               'The left panel counts incompatible markers for three people. The right panel counts segments among 53 Italian Jewish–Ashkenazi matches.')
    a.figure.subplots_adjust(left=.144,right=.96,wspace=.81)
    groups=[23,26,51]
    rows=table('assignments')
    for i,q in enumerate(groups):
        vals=[r for r in rows if int(r['test'])==q]
        for j,r in enumerate(vals):
            y=i+(j-1)*.23
            n,v=int(r['held']),int(r['bad'])
            a.barh(y,100*v/n,height=.18,color=[TEAL,STEEL,COPPER][j])
            a.text(100*v/n+1.1,y,f'{v} / {n}',va='center',fontsize=8)
    a.set_yticks(range(3),['Chromosome 6','Chromosome 7','Chromosome 13'])
    a.invert_yaxis()
    a.set_xlim(0,64)
    a.set_xticks([0,10,20,30,40,50,60])
    a.set_xlabel('Incompatible check markers (%)',labelpad=6)
    from matplotlib.patches import Patch
    a.legend(handles=[Patch(color=color,label=label) for color,label in zip([TEAL,STEEL,COPPER],
              ['One copy','Two copies','Triangle'])],loc='upper center',bbox_to_anchor=(.5,-.33),
              frameon=False,ncol=3,fontsize=8,columnspacing=1.4)
    a.figure.subplots_adjust(bottom=.252)
    rows=[r for r in table('carrier_search') if r['array']=='Bray' and r['scope']=='full']
    n=[int(r['candidates']) for r in rows]
    k=sum(r['passes']=='True' for r in table('extra_markers') if r['scope']=='full')
    values=[sum(v>=1 for v in n),sum(v>=2 for v in n),k]
    bars(b,['Any candidate','Two or more','Extra markers agree'],values,'Segments with full-span candidates',[STEEL,STEEL,TEAL])
    for i,n in enumerate(values):
        b.text(n+1,i,str(n),va='center',fontsize=10)
    b.set_xlim(0,53)
    b.set_xticks([0,10,20,30,40,50])
    finish(HERE)

if __name__=='__main__':
    result=calculate()
    for k,z in result.items():
        save(k,z)
    plot(result)
