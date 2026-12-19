"""Compact recovery, uncertainty and gate decisions."""
from collections import defaultdict
from math import sqrt
import numpy as np
from panel import OUT,HERE,read,dump,FAMILIES,KINDS

def interval(p,n):
    z=1.95996398454
    d=1+z*z/n
    a=(p+z*z/(2*n))/d
    b=z*sqrt(p*(1-p)/n+z*z/(4*n*n))/d
    return max(0,a-b),min(1,a+b)

def calculate():
    perf=[]
    family=[]
    by_test=defaultdict(list)
    for r in read(OUT/'confusion.tsv'):
        key=(r['setting'],r['scope'],r['test'])
        by_test[key].append(r)
        k,n=int(r[r['truth']]),int(r['n'])
        lo,hi=interval(k/n,n)
        family.append(dict(setting=key[0],scope=key[1],test=key[2],history=r['truth'],
                           correct=k,n=n,rate=k/n,lower=lo,upper=hi))
    for key,rows in by_test.items():
        num=sum(int(r[r['truth']]) for r in rows)
        den=sum(int(r['n']) for r in rows)
        p=num/den
        lo,hi=interval(p,den)
        worst=min(int(r[r['truth']])/int(r['n']) for r in rows)
        ok=p>=.8 and worst>=(.70 if key[2]=='four' else .80)
        perf.append(dict(setting=key[0],scope=key[1],test=key[2],correct=num,n=den,
                         accuracy=p,lower=lo,upper=hi,worst=worst,passes=ok))
    matched=[]
    for r in read(OUT/'added.tsv'):
        a,b,c=[int(r[k]) for k in ('helped','hurt','tied')]
        n=a+b+c
        rate=(a-b)/n
        err=sqrt(((a+b)/n-rate*rate)/(n-1))
        matched.append(dict(comparison=r['comparison'],history=r['truth'],n=n,gain=rate,
                            lower=rate-1.96*err,upper=rate+1.96*err))
    cal=read(OUT/'recovery.tsv')
    quality=[]
    for k in KINDS:
        for length,edge in [(10,8),(16,12)]:
            def hit(label):
                r,=[r for r in cal if r['mask']==k and r['type']==label and int(r['truth'])==length]
                return int(r['n'+str(edge)]),int(r['trials'])
            n,total=hit('implant')
            bad,m=hit('background')
            lo,hi=interval(n/total,total)
            quality.append(dict(mask=k,length=length,cutoff=edge,recovered=n,trials=total,rate=n/total,
                                lower=lo,upper=hi,background=bad,passes=n/total>=.70 and bad/m<.01))
    gates=[]
    direct=read(OUT/'agreement.tsv')
    stable=read(OUT/'stability.tsv')
    fit=read(OUT/'fit.tsv')
    def gate(name,value,ok):
        gates.append(dict(check=name,observed=value,passes=bool(ok)))
    gate('implant_checks',sum(r['passes'] for r in quality),all(r['passes'] for r in quality))
    test=next(r for r in perf if r['setting']=='primary' and r['scope']=='full' and r['test']=='four')
    gate('four_way_recovery',test['accuracy'],test['passes'])
    adv=min(float(r['mean']) for r in direct if r['check'] in ('primary','single','regularized'))
    gate('observed_alleles',adv,adv>0)
    for check in ('primary','single','regularized'):
        n=sum(r['within']=='True' for r in fit if r['check']==check and r['scope']=='full')
        gate(check+'_compatible_histories',n,n==1)
    for case in ('person','chromosome','regularized','single'):
        rate=np.mean([r['agrees_with_full']=='True' for r in stable if r['check']==case])
        gate(case+'_class_stability',rate,rate>=(.9 if case in ('person','chromosome') else 1))
    assert not all(r['passes'] for r in gates),'Review the historical assignment and agreement between fits'
    gate('historical_assignment','unresolved',False)
    return dict(power=perf,recall=family,gain=matched,quality=quality,decisions=gates)

def chart(results):
    from charts import panels,bars,finish,INK,STEEL,TEAL,COPPER
    a,b=panels('How much timing information does Erfurt add?',
               'Recovery of the correct history','Panels reaching 56 matches',
               'Each test uses 1,200 held-out simulations per history. The public sample has 56 matches between Italian Jews and Ashkenazim.')
    a.figure.subplots_adjust(left=.185,right=.969,wspace=.75)
    p=results['power']
    settings=[('primary',k) for k in ('lengths','modern','with_mixed','full')]+[('expanded','full')]
    values=[100*next(q['accuracy'] for q in p if (q['setting'],q['scope'],q['test'])==(k,s,'four')) for k,s in settings]
    names=['56 lengths only','Modern samples','Add modern–Erfurt','Add within Erfurt','Larger panel']
    bars(a,names,values,'Correct assignments (%)',[STEEL,STEEL,TEAL,TEAL,'#687686'])
    for i,v in enumerate(values):
        a.text(v-2,i,f'{v:.1f}%',color='white',ha='right',va='center',fontweight='bold',fontsize=9)
    a.set_xlim(0,100)
    a.set_xticks([0,25,50,75,100])
    a.set_ylim(5.35,-.57)
    for x,label in [(25,'Chance'),(80,'Required')]:
        a.axvline(x,ls='--',color=INK,lw=.85,zorder=0)
        a.text(x,4.95,label,ha='center',va='center',fontsize=8,bbox={'fc':'white','ec':'none','pad':1})
    rows=[r for r in read(OUT/'tail_tests.tsv') if r['setting']=='primary']
    v=[100*int(r['at_least_56'])/int(r['draws']) for r in rows]
    labels=['200–500 CE','500–900 CE','900–1200 CE','Two periods']
    bars(b,labels,v,'Simulated panels reaching the observed count (%)',COPPER)
    for i,r in enumerate(rows):
        b.text(v[i]+1,i,r['at_least_56']+' of 1,200',ha='left',va='center',fontsize=9)
    b.set_xlim(0,52)
    b.set_xticks([0,10,20,30,40,50])
    finish(HERE)

if __name__=='__main__':
    results=calculate()
    for name,items in results.items():
        dump(OUT/(name+'.tsv'),items)
    chart(results)
