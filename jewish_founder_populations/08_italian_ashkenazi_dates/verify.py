"""Verify the six comparisons, mathematical kernel and simulation decisions."""
import numpy as np
from panel import (HERE,WORK,OUT,NETWORK,N,GROUPS,EDGES,KINDS,LENGTHS,FAMILIES,read,pairs)
from public import audit,replay
from observations import observed
from analyze import calculate
from model import calibration,expected,kernel,settings,scenario_times,TMAX,simulate

def check_samples():
    roster=[r for r in read(NETWORK/'outputs/roster.tsv') if r['group']=='Erfurt_ME']
    assert len(roster)==12 and sum(r['assay']=='1240k' for r in roster)==10
    assert all(r['date'].endswith('CE') and r['kin']=='False' for r in roster)
    replay(HERE,'burials',roster)
    a=read(OUT/'alignment.tsv')
    assert len(a)==22 and sum(int(q['search']) for q in a)==94891 and sum(int(q['check']) for q in a)==97897
    assert all(int(q['aligned'])<=int(q['check']) and float(q['cm'])>0 for q in a)
    orient=read(OUT/'orientation.tsv')
    assert len(orient)==24
    for q in orient:
        assert int(q['agree'])/int(q['compared'])>.90
    trials=read(OUT/'segments.tsv')
    assert len({(r['method'],r['group'],r['left'],r['right'],r['chrom'],r['start_bp']) for r in trials})==len(trials)
    for q in trials:
        assert 1<=int(q['chrom'])<=22 and float(q['cm'])>=8 and int(q['start_bp'])<int(q['end_bp'])
        assert (q['passes']=='True')==(int(q['unused'])>=75 and int(q['opposite'])*100<=int(q['unused']))
    _,panels,tables=observed()
    assert len(panels)==66 and len(tables['pairs'])==780
    assert np.array_equal(panels[0,:,:5].sum(axis=1),[56,41,99,57,276,307])
    assert np.array_equal(panels[0,:,5],[45,16,78,40,147,65])
    assert np.array_equal(panels[0,0],[36,14,5,0,1,45,25,16])
    for name,data in tables.items():
        replay(HERE,name,data)
    for j,group in enumerate(GROUPS):
        pair=[r for r in tables['pairs'] if r['group']==group]
        assert len(pair)==pairs(N)[j]
        assert len(set((r['left'],r['right']) for r in pair))==len(pair)
        assert sum(r['segments'] for r in pair)==panels[0,j,:5].sum()
    replay(HERE,'recovery',calibration())

def probability_check():
    # Independent scalar forward integration, including a medieval sample
    # which is absent during the most recent pulse.
    rng=np.random.default_rng(81123)
    k=kernel()
    for family in range(5):
        param=settings(rng,3,'short' if family in (1,4) else 'primary')
        history=scenario_times(rng,family,param)
        forecast=expected(param,history,k)
        for trial in range(3):
            split,pulse,f,src=(v[trial] for v in history)
            age=param['age'][trial]
            for j,pair in enumerate(GROUPS):
                ab=[int(v!='I') for v in pair]
                ages=[age if v=='E' else 0 for v in pair]
                states={(ab[0],ab[1]):1.}
                summed=np.zeros(len(EDGES))
                for t in range(1,TMAX+1):
                    if t==pulse and f:
                        old=states
                        states={}
                        for (a,b),p in old.items():
                            def change(q,h):
                                return [(q,1-f),(1-q,f)] if q==src and t>ages[h] else [(q,1.)]
                            for u,w1 in change(a,0):
                                for v,w2 in change(b,1):
                                    states[u,v]=states.get((u,v),0)+p*w1*w2
                    if t<=max(ages):
                        continue
                    for (a,b),weight in states.items():
                        if t>=split:
                            ne=param['ancestral'][trial]
                        elif a!=b:
                            continue
                        elif t>param['end'][trial]:
                            ne=param['deep'][trial,a]
                        elif t>=param['start'][trial]:
                            ne=param['bottle'][trial,a]
                        else:
                            fraction=t/param['start'][trial]
                            ne=(param.get('base',param['bottle'])[trial,a]**fraction
                                *param['modern'][trial,a]**(1-fraction))
                        mass=weight/(2*ne)
                        summed+=mass*k[pair.count('E'),2*t-sum(ages)]
                        states[a,b]-=mass
                assert np.allclose(summed,forecast[trial,j],rtol=1e-9,atol=1e-12),(family,j)
    # Verify two rows of the length kernel from scalar chromosome contributions.
    chrom=[float(q['cm'])/100 for q in read(OUT/'alignment.tsv')]
    grid=[.03]+[(l+r)/200 for l,r in zip(LENGTHS,LENGTHS[1:])]
    for b in (35,120):
        for h,tag in enumerate(KINDS):
            counts=np.array([sum(np.exp(-b*x)*(1+b*(length-x)) for length in chrom if length>x)
                              for x in grid]+[0.])
            rows=[r for r in calibration() if r['mask']==tag and r['type']=='implant']
            for idx,edge in enumerate(EDGES):
                found=sum(4*(u-v)*q['n'+str(edge)]/q['trials'] for u,v,q in zip(counts,counts[1:],rows))
                assert np.isclose(k[h,b,idx:].sum(),found)

def performance():
    conf=read(OUT/'confusion.tsv')
    assert len(conf)==88
    for r in conf:
        assert sum(int(r[k]) for k in FAMILIES)==int(r['n'])==1200
    for key,data in calculate().items():
        replay(HERE,key,data)
    trials=read(OUT/'simulations.tsv')
    assert len(trials)==120
    for r in trials:
        assert abs(float(r['simulated'])-float(r['expected']))<=5*float(r['residual_se'])
    changes=read(OUT/'added.tsv')
    for r in changes:
        a,b=r['comparison'].split('_to_')
        def correct(scope):
            return sum(int(q[q['truth']]) for q in conf if q['setting']=='primary' and q['test']=='four'
                       and q['scope']==scope and r['truth'] in (q['truth'],'all'))
        assert correct(b)-correct(a)==int(r['helped'])-int(r['hurt'])
    fit=read(OUT/'fit.tsv')+read(OUT/'tail_fit.tsv')
    assert len(fit)==456+36
    assert all((q['within']=='True')==(float(q['distance'])<=float(q['cutoff'])) for q in fit)
    tail=read(OUT/'tail_tests.tsv')
    assert len(tail)==9 and [int(q['at_least_56']) for q in tail[:4]]==[0,43,431,6]
    assert all(0<=int(q[key])<=int(q['draws']) for q in tail for key in ('any20','at_least_56'))
    for r in read(OUT/'tail_power.tsv'):
        assert np.isclose(int(r['correct'])/int(r['panels']),float(r['accuracy']))
    quarters=read(OUT/'quarters.tsv')
    assert len(quarters)==16 and all(int(q['opposite'])==0 for q in quarters)
    assert sum(int(q['n']) for q in quarters if q['method']=='pool' and q['grid']=='tv')==113
    leverage=read(OUT/'leverage.tsv')
    loc,=[r for r in leverage if r['method']=='pool' and float(r['cm'])>14]
    assert loc['chrom']=='4' and loc['italy_erfurt']==loc['ashkenazi_erfurt']=='0'
    if (WORK/'reference.npz').exists():
        with np.load(WORK/'reference.npz') as f:
            for i,name in enumerate(FAMILIES):
                x=f['val'][f['t']==i]
                assert len(x)==1200
                assert int(tail[i]['any20'])==(x[:,0,4]>0).sum()
                assert int(tail[i]['at_least_56'])==(x[:,0,:5].sum(axis=1)>=56).sum()
                assert np.allclose(np.quantile(x[:,2,:5].sum(axis=1),[.025,.5,.975]),
                                   [float(tail[i][k]) for k in ('ash_low','ash_median','ash_high')])

if __name__=='__main__':
    audit(HERE)
    check_samples()
    probability_check()
    performance()
    print('Replayed 780 pair records, 66 panel selections, coalescence checks and timing decisions.')
