"""Rebuild component geometry, assignment checks, controls and numerical conclusions."""
from collections import Counter
import numpy as np
from regions import *
from public import audit,replay
from constraints import admissible,slots,models,inspect
from phase import panel,selections
from analyze import calculate,passed

def geometry():
    for name,rows in [('calls',CALLS),('regions',REGIONS),('tests',TESTS)]:
        replay(HERE,name,rows)
    assert Counter(q['n_calls'] for q in REGIONS)=={1:32,2:6,3:3}
    assert len(TESTS)==67 and sum(q['maximal'] for q in TESTS)==43
    for r in table('chromosomes',G):
        if r['method']=='pool' and r['group']=='IA' and r['chrom']!='4':
            assert int(r['intervals'])==sum(q['chrom']==int(r['chrom']) for q in REGIONS)
    assert sum(r['all_overlap']==0 for r in REGIONS)==2
    assert sum(r['n_calls']>1 and r['complete'] for r in TESTS)==1
    assert sum(int(r['core']) for r in table('alignment'))==34724
    assert all(int(r['core'])==sum(int(r[t]) for t in ('search','check','new')) for r in table('alignment'))

def patterns():
    q=TESTS[25]
    common,distinct,triangle=[admissible(l) for k,l in models(q)]
    # Indices 76,87,196. The Italian participant is the center.
    for a,b,c in itertools.product(range(3),repeat=3):
        i=16*a+4*b+c
        assert common[i]==(max(a,b,c)-min(a,b,c)<2)
        assert triangle[i]==all(x in (0,2) for x in (a+b-c,b+c-a,c+a-b))
        assert distinct[i]==any(0<=a-u<=1 and 0<=b-v<=1 and u+v==c
                                for u,v in itertools.product([0,1],repeat=2))
    assert np.all(common[triangle]) and np.all(distinct[triangle])
    for name in ('assignments','trimmed'):
        for r in table(name):
            n,t,u,b,z,w=[int(r[k]) for k in ('held','tv','new','bad','tv_bad','new_bad')]
            eligible=float(r['span'])>=2 and n>=50 and u>=15 and t>=8
            assert (r['eligible']=='True')==eligible
            assert passed(r)==(eligible and b*100<=n and z<=1 and w*100<=2*u)
            assert (r['exact']=='True')==(b+int(r['d_bad'])==0)
    for r in table('exclusive_controls'):
        z=[v for v in table('assignment_controls') if all(r[k]==v[k] for k in ('test','control','perturb'))]
        assert int(r['n'])==128 and r['one']==z[0]['passes']
        assert 0<=int(r['only_one'])<=int(r['one'])<=int(r['only_one'])+int(r['ambiguous'])
        if r['control']=='triangle' and r['perturb']=='False' and r['one']=='128':
            assert int(r['only_one'])==0
    assert len(table('quartet'))==47 and sum(passed(r) for r in table('quartet'))==1
    assert min(int(r['conflicts']) for r in table('quartet') if r['common']=='False')==134
    group,=[r for r in table('extensions') if r['n']=='4']
    assert group['links']=='6' and group['op']=='0' and group['fully_typed']=='428'
    assert len(table('outside'))==6 and all(float(r['at_least'])/int(r['draws'])>.05 for r in table('background'))
    regular=table('region_bounds')
    known=[r for r in regular if r['min_classes']!='NA']
    assert (len(known),sum(int(r['calls']) for r in known))==(38,47)
    assert [sum(int(r[k]) for r in known) for k in ('min_classes','max_classes')]==[43,44]
    assert {int(r['region']) for r in regular if r not in known}=={8,23,26}
    stable=[r for r in table('alternatives') if r['decision']=='common_only' and r['trimmed']==r['models']]
    assert {int(r['chrom']) for r in stable}=={6,7,13}
    assert all(r['primary_calibrated']=='False' and r['exploratory_calibrated']=='True' for r in stable)
    assert sum(r['maximal']=='1' and float(r['span'])>=2 for r in table('alternatives'))==10
    assert sum(r['common']=='False' for r in table('quartet'))==12
    assert all(int(r['op'])==0 and int(r['new'])>=94 for r in table('extensions'))

def copies():
    jobs=table('phasing')
    assert len(jobs)==len({(r['test'],r['slot'],r['run']) for r in jobs})==465
    for r in jobs:
        assert 0<=int(r['slot'])<TESTS[int(r['test'])-1]['n_people']
        for key,name in [('phased','run{slot}_{run}.npy'),('genotype','side{slot}.vcf'),('map','map')]:
            path=WORK/('p'+r['test'])/name.format(**r)
            h=r[key+'_sha256']
            assert len(bytes.fromhex(h))==32
            if path.exists():
                assert digest(path)==h
    for r in table('phase_scores'):
        assert passed(r)==(int(r['discovery'])>0 and float(r['agreement'])>=.95 and
                          float(r['half'])>=.9 and float(r['margin'])>0)
    for tag,n in [('pair',1166),('overlap',1204)]:
        trees=table('trees_'+tag)
        assert len(trees)==n
        for r in trees:
            assert tier(TESTS[int(r['test'])-1])==tag
            assert int(r['markers'])>=10 and int(r['trees'])>0
            assert np.isclose(int(r['split_sites'])/int(r['markers']),float(r['fraction']))
            assert passed(r)==(float(r['fraction'])>=.8)
    if (WORK/'r1.npz').exists():
        rows=[]
        for group in REGIONS:
            d=load(group['region'])
            for q in TESTS:
                if q['region']==group['region']:
                    for name,ok,exact,data in inspect(d,q,samples(d,q)[None]):
                        rows.append(dict(test=q['test'],model=name,**data,exact=exact[0],passes=ok[0]))
        replay(HERE,'assignments',rows)
        replay(HERE,'phase_scores',(r for q in TESTS for r in selections(q,panel(q))))
        for typ in ('pair','overlap'):
            replay(HERE,'trees_'+typ,(r for q in TESTS if tier(q)==typ
                   for r in read(WORK/f"family{q['test']}/summary.tsv")))
        print('Workstation genotype assignments, phasing scores and topology summaries replayed.')

def screens():
    candidates=table('candidates')
    for r in candidates:
        assert int(r['typed'])>=35 and 100*int(r['bad'])<=int(r['typed'])
        assert int(r['tv'])>=5 and int(r['tv_bad'])<=1 and int(r['other'])>=15
        assert 100*int(r['other_bad'])<=2*int(r['other'])
    for r in table('carrier_search'):
        z=[t for t in candidates if all(r[k]==t[k] for k in ('call','array','scope'))]
        assert len(z)==len({t['person'] for t in z})==int(r['candidates'])
        assert (r['calibrated']=='True')==(int(r['true'])>=103 and int(r['false'])<=1)
        assert len(z)<=int(r['tested'])<=int(r['searched'])
    whole=[r for r in table('extra_markers') if r['scope']=='full']
    assert len(whole)==27 and sum(map(passed,whole))==15
    assert len(set(i for r in whole if passed(r) for i in decode(r['people'])))==57
    assert len(set(CALLS[int(r['call'])-1]['region'] for r in whole if passed(r)))==15
    for r in whole:
        assert set(decode(r['people']))=={int(v['person']) for v in candidates if
                           v['call']==r['call'] and v['scope']=='full' and v['array']=='Bray'}
        assert passed(r)==(int(r['n'])>=50 and int(r['tv'])>=10 and int(r['bad'])*100<=int(r['n'])
                           and int(r['tv_bad'])<=1)
    assert len(table('random_groups'))==sum(int(r['n'])>=50 and int(r['tv'])>=10 for r in whole)
    assert {r['id']:r for r in table('roster')}=={r['id']:r for r in table('roster',B)}
    z=table('medieval')
    assert sum(r['scope']=='full' for r in z)==53*37
    for r in z:
        ok=(r['scope']=='overlap' and float(r['overlap_cm'])>=4 and int(r['n'])>=20 and
            int(r['tv_n'])>=5 and min(float(r['adv']),float(r['tv_adv']))>0)
        assert (r['supported']=='True')==ok
    roster=table('roster')
    overlaps=[r for r in z if r['scope']=='overlap']
    assert len(overlaps)==5 and sum(float(r['overlap_cm'])>=4 for r in overlaps)==4
    for r in overlaps:
        sub=[x for x in table('assay_checks') if x['call']==r['call'] and x['id']==r['id']]
        assert {x['control'] for x in sub}=={'same_assay','same_assay_unrelated'}
        for x in sub:
            assert int(x['peers'])==sum(p['id']!=x['id'] and p['assay']==x['assay'] and
                     (x['control']=='same_assay' or p['kin']=='False') for p in roster)
            assert int(x['n'])<=int(r['n']) and int(x['tv_n'])<=int(r['tv_n'])
            assert all((float(x[k])>0)==(float(r[k])>0) for k in ('adv','tv_adv'))
    for r in table('ancient_search'):
        assert int(r['candidates'])==len({t['id'] for t in table('ancient_candidates')
            if t['scope']==r['scope'] and t['call']==r['call']})
        assert (r['calibrated']=='True')==(int(r['detected'])>=103 and int(r['false'])<=1)
    assert len(table('conditioned'))==36
    for r in table('conditioned'):
        assert int(r['same_n'])<=int(r['n']) and int(r['same_tv_n'])<=int(r['tv_n'])
        n=int(r['typed'])
        enough=10*n>=7*int(r['forced']) and n>=75 and int(r['tv'])>=10 and int(r['check'])>=25
        assert (r['covered']=='True')==enough
        assert passed(r)==(enough and int(r['op'])*100<=n and int(r['tv_bad'])<=1
                           and int(r['check_bad'])*100<=2*int(r['check']))

def simulations():
    for name in ('simulations','retained','comparable','independent','independent_extra'):
        rows=table(name)
        assert len(rows)==600
        if name in ('comparable','independent_extra'):
            assert {r['history'] for r in rows}=={'late'}
            assert {(int(r['index']),int(r['repeat'])) for r in rows}==set(itertools.product(range(300,600),[1,2]))
        else:
            assert len({(r['history'],r['index']) for r in rows})==600
            assert set(Counter(r['history'] for r in rows).values())=={100}
        for r in rows:
            assert int(r['chromosomes'])<=int(r['regions'])<=int(r['segments'])<=int(r['truth'])
            assert int(r['segments'])==int(r['regions'])+int(r['extra'])
            assert 0<=int(r['common40'])<=int(r['common60'])<=int(r['common80'])<=int(r['overlaps'])
            if name in ('comparable','independent_extra'):
                assert 0<=int(r['one_40'])<=int(r['one_60'])<=int(r['one_80'])<=int(r['overlaps'])-int(r['split_person'])
                assert all(int(r['one_'+str(g)])<=int(r['common'+str(g)]) for g in (40,60,80))
            if name!='simulations':
                assert int(r['checks'])==252 and float(r['expected_true'])>=float(r['expected_detected'])>=0

def main():
    audit(HERE)
    geometry()
    patterns()
    copies()
    screens()
    simulations()
    for name,rows in calculate().items():
        replay(HERE,name,rows)
    print('All 53 matches, 14 intersections, public panels, controls, demographic simulations and decisions verified.')

if __name__=='__main__':
    main()
