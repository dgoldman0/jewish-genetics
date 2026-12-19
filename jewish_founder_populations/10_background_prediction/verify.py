"""Recalculate observed summaries, model identities and acceptance criteria."""
from collections import Counter
import numpy as np
from background import (HERE,OLD,OUT,GROUPS,N,HIST,FEATURES,CONTROL,BACKGROUND,TARGET,BLOCKS,
                        TEST,SPLIT,read,observed,reduce_control,frozen,model,kernel,as_columns,digest)
from public import audit,replay
from influence import chromosomes,TESTS,rows,changed
from forecast import validate
from analyze import results

def table(name):
    return read(OUT/(name+'.tsv'))

def main():
    audit(HERE)
    assert digest(OUT/'frozen.tsv')=='a261f67394b0c83c54c0ec40b8e20d9eee4c89ae8e0eab723a12cf49302b53bf'
    lock,=table('lock')
    bg=frozen()
    pars=as_columns(bg)
    assert int(lock['draws'])==12000 and len(set(int(r['index']) for r in table('frozen')))==600
    assert [r['role'] for r in table('frozen')]==['train']*300+['test']*300
    for r in table('parameters'):
        if r['sample']=='frozen':
            assert np.isclose(np.median(pars[r['parameter']]),float(r['median']))
    assert validate()<1e-10
    roster=read(OLD/'outputs/people.tsv')
    assert Counter(r['group'] for r in roster)==N
    q=read(OLD/'outputs/burials.tsv')
    assert len(q)==12 and {r['id'] for r in q}=={r['id'] for r in roster if r['group']=='E'}
    for r in q:
        a,b=map(int,r['date'].split()[0].split('-'))
        assert a<=1301 and b>=1389 and r['kin']=='False' and r['damage'] and r['mt'] and r['x'] and r['hapcon']
        assert ('TW' in r['id'])==('Twist' in r['assay'])
    assert sum('Twist' in r['assay'] for r in q)==2
    assert sum(r['passes']=='True' for r in read(OLD/'outputs/quality.tsv'))==5
    assert all(float(r['mean'])>0 for r in read(OLD/'outputs/agreement.tsv') if r['check']=='primary')
    orig=[r for r in read(OLD/'outputs/observed.tsv') if r['check']=='primary']
    assert np.array_equal(observed('all',list(range(6))),np.array([[int(r[k]) for k in FEATURES] for r in orig]))
    for r in table('calibration'):
        i=BACKGROUND.index(GROUPS.index(r['group']))
        assert reduce_control(observed('odd',BACKGROUND))[i,CONTROL.index(r['feature'])]==int(r['observed'])
    assert not (BLOCKS['odd']&BLOCKS['even']) and BLOCKS['odd']|BLOCKS['even']==BLOCKS['main']
    cache={k:observed(k,BACKGROUND if k=='even' else TARGET) for k in ('even','main','all')}
    cache['even']=reduce_control(cache['even'])
    assert len(table('forecast'))==6*(4*5+2*2*9)
    for r in table('forecast'):
        b=r['block']
        labels=CONTROL if b=='even' else FEATURES
        place=(BACKGROUND if b=='even' else TARGET).index(GROUPS.index(r['group']))
        x=cache[b][place]
        obs=x[:2 if b=='even' else 5].sum() if r['feature']=='total' else x[labels.index(r['feature'])]
        assert obs==int(r['observed'])
        lo,mid,hi=(float(r[k]) for k in ('low','median','high'))
        assert lo<=mid<=hi and (lo<=obs<=hi)==(r['inside']=='True')
    confusion=table('confusion')
    assert len(confusion)==8*(6+30+6)
    for r in confusion:
        assert sum(int(r[k]) for k in HIST)==TEST*SPLIT
    for r in table('recovery'):
        match=[a for a in confusion if all(a[k]==r[k] for k in ('block','scope','pooled','task'))]
        rates=[int(a[a['truth']])/(TEST*SPLIT) for a in match]
        assert np.isclose(np.mean(rates),float(r['recovery'])) and np.isclose(min(rates),float(r['minimum']))
        assert int(r['n'])==len(rates)*TEST*SPLIT
    for r in table('tails'):
        assert (cache[r['block']][:,:5].sum(1)==[int(r['observed_IA']),int(r['observed_IE'])]).all()
        assert 0<=int(r['both_and_20'])<=int(r['both'])<=min(int(r['IA']),int(r['IE']))<=1800
        assert int(r['both_and_20'])<=int(r['IA_and_20'])<=min(int(r['IA']),int(r['any20']))
    assert len(table('fit'))==30 and len(table('influence'))==len(TESTS)*6
    for r in table('fit')+table('influence'):
        assert (float(r['distance'])<=float(r['limit']))==(r['passes']=='True')
        assert int(r['tests'])==1800
        if r['block'].startswith('omit'):
            assert any(q['history']==r['history'] and q['block']=='all' and q['pooled']=='False'
                       and q['limit']==r['limit'] for q in table('fit'))
    for r in table('extremes'):
        t,=[q for q in table('tails') if q['history']==r['history'] and q['block']=='all']
        assert r['any_IA']==t['any20'] and 0<=int(r['both_and_totals'])<=int(t['both_and_20'])
        assert int(r['both_and_totals'])<=int(r['both'])<=min(int(r['any_IE']),int(r['any_IA']))
    assert np.array_equal(changed('omit_both')[:,4],[0,0])
    for i,g in enumerate(('IA','IE')):
        m=changed('restore_'+g)
        assert np.array_equal(m[i],cache['all'][i]) and np.array_equal(m[1-i],cache['main'][1-i])
    replay(HERE,'chromosomes',chromosomes())
    for method,expect in [('pool',(53,41,18)),('regularized',(46,37,17))]:
        z=[r for r in table('chromosomes') if r['method']==method and r['group']=='IA' and r['chrom']!='4']
        assert (sum(int(r['n']) for r in z),sum(int(r['intervals']) for r in z),
                sum(int(r['n'])>0 for r in z))==expect
    replay(HERE,'decisions',results())
    assert results()[-1]['value']=='unresolved'
    print('Frozen split, sample checks, rate equations, reserved summaries, recovery and decisions verified.')

if __name__=='__main__':
    main()
