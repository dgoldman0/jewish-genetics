"""Verify the public marker counts, network comparison and calibration outcomes."""
import itertools
import numpy as np
from locus import HERE,OUT,WORK,PAIR,PREV,SEEDS,read,digest,LABELS
from public import audit,replay
from analyze import calculate,table,share
from markers import forced,minimum,score

def check_phasing():
    a=np.array([[0,1,1,2,0,3,0]])
    b=np.array([[1,1,2,2,2,0,3]])
    alleles,both,op=forced(a,b)
    assert alleles.tolist()==[[0,-1,1,1,-1,-1,-1]] and op.sum()==1 and both.sum()==5
    m=np.eye(4,dtype=bool)[[0,1,3,0]].T[None]
    assert minimum(m,np.ones((1,4),bool))[0]==4
    assert minimum(m,np.array([[True,False,False,True]]))[0]==0
    for name in ('phasing','third_phase'):
        rows=table(name)
        assert len(rows)==6
        for r in rows:
            dest=WORK/('run_{side}_{seed}.npy' if name=='phasing' else 'third_{array}_{seed}.npy').format(**r)
            assert len(bytes.fromhex(r['calls_sha256']))==32
            if dest.exists():
                assert digest(dest)==r['calls_sha256']
    if (WORK/'data.npz').exists():
        d=dict(np.load(WORK/'data.npz'))
        records=[]
        for rep,seeds in enumerate(zip(*SEEDS)):
            calls=[np.load(WORK/f'run_{i}_{s}.npy') for i,s in enumerate(seeds)]
            records.extend(score(d,calls,rep+1))
        replay(HERE,'copies',records)
    rows=table('copies')
    assert len(rows)==579
    for r in rows:
        assert LABELS[int(r['trial'])]==r['kind'] and 1<=int(r['rep'])<=3
        ok=float(r['match'])>=.95 and float(r['margin'])>0 and min(float(r['q'+str(i)]) for i in range(1,5))>=.9
        assert ok==share(r)

def main():
    audit(HERE)
    check_phasing()
    rows=table('markers')
    for r in rows:
        assert int(r['n'])>=int(r['called'])==sum(int(r[k]) for k in ('conflict','resolved','unknown'))
    for label,expected in [('all',[1720,1700,0,1460]),('tv',[307,303,0,256])]:
        assert [sum(int(r[k]) for r in rows if r['sites']==label) for k in ('n','called','conflict','resolved')]==expected
    assert len(table('locations'))==438 and all(r['kg']=='True' for r in table('locations'))
    assert len(table('carriers'))==3*(1772+467)
    for r in table('carriers')+table('trials'):
        n,t,c=[int(r[k]) for k in ('typed','tv','check')]
        covered=n>=80 and t>=10 and c>=25 and n*100>=int(r['forced'])*95
        valid=covered and int(r['conflict'])*100<=n and int(r['tv_conflict'])<=1 and int(r['check_conflict'])*100<=2*c
        assert (r['covered']=='True')==covered==(int(r['tested'])>0)
        assert share(r)==valid==(int(r['hits'])>0)
    def ix(r):
        return (r['array'],r['index'])
    windows=table('windows')
    carrier=[r for r in table('carriers') if r['scope']=='window' and share(r)]
    thirds=[r for r in table('third') if r['kind']=='observed']
    assert set(map(ix,carrier))==set(map(ix,thirds))==set(map(ix,windows)) and len(thirds)==12
    for r in carrier:
        w=[t for t in windows if ix(r)==ix(t)]
        chosen,=[t for t in w if t['chosen']=='True']
        assert len(w)==int(r['hits']) and float(chosen['start_cm'])==float(r['best'][3:])
    for r in table('third'):
        assert share(r)==(int(r['seed_passes'])==3 and r['genotype']=='True')
    six=[r for r in thirds if share(r)]
    assert len(six)==6 and all(r['array']=='Bray' for r in six)
    focus=table('unused')[0]
    assert focus['indices'].split(',')==[r['index'] for r in six]
    assert float(focus['end_cm'])==min(float(r['end_cm']) for r in six)
    assert float(focus['start_cm'])==max(float(r['start_cm']) for r in six)
    assert int(focus['bad'])==0 and int(focus['n'])==463 and int(focus['tv'])==91
    pairs=[r for r in table('unused') if r['group']=='pair']
    assert len(pairs)==25 and sum(map(share,pairs))==21
    for r in table('unused'):
        assert share(r)==(int(r['n'])>=50 and int(r['tv'])>=10 and int(r['tv_bad'])<=1
                          and int(r['bad'])*100<=int(r['n']))
    assert int(table('random_groups')[0]['at_most'])==0
    assert [(r['called'],r['bad']) for r in table('joint')]==[('66','0'),('11','0')]
    scores=[float(r['score']) for r in table('similarity')]
    assert len(scores)==15 and len(table('discordance'))==12
    for f,r in zip((np.mean,np.max),table('relatedness')):
        assert np.isclose(f(scores),float(r['value'])) and int(r['at_least'])>.05*int(r['n'])
    for r in table('discordance'):
        assert np.isclose(int(r['discordant'])/int(r['n']),float(r['rate']))
    def identity(a,b,r):
        return (*sorted([int(a),int(b)]),*[r[k] for k in ('chrom','start_bp','end_bp','cm','unused','opposite')])
    previous=sorted(identity(r['left'],r['right'],r) for r in read(PREV/'outputs/segments.tsv')
                    if r['method']=='pool' and r['group'] in ('IA','II','AA') and share(r))
    current=sorted(identity(r['i'],r['j'],r) for r in table('edges') if r['panel_j'] in ('Italy','Ashkenazi'))
    assert previous==current and len(current)==196
    for r in table('edges'):
        assert int(r['unused'])>=75 and int(r['opposite'])*100<=int(r['unused']) and float(r['cm'])>=8
    for k,data in calculate().items():
        replay(HERE,k,data)
    print('Chromosome 4 marker grids, phased controls, candidate screens and 180 network comparisons verified.')

if __name__=='__main__':
    main()
