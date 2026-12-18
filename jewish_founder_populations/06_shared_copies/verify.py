"""Audit the reconstruction records and independently recompute the registered decisions."""
from collections import Counter
from math import isclose
from config import CASES,SEEDS,SCENARIOS,REPS,HERE,WORK,OUT,NETWORK,read,digest
from public import audit,replay
from analyze import calculate

def check_marker_file(p,summary):
    rows=read(p)
    assert len(rows)==int(summary['positions']) and digest(p)==summary['sha256']
    c=int(summary['chrom'])
    k,_,_,lo,hi,seg=CASES[c]
    positions=[int(r['bp']) for r in rows]
    assert sorted(set(positions))==positions and lo<=min(positions)<=max(positions)<=hi
    status=Counter(r['status'] for r in rows)
    totals=next(r for r in read(OUT/'reconstruction.tsv') if int(r['chrom'])==c and r['grid']=='all')
    assert int(totals['forced'])==status['forced']
    assert int(totals['inferred'])==status['inferred']
    assert int(totals['ambiguous'])==status['ambiguous']+status['inferred']
    for r in rows:
        if r['status']=='missing':
            continue
        options=set(r['ref']+r['alt'])
        assert len(options)==2 and options<=set('ACGT')
        for label in ('italian','ashkenazi'):
            gt=[sorted(r[label+'_'+str(i)].split('|')) for i in (1,2,3)]
            assert gt[0]==gt[1]==gt[2] and set(gt[0])<=options
            if r['status'] in ('forced','inferred'):
                assert sorted([r['shared_candidate'],r[label+'_other']])==gt[0]
            else:
                assert r['shared_candidate']=='.'
        shared=set(r['italian_1'].split('|'))&set(r['ashkenazi_1'].split('|'))
        assert len(shared)==dict(forced=1,inferred=2,ambiguous=2,conflict=0)[r['status']]
        if r['status']=='forced':
            assert shared=={r['shared_candidate']}
    for t in read(OUT/'fixed.tsv'):
        if int(t['chrom'])!=c:
            continue
        def selected(r):
            if r['status']=='missing' or float(r['gp'])<.9:
                return False
            g=t['grid']
            if g=='train':
                return r['grid']=='discovery'
            if r['grid']=='discovery':
                return False
            if g=='strict':
                return float(r['gp'])>=.99
            if g=='tv':
                return r['alt']+r['ref'] in ('GT','TG','AC','CA')
            return g=='test' or r['grid']==g
        keep=[r for r in rows if selected(r)]
        assert len(keep)==int(t['n'])
        hits=0
        for r in keep:
            triple=''.join(r[key].split('|')[int(bit)] for key,bit in
                           zip(['italian_'+t['run'],'ashkenazi_'+t['run'],'erfurt'],t['copies']))
            assert triple==r['triple_'+t['run']]
            hits+=len(set(triple))==1
        assert hits==int(t['identical'])

def verify():
    audit(HERE)
    old=read(NETWORK/'outputs/observed.tsv')
    for r in read(OUT/'alignment.tsv'):
        c=int(r['chrom'])
        k,ital,ash,lo,hi,seg=CASES[c]
        hit,=[v for v in old if int(v['segment'])==seg]
        assert [r['italian'],r['ashkenazi'],r['burial']]==[ital,ash,k]
        assert int(hit['start_bp'])==lo==int(r['lo']) and int(hit['end_bp'])==hi==int(r['hi'])
        assert sum(int(r[t]) for t in ['discovery','earlier','new'])==int(r['called'])
    assert all(int(r['earlier'])==int(r['retained'])+int(r['absent_from_reference']) for r in read(OUT/'coverage.tsv'))
    runs=read(OUT/'phasing.tsv')
    assert len(runs)==12
    for r in runs:
        assert int(r['seed']) in SEEDS[int(r['side'])] and int(r['subjects'])==1773+REPS
        p=WORK/('run_{chrom}_{side}_{seed}.npy'.format(**r))
        if p.is_file():
            assert digest(p)==r['calls_sha256']
    tables=calculate()
    for key,rows in tables.items():
        replay(HERE,key,rows)
    combos=read(OUT/'copies.tsv')
    assert len(combos)==2*3*6*8
    for c in CASES:
        for i in (1,2,3):
            block=[r for r in combos if int(r['chrom'])==c and int(r['run'])==i]
            train=[r for r in block if r['grid']=='train']
            assert [r['copies'] for r in train]==[f'{j:03b}' for j in range(8)]
            best=max(train,key=lambda r:int(r['identical']))
            assert all((r['chosen']=='True')==(r['copies']==best['copies']) for r in block)
            for r in block:
                assert 0<=int(r['identical'])<=int(r['markers'])
    scores=read(OUT/'direct.tsv')
    for r in scores:
        match=next(z for z in scores if z['chrom']==r['chrom'] and z['grid']==r['grid'] and z['model']=='shared')
        assert isclose(float(match['log_score'])-float(r['log_score']),float(r['shared_minus_model']),abs_tol=2e-8)
    controls=read(OUT/'controls.tsv')
    assert len(controls)==len(CASES)*len(SCENARIOS)*2*REPS
    for r in read(OUT/'recovery.tsv'):
        keep=[v for v in controls if all(r[k]==v[k] for k in ('chrom','method','scenario'))]
        assert len(keep)==REPS and [int(v['rep']) for v in keep]==list(range(REPS))
        assert sum(int(v['passed']) for v in keep)==int(r['accepted'])
    count=0
    for r in read(OUT/'files.tsv'):
        p=WORK/r['file']
        assert p.name=='chr'+r['chrom']+'_reconstruction.tsv' and p.resolve().parent==WORK
        if p.exists():
            check_marker_file(p,r)
            count+=1
    print(f'Copy assignments, observed scores and known-copy calibration verified. {count}/2 marker files replayed.')

if __name__=='__main__':
    verify()
