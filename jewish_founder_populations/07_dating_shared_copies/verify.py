"""Audit public inputs, allele contrasts, simulation probabilities and dating decisions."""
from math import isclose
import numpy as np
from study import HERE,WORK,OUT,PRE,CASES,DATES,OFFSET,read,load,ROOT,EAST,IMP
from public import audit,replay,digest
from lengths import SCENARIOS,segments,experiment,matrix,DRAWS
from flanks import scan
from analyze import evaluate,classify

def comparison():
    assays=[r for r in read(EAST/'outputs/aadr.tsv') if r['id'] in ('I13864.AG','I13865.AG','I14738.AG','I14738.SG')]
    replay(HERE,'assays',assays)
    assert all(r['date']=='1250-1400 CE' and r['assessment']=='Pass' for r in assays)
    links=read(OUT/'overlap.tsv')
    assert len(links)==1 and links[0] in read(IMP/'outputs/ancibd_segments.tsv')
    link=links[0]
    assert link['ch']=='5' and {link['iid1'],link['iid2']}=={'I14738.AG','I13864.AG'}
    assert int(link['start_bp'])<CASES[5][3]<CASES[5][4]<int(link['end_bp'])
    rows=read(OUT/'comparison.tsv')
    assert len(rows)==48
    for assay in ('capture','shotgun','imputed_homozygote'):
        for cutoff in ('0.9','0.99'):
            group={r['grid']:r for r in rows if r['assay']==assay and r['min_gp']==cutoff}
            assert len(group)==8
            for r in group.values():
                n=int(r['compared'])
                assert n==int(r['proposed'])+int(r['opposite'])<=int(r['informative'])
                assert min(int(r['proposed']),int(r['opposite']))>=0
            for k in ('informative','compared','proposed','opposite'):
                assert sum(int(group['quarter'+str(j)][k]) for j in range(1,5))==int(group['all'][k])
                assert int(group['new_tv'][k])<=min(int(group['tv'][k]),int(group['new'][k]))
    replay(HERE,'lengths',segments())
    entries=read(OUT/'flanks.tsv')
    assert len(entries)==8
    for r in entries:
        c=int(r['chrom'])
        assert int(r['left_bp'])<CASES[c][3]<CASES[c][4]<int(r['right_bp'])
        assert isclose(float(r['right_cm'])-float(r['left_cm']),float(r['width_cm']),abs_tol=1e-6)
        assert (r['bounded']=='True')==('censored' not in (r['left_pair'],r['right_pair']))
    if all((WORK/f'chr{c}.npz').exists() for c in CASES):
        fresh=[]
        for c in CASES:
            with np.load(WORK/f'chr{c}.npz') as x:
                fresh.extend(scan(c,load(c),x['gt'],x['gp']))
        replay(HERE,'flanks',fresh)

def controls():
    perfect=np.tile(((2000-np.array(DATES))/28)[:,None],(1,4))
    for mode in ('direct','trained'):
        assert np.allclose(classify(perfect,mode),np.eye(4))
    assert np.allclose(classify(np.ones_like(perfect),'trained'),.25)
    trials=read(OUT/'genealogies.tsv')
    assert len(trials)==len({(q['chrom'],q['phase'],q['year_ce'],q['replicate']) for q in trials})==262
    for q in trials:
        assert 300<int(q['relate_markers'])<=int(q['coalnn_markers'])
        assert float(q['relate_gen'])>=OFFSET-.01 and float(q['coalnn_gen'])>0
    ideal=[q for q in trials if q['phase']=='ideal']
    assert len(ideal)==128 and sum(float(q['relate_gen'])>(2000-300)/28 for q in ideal)==118
    assert all(float(q['coalnn_gen'])<OFFSET for q in ideal)
    for name,expected in [('recovery',64),('length_recovery',len(SCENARIOS)*4)]:
        rows=read(OUT/(name+'.tsv'))
        assert len(rows)==expected
        for q in rows:
            p=[float(q['call_'+str(k)]) for k in DATES]
            assert min(p)>=0 and isclose(sum(p),1,abs_tol=1e-9)
            assert float(q['correct'])==float(q['call_'+q['year_ce']])
    for name in ('length_binary','binary'):
        for r in read(OUT/(name+'.tsv')):
            assert isclose(float(r['accuracy']),(float(r['earlier'])+float(r['later']))/2)
    s=read(OUT/'selection.tsv')
    fit=read(OUT/'fit.tsv')
    assert len(fit)==2*len(s)==8*len(SCENARIOS)
    for r in s:
        assert int(r['draws'])==DRAWS and abs(float(r['normalization'])-1)<.035
        assert 0<float(r['selection'])<1 and 100<float(r['effective_n'])<=DRAWS
    for r in fit:
        assert all(0<=float(r[k])<=1+1e-12 for k in ('gap_tail','tail_overlap','kernel'))
        if r['scenario']=='exact':
            assert int(r['gap_hits'])==0
    for name in SCENARIOS:
        scores={int(r['year_ce']):float(r['kernel']) for r in fit if r['scenario']==name and r['chrom']=='15'}
        assert min(scores[y] for y in DATES[:2])>max(scores[y] for y in DATES[2:])
    # Replay all simulations where staged, otherwise the primary model.
    lim=len(SCENARIOS) if (WORK/'relate/bin/Relate').exists() else 1
    for i,name in enumerate(list(SCENARIOS)[:lim]):
        a,b,p,q=experiment(name,i,list(segments()))
        for file,items in [('selection',a),('fit',b),('length_recovery',list(matrix('both','length',name,p,DRAWS)))]:
            stored=[r for r in read(OUT/(file+'.tsv')) if r.get('scenario',r.get('setting'))==name]
            for u,v in zip(items,stored,strict=True):
                for k,x in u.items():
                    if isinstance(x,str):
                        assert x==v[k]
                    else:
                        assert np.isclose(x,float(v[k]),atol=1e-10,rtol=1e-8)
        binary=read(OUT/'length_binary.tsv')[i]
        assert np.allclose(q.diagonal(),[float(binary[k]) for k in ('earlier','later')])
    print(f'Replayed {lim} length settings and checked 262 genealogy runs.')
    for k,rows in evaluate().items():
        replay(HERE,k,rows)

def variants():
    age=read(OUT/'ages.tsv')
    roster=read(OUT/'variants.tsv')
    hashes=read(OUT/'replication.tsv')
    assert len(hashes)==3
    for h in hashes:
        assert h['seed']=='1907' and h['threads']=='1' and h['extra_workers']=='0'
        for kind in ('sites','pairs'):
            sig=h[kind+'_sha256']
            assert len(bytes.fromhex(sig))==32
            if (WORK/'geva_seeded/geva_v1beta').exists():
                for run in ('age','repeat'):
                    assert digest(WORK/f"geva_runs/{h['dataset']}_{run}.{kind}.txt")==sig
    assert len(age)==18 and len(roster)==3 and {q['dataset'] for q in hashes}=={q['dataset'] for q in roster}
    for v in roster:
        name=v['dataset']
        assert 4<=int(v['copies'])<.10*int(v['chromosomes']) and v['ancestral']!=v['derived']
        values=[q for q in age if q['dataset']==name]
        assert {(r['clock'],r['filtered']) for r in values}=={(a,b) for a in 'MRJ' for b in '01'}
        assert len({r['cm'] for r in values})==1 and float(values[0]['cm'])>0
        assert all(int(q['concordant'])>0 and int(q['discordant'])>0 and float(q['median_gen'])>0 for q in values)
        if name=='control':
            joint,=[r for r in values if r['clock']=='J' and r['filtered']=='1']
            assert round(float(v['known_gen']))==2276 and round(float(joint['median_gen']))==4282
            continue
        c=int(name[3:])
        assert int(v['eligible'])==4
        assert CASES[c][3]<int(v['bp'])<CASES[c][4]
        p=PRE/f'work/chr{c}_conditional.tsv'
        if p.exists():
            row,=[r for r in read(p) if r['bp']==v['bp']]
            assert row['common_if_shared']==v['derived'] and row['status']=='fixed'
            assert abs(float(row['cm'])-float(values[0]['cm']))<.0001
        if (WORK/f'chr{c}.aa.tsv').exists():
            a,=[r for r in read(WORK/f'chr{c}.aa.tsv') if r['bp']==v['bp'] and r['id']==v['variant']]
            assert a['aa']==a['ref']==v['ancestral'] and a['alt']==v['derived']
            raw=(WORK/f'geva_runs/{name}_age.sites.txt').read_text().splitlines()[1:]
            for q,line in zip(values,raw,strict=True):
                assert [q[k] for k in ('marker','clock','filtered','concordant','discordant','mean_gen','mode_gen','median_gen')]==line.split()

if __name__=='__main__':
    audit(HERE)
    comparison()
    controls()
    variants()
    print('Checked both loci, the additional Erfurt comparison, allele ages and date decisions.')
