"""Verify compact outputs. With --cache, reproduce every genotype-dependent result."""
from collections import Counter
from pathlib import Path
import argparse
import shutil
import sys
import tempfile

import numpy as np
import records
from records import ARRAYS, OUT, HERE, table, require, segments, roster, sources
# Prefer this study's summaries after loading the shared genotype reader.
sys.path.insert(0,str(HERE))
from reveal import locked
import summarize
from summarize import unpack, N
from figure import FIG,render


def audit_masks(w):
    m = table('metrics')
    details = {(r['array'],r['test'],int(r['row'])):r for r in m}
    require(len(details)==len(m),'Unique discovery rows')
    expected,passed = set(),set()
    for array in ARRAYS:
        n = N[array]
        screens = [r for r in table('screens') if r['array']==array]
        require([r['test'] for r in screens]==[k for k in w if k.startswith('S')],'Order')
        u,d,h = (unpack(screens,k,n) for k in ('opportunity','discovery','check'))
        require(not ((d&h)&~u).any(),'No pass without coverage')
        for i,r in enumerate(screens):
            key = r['test']
            ok = {}
            for prefix in ('d','h'):
                a,b,c = (int(r[prefix+'_'+z]) for z in ('joint','bad','forced'))
                require(b+c<=a<=int(r[prefix+'_sites']),key)
                ok[prefix] = c>=32 and b<=.025*a
            require([int(r[k]) for k in ('usable','testable','discovered','checked','passed')]==
                    [int(all(ok.values())),u[i].sum(),d[i].sum(),h[i].sum(),(d[i]&h[i]).sum()],key)
            continuous = 0
            for j in np.flatnonzero(d[i]):
                identity = array,key,int(j)
                expected.add(identity)
                x = details[identity]
                def test(prefix):
                    count,value,mean = [float(x[prefix+'_'+k]) for k in ('n','value','expected')]
                    return ok[prefix] and count>=32 and value<=max(1,.025*count) and mean>=4
                require(test('d'),identity)
                replicates = (test('h') and float(x['h_tv_n'])>=6 and
                              float(x['h_tv_value'])<float(x['h_tv_expected']))
                require(replicates==h[i,j] and int(x['passed'])==replicates,identity)
                both = replicates and all(int(x[k+'_n'])>=12 and
                     float(x[k+'_bad'])<float(x[k+'_expected']) for k in ('left','right'))
                require(int(x['continuous'])==both,(identity,'two halves'))
                continuous += int(both)
                if replicates:
                    passed.add(identity)
            require(int(r['continuous'])==continuous,key)
    require(expected==set(details),'All discoveries')
    hits = table('matches')
    require(len(hits)==len(passed) and passed=={(r['array'],r['test'],int(r['row'])) for r in hits},
            'All matches')
    for row in table('recurrence'):
        if row['scope']!='all':
            continue
        subset = [r for r in hits if r['array']==row['array'] and r['kind']==row['kind']]
        require(len({(r['row'],r['region']) for r in subset})==int(row['person_regions']),'Deduplication')
        require(len({r['row'] for r in subset})==int(row['unique_people']),'People')
    return hits


def audit_followup(hits):
    counts = Counter((r['array'],r['test']) for r in hits)
    tests = {(a,t):v for (a,t),v in counts.items() if v>=2}
    for t in set(r['test'] for r in hits):
        if all(counts[a,t] for a in ARRAYS):
            tests['both',t] = sum(counts[a,t] for a in ARRAYS)
    require(len(tests)==len(table('compatibility')),'All groups')
    for r in table('compatibility'):
        require(tests[r['series'],r['test']]==int(r['people']),'Joint group size')
        n,t,b,v = (int(r['extra_'+k]) for k in ('n','tv','bad','tv_bad'))
        require(0<=v<=b<=n<=int(r['all_n']) and v<=t<=n,'Extra markers')
        result = 'insufficient' if n<50 or t<10 else 'compatible' if b*100<=n and v<=1 else 'conflicting'
        require(result==r['verdict'],'Joint compatibility')
    for array in ARRAYS:
        a, = [r for r in table('halves') if r['array']==array and r['scope']=='all']
        b, = [r for r in table('recurrence') if r['array']==array and
              r['scope']=='all' and r['kind']=='window']
        require(a['observed']==b['person_regions'],'Same observed total')
        d = {int(r['matches']):int(r['draws']) for r in table('half_null') if r['array']==array}
        require(sum(d.values())==999 and min(d)==int(a['low']) and max(d)==int(a['high'])
                and abs(sum(k*v for k,v in d.items())/999-float(a['mean']))<=.00005 and
                (1+sum(v for k,v in d.items() if k>=int(a['observed'])))/1000==float(a['p']),
                'Reassignment distribution')
    # In the single Bray population, centering on that group or on the
    # whole eligible sample yields identical cemetery contrasts.
    direct = {r['test']:r for r in table('comparisons') if
              r['kind']=='cemeteries' and r['array']=='Bray'}
    for r in table('centered'):
        if r['comparison']=='cemeteries' and r['array']=='Bray':
            require(direct[r['test']][r['markers']+'_pp']==r['paired_pp'],'Bray centering')


def replay(cache):
    import followup,compatibility
    modules = [records]
    if cache:
        import freeze,arrays,blind,run,reveal,study
        modules += [freeze,arrays,blind,reveal,followup,compatibility,study]
    saved = [(m,k,getattr(m,k)) for m in modules for k in ('OUT','WORK') if hasattr(m,k)]
    with tempfile.TemporaryDirectory() as td:
        tmp = Path(td)
        path = tmp/'outputs'
        path.mkdir()
        seeds = ['inputs','locked']
        if not cache:
            seeds += [Path(r['file']).stem for r in table('locked')
                      if r['file'].endswith('.tsv') and r['file']!='outputs/inputs.tsv']
            seeds += ['labels','halves','half_null','centered','compatibility']
        for k in seeds:
            shutil.copyfile(OUT/(k+'.tsv'),path/(k+'.tsv'))
        try:
            for m,k,_ in saved:
                setattr(m,k,path if k=='OUT' else tmp/'work')
            if cache:
                run.main(cache)
                for row in table('locked'):
                    if row['file'].endswith('.tsv'):
                        require(records.digest(tmp/row['file'])==row['sha256'],row['file'])
                reveal.labels(cache)
            summarize.main()
            if cache:
                followup.follow(cache)
                compatibility.run(cache)
            else:
                followup.summarize_direct()
                compatibility.summaries()
            require(FIG.read_text(encoding='utf8')==render(),'Figure')
            require({p.name for p in path.glob('*.tsv')}=={p.name for p in OUT.glob('*.tsv')},'Outputs')
            for p in path.glob('*.tsv'):
                require(p.read_bytes()==(OUT/p.name).read_bytes(),p.name)
        finally:
            for m,k,value in saved:
                setattr(m,k,value)


def verify(cache):
    locked()
    t,_ = sources()
    require([{k:str(v) for k,v in r.items()} for r in segments(t)]==table('segments'),'Segment replay')
    require(roster(t)==[r['id'] for r in table('quality')],'Cemetery roster')
    require([int(r['row']) for r in table('labels')]==list(range(1449)),'Labels')
    require(len(table('recovery'))==24 and sum(int(r['passed']) for r in table('recovery'))==23,'Recovery')
    w = {r['test']:r for r in table('windows')}
    require(len(w)==309 and len(table('frozen'))==78,'Window counts')
    for r in w.values():
        s = w[r['segment']]
        require(int(s['start_bp'])<=int(r['start_bp'])<int(r['end_bp'])<=int(s['end_bp']),'Coordinates')
        if r['kind']=='window':
            require(abs(float(r['end_cm'])-float(r['start_cm'])-8)<1e-5,'Window length')
    audit_followup(audit_masks(w))
    replay(cache)
    print('Verified 54 spans, 39 regions, 231 windows, 24 selected controls, masks, thresholds, '
          'comparisons, shuffles and figure.')
    if cache:
        print('All scores and tables reproduced byte for byte from the public cache.')


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--cache',type=Path)
    verify(parser.parse_args().cache)
