"""Audit the Erfurt tables with the Python standard library. Optionally restage Git sources."""
from argparse import ArgumentParser
from collections import Counter
from hashlib import sha256
from itertools import product
from math import isclose

from stage import HERE, OUT, PLAN, IDS, FULL, HALF, check, digest, read, stage
from package import SUPPLEMENT, package

BUNDLE = '430973bb42f7ba992fdcf9a6738e57bafd013e70f7b681ed0c81aaa9b8966036'
PANELS = ('erfurt','capture')
MAPS = ('all','legacy','revised')
VIEWS = ('direct','arms','joint')


def table(name):
    return read(OUT/(name+'.tsv'))


def index(name,*keys):
    rows = table(name)
    lookup = {tuple(r[k] for k in keys):r for r in rows}
    check(len(lookup)==len(rows), (name,'duplicates'))
    return lookup


def close(x,y):
    return isclose(float(x),float(y),rel_tol=0,abs_tol=1e-6)


def inputs(sources):
    check(digest(HERE/'DESIGN.md')==PLAN and digest(HERE/'SUPPLEMENT.md')==SUPPLEMENT,'plans')
    hashes = ''.join(f'{digest(p)}  outputs/{p.name}\n' for p in sorted(OUT.glob('*.tsv')))
    check(sha256(hashes.encode()).hexdigest()==BUNDLE,'output bundle')
    check(len(index('inputs','key'))==37 and len(index('package','key'))==12,'input count')
    if sources:
        check(stage()==table('inputs') and package()==table('package'),'Git source revisions')
    people = table('people')
    check(len(index('people','id'))==33 and all(r['build']=='GRCh37' and
          r['release']=='Pass' for r in people),'public records')
    for person,role,age,date in zip(IDS,('son','mother','daughter'),('14-17','40-50','10-13'),
                                    ('1288-1389','1297-1395','1282-1389'),strict=True):
        r, = [p for p in people if p['role']==role]
        check((r['id'],r['age'],r['date'].split()[0],r['assay'],r['exclude']) ==
              (person,age,date,'1240k','none'),role)
    refs = [r for r in people if r['role']=='reference']
    check(Counter(r['assay'] for r in refs)=={'1240k':21,'1240k,Twist1.4M':4,'Shotgun':3}
          and all(r['id'] not in IDS and r['exclude']=='none' for r in refs),'reference people')
    check([(r['mode'],r['hidden'],r['via'],r['count']) for r in table('search')] ==
          [('segments','-'.join(IDS[::2]),'none','0'),('families','-'.join(IDS[::2]),IDS[1],'1')],
          'hidden relationship')


def scores():
    models = table('models')
    names = {r['model'] for r in models}
    check(len(names)==len(models)==70 and
          {r['model'] for r in models if r['feasible']=='1'}=={FULL,HALF},'templates')
    check(all(int(r['feasible'])==int(all(r[k]=='1' for k in ('dates','roles','sex')))
              for r in models),'constraints')
    maps = index('maps','panel')
    fits = index('scores','panel','map','view','model')
    summary = index('comparison','panel','map','view')
    check(set(summary)==set(product(PANELS,MAPS,VIEWS)) and len(fits)==1260,'comparison count')
    for (panel,tag,view),r in summary.items():
        spec = maps[panel,]
        check(spec['spacing_cm']=='0.05' and spec['selection']=='transversions_before_spacing'
              and int(spec['peers'])==(28 if panel=='erfurt' else 21),'marker policy')
        expected = {name:fits[panel,tag,view,name] for name in names}
        values = {k:float(v['log_ratio']) for k,v in expected.items()}
        top = max(values.values())
        winners = sorted(k for k,v in values.items() if top-v<=.00001)
        check(','.join(winners)==r['unrestricted'] and values['unrelated']==0,'ranking')
        for k,row in expected.items():
            check(close(row['loss'],top-values[k]) and int(row['best'])==int(k in winners),k)
        delta = values[FULL]-values[HALF]
        choice = 'full' if delta>2 else 'half' if delta < -2 else 'both'
        check(close(delta,r['difference']) and choice==r['retained'] and
              close(values[FULL],r['full']) and close(values[HALF],r['half']),'fit')
        sites,ab,bc,ac = (int(r[k]) for k in ('sites','ab','bc','ac'))
        if view=='direct':
            check(ab==bc==0 and sites==ac==int(summary[panel,tag,'joint']['ac']),'children')
        elif view=='arms':
            check(ac==0 and ab+bc==sites and delta==0,'disjoint')
        else:
            check(sites==int(spec[dict(all='all_sites',legacy='tv_in_all',revised='tv_sites')[tag]])
                  and delta>0,'selection')
            if panel=='erfurt':
                check(winners==[FULL] and choice=='full','primary preference')
            else:
                check(choice=='both' and winners==[FULL if tag=='all' else 'siblings'],'sensitivity')
    return summary


def checks(summary):
    omit = index('omissions','map','omitted')
    check(len(omit)==66,'deletion count')
    fixed = index('fixed','map')
    for tag in MAPS:
        primary,small = (summary[p,tag,'joint'] for p in PANELS)
        rows = [omit[tag,str(i)] for i in range(1,23)]
        check(sum(int(r['sites']) for r in rows)==int(primary['sites']) and
              all(int(r['sites'])>0 and r['retained']=='full' and float(r['difference'])>2 and
                  close(float(r['difference'])+float(r['alone']),primary['difference']) for r in rows),
              'omit one chromosome')
        r = fixed[tag,]
        mid = float(r['restricted_map_wide_counts'])
        check(r['wide']==primary['difference'] and r['restricted']==small['difference'] and
              r['restricted_sites']==small['sites'] and 0<mid<2 and
              close(float(r['wide'])+float(r['change_sites']),mid) and
              close(mid+float(r['change_counts']),r['restricted']),'fixed sites')
    replay = index('replay','panel')
    for panel,status in zip(PANELS,('consistent_rank_only','marker_disagreement'),strict=True):
        r = replay[panel,]
        check(int(r['maps'])*int(r['templates'])*int(r['views'])==int(r['scores'])==420
              and float(r['max_error'])==0 and r['winners_equal']=='1' and
              r['joint_status']==status,'separate package')


def simulation(prefix,base):
    rows = table(prefix+'trials')
    metrics = index(prefix+'power','map','truth')
    check(len(rows)==512 and len(metrics)==6,'simulation size')
    for truth,first in [('half',base),('full',base+1000)]:
        group = [r for r in rows if r['truth']==truth]
        check(sorted(int(r['seed']) for r in group)==list(range(first,first+256)),'seeds')
        for tag in MAPS:
            signed = [float(r[tag])*(1 if truth=='full' else -1) for r in group]
            expected = (256,sum(v>.00001 for v in signed),sum(v>2 for v in signed),
                        sum(abs(v)<=2 for v in signed),sum(v<-2 for v in signed))
            check(expected==tuple(int(metrics[tag,truth][k]) for k in
                                  ('n','first','correct','ambiguous','wrong')), (prefix,tag,truth))
    if not prefix:
        def right(r,tag):
            return float(r[tag])*(1 if r['truth']=='full' else -1)>2
        check(Counter((right(r,'legacy'),right(r,'revised')) for r in rows)==
              {(True,True):411,(False,True):72,(True,False):3,(False,False):26},'paired recovery')


if __name__=='__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--sources',action='store_true',help='compare both ledgers with local Git objects')
    inputs(parser.parse_args().sources)
    checks(scores())
    simulation('',190000)
    simulation('capture_',200000)
    print('Verified the hidden search, 70 histories, 1,260 scores, 66 omissions, '
          '1,024 simulated families, three fixed-site checks and 840 package scores.')
