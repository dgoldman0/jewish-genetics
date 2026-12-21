"""Check the compact tables locally, with an optional readback of all pinned Git sources."""
from argparse import ArgumentParser
from collections import Counter
from hashlib import sha256
from itertools import product
from math import isfinite

from stage import HERE, OUT, BASE, TOOL, PLAN, IDS, TRAIN, RESERVED, check, digest, read, stage
from models import (MODELS, NAMES, GROUPS, OBSERVED, ORIGIN, best, catalogue, contrasts, decide)
from power import DRAWS, summarize, trial
from assess import table, MAPS, assessment

BUNDLE = 'b6729ae6b1d2d34dec230c15733319ccc59abda403a80d6a1de70209e63b77d4'
ADDENDUM = 'ef74f1f3b12fef7d219d31b32194b3e748dc988f7c835b72a22241ad8b4e8496'
FREEZE = 'fde35e307c7b676e74c62842e0b5752941f4233cc4d3ce86f802d8cf7487b7fd'
PANELS = ('erfurt','capture')
SIZES = ('sites','all_four','with_son','with_mother','with_daughter')


def index(name,*keys):
    rows = table(name)
    out = {tuple(r[k] for k in keys):r for r in rows}
    check(len(rows)==len(out),name+' duplicates')
    return out


def strings(rows):
    return [{k:str(v) for k,v in r.items()} for r in rows]


def near(a,b):
    return abs(float(a)-float(b))<1.e-6


def scores(r):
    s = {k:float(r[k]) for k in NAMES}
    check(s[ORIGIN]==0 and all(map(isfinite,s.values())),'reference family')
    return s


def metadata(sources):
    checks = ''.join(f'{digest(p)}  outputs/{p.name}\n' for p in sorted(OUT.glob('*.tsv')))
    check(sha256(checks.encode()).hexdigest()==BUNDLE,'table bundle')
    for p,v in [('DESIGN.md',PLAN),('SENSITIVITY.md',ADDENDUM),('outputs/choices.tsv',FREEZE)]:
        check(digest(HERE/p)==v,p)
    items = table('inputs')
    check(len(items)==len(index('inputs','key'))==24 and
          all(len(r['sha256'])==64 and int(r['size_bytes'])>0 for r in items),'manifest')
    check(sum(BASE in r['accession'] for r in items)==8 and
          sum(TOOL in r['accession'] for r in items)==14,'pinned versions')
    if sources:
        check(stage()==items,'source readback')
    people = table('people')
    check(len(index('people','id'))==33 and tuple(r['id'] for r in people[:4])==IDS,'Erfurt records')
    check(tuple(r['role'] for r in people[:4])==OBSERVED and
          [r['grave'] for r in people[:4]]==['50','19','51','45'] and
          [r['age'] for r in people[:4]]==['14-17','40-50','10-13','50+'] and
          all(r['assay']=='1240k' and r['build']=='GRCh37' and r['exclude']=='none' and
              r['release']=='Pass' for r in people[:4]),'four public records')
    check([r['subgroup'] for r in people[:4]]==['Erfurt-EU']*3+['Erfurt-ME'],'groups')
    refs = [r for r in people if r['role']=='reference']
    check(len(refs)==26 and sum(r['assay']=='1240k' for r in refs)==19,'reference sets')
    peers = {r['id']:r['subgroup'] for r in refs if r['assay']=='1240k' and int(r['snps1240k'])>=400000}
    check(Counter(peers.values())=={'Erfurt-ME':5,'Erfurt-EU':4} and
          set(peers)=={r['id'] for r in people if r['control']=='1'},'matched set')
    histories = list(catalogue(people[:4]))
    check(table('histories')==strings(histories) and len(histories)==18 and
          sum(r['states'] for r in histories)==3956,'feasible explicit pedigrees')
    return peers


def total(row,pieces):
    for k in SIZES+tuple(NAMES):
        check(near(row[k],sum(float(x[k]) for x in pieces)),('chromosome sum',k))


def training():
    grids = index('grids','split','panel')
    check([(int(r['all_sites']),int(r['tv_sites'])) for r in grids.values()]==
          [(26484,9694),(3686,690),(24076,9871),(886,174),(5954,2361)],'selection')
    train = index('training','panel','markers','chrom')
    choices = index('choices','panel','markers')
    drops = index('omissions','panel','markers','omitted')
    check(len(train)==80 and len(drops)==76 and len(choices)==4,'training shape')
    for panel,mode in product(PANELS,MAPS):
        key = (panel,mode)
        t = train[key+('total',)]
        s = scores(t)
        check(t['sites']==grids['train',panel][mode+'_sites'],'training grid')
        total(t,[train[key+(str(c),)] for c in TRAIN])
        expected = dict(**decide(s),**{g:best(s,g) for g in GROUPS})
        check(all(choices[key][k]==v for k,v in expected.items()),'frozen training decision')
        for c in TRAIN:
            piece = scores(train[key+(str(c),)])
            reduced = {k:s[k]-piece[k] for k in NAMES}
            drop = drops[key+(str(c),)]
            check(all(drop[k]==v for k,v in decide(reduced).items()) and
                  all(near(drop[g],v) for g,v in contrasts(reduced).items()),('drop',panel,mode,c))
    for name in ('masked','influence'):
        h = index(name,'markers','hidden')
        for mode in MAPS:
            check(all(near(h[mode,'woman'][k],0) for k in NAMES[1:15]),'woman masked')
            check(all(near(h[mode,'mother'][a],h[mode,'mother'][b])
                      for a,b in zip(NAMES[1:8],NAMES[8:15])),'parental symmetry')
            if name=='influence':
                check(all(near(h[mode,'none'][k],train['erfurt',mode,'12'][k]) for k in NAMES),'chr12')
                check(all(near(h[mode,'son,daughter'][k],0) for k in NAMES[1:8]),'children hidden')
    return choices,grids


def reserved(choices,grids):
    raw = index('reserved','markers','region')
    predictions = index('predictions','markers','region')
    check(raw.keys()==predictions.keys() and len(raw)==16,'reserved rows')
    bounds = {'W0006':(1,10931058,16851440),'W0007':(1,12779586,18573022),
              'W0200':(4,35766983,47207808),'old_365':(5,77606215,89205706)}
    for mode in MAPS:
        t = raw[mode,'combined']
        total(t,[raw[mode,'chr'+str(c)] for c in RESERVED])
        check(t['sites']==grids['reserved','erfurt'][mode+'_sites'],'reserved grid')
        for name,x in bounds.items():
            check(tuple(int(raw[mode,name][k]) for k in ('chrom','start_bp','end_bp'))==x,name)
    for key,r in predictions.items():
        pick = choices['erfurt',key[0]]
        check(all(r[k]==raw[key][k] for k in SIZES) and
              all(r[g]==raw[key][pick[g]] for g in ('lead',*GROUPS)),'prediction without refit')


def controls(peers):
    for prefix in ('','sensitivity_'):
        raw = index(prefix+'matched','peer','markers','target')
        pairs = index(prefix+'controls','peer','markers')
        check(len(raw)==36 and len(pairs)==18,'control rows')
        for k,mode in product(peers,MAPS):
            a,b = [raw[k,mode,t] for t in (IDS[-1],k)]
            r = pairs[k,mode]
            check(peers[k]==r['subgroup'] and all(a[t]==b[t] for t in (*SIZES,'indices_sha256')),'match')
            for label,obs in [('grave45',a),('peer',b)]:
                s = scores(obs)
                dec = decide(s)
                v = contrasts(s)
                check(all(r[label+'_'+j]==dec[j] for j in ('lead','resolved')),'control decision')
                for g in GROUPS[1:]:
                    check(near(r[g+'_'+label],v[g]-v['outside']),'control score')
            for g in GROUPS[1:]:
                check(near(r[g+'_delta'],float(r[g+'_grave45'])-float(r[g+'_peer'])),'control difference')
    extra = index('sensitivity','split','panel','markers')
    check(len(extra)==6 and all(int(r['peers'])==(25 if r['panel']=='erfurt' else 18)
                                 for r in extra.values()),'additional exclusion')
    for mode in MAPS:
        check(decide(scores(extra['train','erfurt',mode]))['resolved']==
              ('maternal' if mode=='all' else 'open'),'additional fit')


def simulations():
    rows = table('trials')
    for r in rows:
        s = scores(r)
        expected = trial(r['truth'],int(r['draw']),r['markers'],s,decide(s))
        check(strings([expected])[0]==r,'replicate decision')
    p = list(summarize(rows))
    check(len(rows)==2*18*DRAWS and strings(p)==table('power'),'power')
    check(sum(r['joint_wrong'] for r in p if r['group']=='outside')==0,'no-link controls')
    a = list(assessment())
    check(strings(a)==table('assessment') and all(not r['side_pass'] and
          r['assigned_degree']=='open' for r in a),'side and degree')


if __name__=='__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--sources',action='store_true',help='also read the two pinned Git trees')
    args = parser.parse_args()
    controls(metadata(args.sources))
    reserved(*training())
    simulations()
    print('Verified 18 histories, 76 omissions, 16 reserved rows, two sets of 9 controls and 576 families.')
    print('No side or degree passed.'+(' Git inputs matched.' if args.sources else ''))
