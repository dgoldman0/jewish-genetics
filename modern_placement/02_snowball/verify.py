"""Audit the compact records locally. Optionally replay scoring from the public cache."""
import argparse
from collections import Counter
from pathlib import Path
from shutil import copyfile
from tempfile import TemporaryDirectory

import numpy as np
import study
from study import design, digest, inputs, OUT, read, require
from summarize import unpack
from search import template, Test, expand, Panel
import context
import figure
import summarize


def table(name):
    return read(OUT/(name+'.tsv'))


def toy():
    # Two equal parents in the first round, a candidate with two conflicts in 40
    # positions and none in 50 newly resolved positions, and an untyped person.
    g = np.zeros((356,90),dtype=np.uint8)
    g[:2,40:] = 1
    g[4,:2] = 2
    g[5:] = 3
    p = Panel(g,np.full((359,90),3,np.uint8),np.full(90,.5),np.ones(90,bool))
    t = template(p,[0,1])
    first = Test(p,t,False).pass_mask
    first[:2] = False
    require(list(np.flatnonzero(first))==[2,3] and t.n==40,'Toy selection')
    paths = {i:path for i,path in expand(p,t,first).items() if i not in (0,1)}
    require(list(paths)==[4] and paths[4][0]==2 and paths[4][1].t.n==90,'Toy parent')
    require(t.resolve(np.full(90,2)).allele[0]==0 and t.n==40,'Fixed alleles')
    g[325] = 0
    require(not Test(p,t,True).pass_mask[325],'Medieval raw protection')
    p.raw[0] = 0
    require(Test(p,t,True).pass_mask[325],'Direct evidence')
    g[1,:3] = 2
    require(not template(p,[0,1]).ok,'Opposed homozygotes')


def passed(r,prefix,i,held,ok):
    def get(k):
        return float(r[prefix+k])
    n,value,tv,tv_value = map(get,('n','value','tv_n','tv_value'))
    require(0<=tv<=n, 'Transversion count')
    if i>=356:
        return ok and n>=25 and value>=2.5 and (not held or tv>=5 and tv_value>0)
    result = ok and n>=32 and get('expected')>=4 and value<=max(1,.025*n)
    if held:
        result &= tv>=6 and tv_value<get('tv_expected')
        if i>=325:
            result &= (get('direct_n')>=10 and get('direct_tv_n')>=3 and
                       get('direct_value')>0 and get('direct_tv_value')>0)
    return result


def check_paths(starts,ids,prior):
    masks,stats,paths = map(table,('masks','templates','paths'))
    e,o,u,d,h,v = (unpack(masks,k) for k in ('eligible','original','possible','discovery','check','validated'))
    require(np.array_equal(d&h,v) and not (v&~u).any() and not (d&~o).any(),'First ledgers')
    lookup = {(r['seed'],r['target']):r for r in paths}
    require(len(paths)==len(lookup)==561,'Unique path per start')
    for ix,(s,m,a) in enumerate(zip(starts,masks,stats,strict=True)):
        key = s.seed
        require(m['seed']==a['seed']==key,'Seed order')
        require(list(o[ix])==[k not in s.members for k in ids] and
                list(e[ix])==[k not in s.members and k not in prior[key] for k in ids],key)
        def usable(col):
            joint,bad,forced = (int(a[col+'_'+k]) for k in ('joint','bad','forced'))
            return forced>=32 and bad<=.025*joint
        dok,hok = usable('search'),usable('check')
        require(int(a['template_ok'])==(dok and hok) and (dok and hok or not u[ix].any()),key)
        rows = [r for r in paths if r['seed']==key]
        need = {ids[j] for j in np.flatnonzero(d[ix])}
        if s.recovery:
            need.add(s.recovery)
        require(need=={r['target'] for r in rows if r['round']=='1'},key)
        second = [r for r in rows if r['round']=='2']
        require((len(second),len({r['parent'] for r in second}),d[ix].sum(),v[ix].sum(),
                 sum(int(r['accepted']) for r in second))==tuple(int(a[k]) for k in
                 ('second','parents','first','accepted_first','accepted_second')),key)
        for r in rows:
            k = r['target']
            j = ids.index(k)
            require(o[ix,j] and (int(r['recovery']),int(r['prior']))==(k==s.recovery,not e[ix,j]),key)
            require(passed(r,'base_d_',j,False,dok)==d[ix,j] and
                    passed(r,'base_h_',j,True,hok)==h[ix,j],(key,k,'original'))
            if r['round']=='1':
                require(r['parent']=='NA' and int(r['added_search'])==int(r['added_check'])==0,key)
                parent = True
            else:
                i = ids.index(r['parent'])
                require(i<356 and d[ix,i] and not d[ix,j] and int(r['added_search'])>0
                        and lookup[key,ids[i]]['round']=='1',key)
                parent = v[ix,i]
            # Refining the check template may bring its count up to 32.
            checked = (int(a['check_forced'])+int(r['added_check'])>=32 and
                       int(a['check_bad'])<=.025*int(a['check_joint']))
            pd = passed(r,'d_',j,False,dok)
            ph = passed(r,'h_',j,True,checked)
            require((pd,ph,h[ix,j],parent,pd and ph and h[ix,j] and parent)==
                    tuple(int(r[z]) for z in ('discovery','check','original_check',
                                              'parent_ok','accepted')),(key,k,'gate'))
    recover = [r for r in paths if r['recovery']=='1']
    require(len(recover)==26 and sum(int(r['accepted']) for r in recover)==24,'Selected examples')
    require(len(table('additions'))==37 and sum(int(r['accepted']) for r in paths)==91,'Totals')


def check_dense(starts,ids):
    rows = table('dense_masks')
    require([r['seed'] for r in rows]==[s.seed for s in starts if s.arm=='medieval'],'Dense IDs')
    d,h,u,sim = (unpack(rows,k,328) for k in ('discovery','check','possible','simulated'))
    require(not (((d&h)|sim)&~u).any() and (int(u.sum()),int(sim.sum()))==(6759,5454),'Dense denominator')
    candidates = table('dense_candidates')
    require(len(candidates)==int(d.sum())==287,'Dense queries')
    for r,(i,j) in zip(candidates,zip(*np.nonzero(d)),strict=True):
        require((r['seed'],r['target'])==(rows[i]['seed'],ids[j+356]) and
                passed(r,'d_',356,False,True) and passed(r,'h_',356,True,True)==h[i,j],r['seed'])
    require((d&h).sum()==len(table('dense_hits'))==30,'Dense checks')


def verify(cache):
    require(digest(OUT/'inputs.tsv')=='a2faa88a17ea46e45429b7331d03134e1f7fea4589d40406b52beca1c02b95b7'
            and digest(OUT/'context_inputs.tsv')=='eea4be0b5268600d650d3bb95e30b8de7bcbcb081ae49d5762414f40f2359d18','Manifests')
    t,_ = inputs()
    starts,ids,prior = design(t)
    require(table('starts')==[{k:str(v) for k,v in s.record().items()} for s in starts],'Starts')
    require(Counter(s.arm for s in starts)=={'medieval':24,'joint':80,'modern':59},'Starts by arm')
    require([r['id'] for r in table('quality')]==ids[325:] and
            [r['id'] for r in table('alignment')]==ids[325:356],'Historical sample order')
    for a in table('alignment'):
        require(float(a['agreement'])>.9 and a['shared']=='155282' and a['check']=='97897',a['id'])
    toy()
    check_paths(starts,ids,prior)
    check_dense(starts,ids)
    for series in summarize.SERIES:
        total, = [r for r in table('summary') if r['arm']=='all' and r['series']==series]
        labels = {r['label'] for r in table('population') if r['series']==series}
        groups = [r for r in table('subgroups') if r['series']==series and r['subset'] in labels]
        require(len(groups)==len(labels) and all(sum(int(r[k]) for r in groups)==int(total[k])
                for k in list(total)[3:]),series+' totals by panel or assay')
    direct = table('direct')
    expected = {(r['seed'],r['target']) for r in table('additions') if r['series']=='later'
                and (r['parent'] in ids[325:356] or set(r['members'].split(','))&set(ids[325:356]))}
    require(len(expected)==8 and len(direct)==32 and
            {(r['seed'],r['target'],r['scope'],r['markers']) for r in direct}==
            {(*p,k,m) for p in expected for k in ('class','site') for m in ('all','tv')},'Off-grid coverage')
    for r in direct:
        n,w = int(r['usable']),int(r['wins'])
        require(0<=w<=n<=int(r['pool']) and r['reaches_95pct']==
                ('NA' if n<20 else str(int(w>=.95*n))),r['seed'])
    raw = ['starts','alignment','quality','templates','paths','masks','dense_masks','dense_candidates','direct']
    with TemporaryDirectory() as td:
        out = Path(td)
        for name in ['inputs','context_inputs']+([] if cache else raw):
            copyfile(OUT/(name+'.tsv'),out/(name+'.tsv'))
        try:
            study.OUT = context.OUT = summarize.OUT = figure.OUT = out
            if cache:
                import run
                run.main(cache)
            summarize.main()
            require(sorted(x.name for x in out.glob('*.tsv'))==sorted(x.name for x in OUT.glob('*.tsv')),
                    'Output roster')
            for path in out.glob('*.tsv'):
                require(path.read_bytes()==(OUT/path.name).read_bytes(),path.name)
            require(figure.FIG.read_text(encoding='utf-8')==figure.render(),'Figure data')
        finally:
            study.OUT = context.OUT = summarize.OUT = figure.OUT = OUT
    print('Verified intervals, synthetic expansion, masks, thresholds, direct checks, shuffles, summaries and figure.')
    if cache:
        print('All raw scores and outputs reproduced byte for byte.')


if __name__=='__main__':
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--cache',type=Path)
    verify(ap.parse_args().cache)
