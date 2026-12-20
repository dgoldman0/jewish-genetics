"""Audit the compact pilot record using only Python and the public tables."""
from itertools import product
from pathlib import Path
from tempfile import TemporaryDirectory
import re

from archive import HERE, OUT, rows, save, require
from evidence import manifest, network
from readout import check_scores, budget
from transfer import selection


def compare(filename, data):
    with TemporaryDirectory() as temp:
        p = Path(temp)/filename
        save(p,data)
        require(p.read_bytes()==(OUT/filename).read_bytes(), filename)


def inputs():
    compare('inputs.tsv',manifest())
    compare('network.tsv',network())
    links=list(network())
    require(len(links)==14 and len({r['other'] for r in links})==7 and
            not any(r['overlaps_proposals'] for r in links),'Earlier Erfurt links')
    for r in rows(OUT/'inputs.tsv'):
        require(int(r['bytes'])>0 and re.fullmatch('[a-f0-9]{64}',r['sha256']),r)
    runs = rows(OUT/'archive.tsv')
    require(len({r['run'] for r in runs})==len(runs)==7 and
            sum(int(r['bytes']) for r in runs)==22762139786 and
            sum(int(r['reads']) for r in runs)==908879104 and
            sum(int(r['index_bytes']) for r in runs)==780420,'ENA scope')
    for r in runs:
        require(r['study']=='PRJEB31618' and r['sample']=='ERS3189338' and
                r['library']=='NT1254809F' and int(r['bases'])==75*int(r['reads']) and
                r['unplaced']==r['slices'] and r['indexed_references']=='-1',r)
    for name in ('ERR3210477','I14741'):
        for a,b in zip(selection(name),rows(OUT/(name+'_verified.tsv')),strict=True):
            require(all(b[k]==v for k,v in a.items()),name)
    prior = HERE.parent/'07_erfurt_zeytinliada/outputs'
    r, = [r for r in rows(prior/'burials.tsv') if r['id']=='I14741.AG.TW']
    require(r['build']=='GRCh37' and r['assay']=='1240k,Twist1.4M' and r['release']=='Pass'
            and r['radiocarbon']=='1285-1389 calCE' and r['damage']=='0.064',r)
    q, = [r for r in rows(HERE.parent/'14_independent_search/outputs/lebanon.tsv') if r['id']=='QED-7.SG']
    require(q['sample']=='ERS3189338' and q['paper_cal_ce']=='237-389'
            and q['mt_contamination_pct']=='0-2',q)
    a, = rows(OUT/'alignment.tsv')
    require(a['run']=='ERR3210477' and a['sample']=='lbancient7252122' and a['group']=='24765_2#9'
            and (a['pairs'],a['merged'],a['prefix_mapped'])==('9177414','7407585','2207'),a)
    for k in ('I14741','QED-7'):
        r, = rows(OUT/(k+'_counts.tsv'))
        require(r['id']==k and r['panel_sites']=='86470' and
                int(r['mapped'])>=int(r['passed'])>0 and int(r['bases'])>=int(r['positions'])>0
                and all(0<int(r[c])<=int(r['bases']) for c in ('separate_bases','strict_bases')),r)
        if k=='QED-7':
            require(a['deduplicated']==r['mapped'],a)
        else:
            require(r['bam_sha256']==rows(prior/'I14741_files.tsv')[0]['sha256'],r)
    identity = rows(OUT/'identity.tsv')
    for r in identity:
        require(round(int(r['matches'])/int(r['observations']),8)==float(r['agreement']),r)
    for name in ('common','common_tv'):
        subset = [r for r in identity if r['subset']==name]
        require(len(subset)==4 and len({r['observations'] for r in subset})==1,subset)
        if name=='common':
            target, = [r for r in subset if r['id']=='QED-7.SG']
            require(all(int(target['matches'])>int(r['matches']) for r in subset if r!=target),subset)


def scores():
    spans = {'core':(61,69),'first':(57,69),'second':(61,73),'left':(61,65),'right':(65,69)}
    arms = ('primary','transversions','strict','global','separate')
    data = rows(OUT/'scores.tsv')
    z = {(r['arm'],r['span']):r for r in data}
    require(len(data)==25 and set(z)==set(product(arms,spans)) and len({r['seed'] for r in data})==25,
            'Simulation design')
    for (arm,key),r in z.items():
        require((int(r['start_cm']),int(r['end_cm']))==spans[key],r)
        n = int(r['sites'])
        require(n<=int(z['primary',key]['sites']) and
                min(int(r['erfurt_reads']),int(r['lebanon_reads']))>=n,r)
        if n:
            require(int(r['trials'])==4096 and all(0<=int(r[k])<=4096
                    for k in ('null_ge','shared_le','recovered')),r)
            require(abs(float(r['observed'])/n-float(r['per_site']))<1e-8,r)
        else:
            require(r['observed']=='NA' and r['trials']=='0',r)
    for arm in arms:
        core,l,r = [z[arm,x] for x in ('core','left','right')]
        for k in ('sites','erfurt_reads','lebanon_reads'):
            require(int(l[k])+int(r[k])==int(core[k]),k)
        value = lambda x: float(x['observed']) if x['sites']!='0' else 0.
        require(abs(value(l)+value(r)-value(core))<2e-8,arm)
    parts = rows(OUT/'filters.tsv')
    require(len(parts)==8 and {(int(t['start_cm']),t['subgroup']) for t in parts}==
            set(product(range(57,73,4),('transition','transversion'))),'Filter accounting')
    for t in parts:
        require(int(t['end_cm'])==int(t['start_cm'])+4 and
                int(t['sites'])==int(t['kept'])+int(t['lost']) and
                int(t['lost'])==sum(int(t[k]) for k in ('erfurt_only','qed_only','both')) and
                float(t['largest_positive_lost'])>=0,t)
    biggest = {(t['start_cm'],t['subgroup']):t['largest_positive_lost'] for t in parts
               if float(t['largest_positive_lost'])>0}
    effects = rows(OUT/'influence.tsv')
    require(len(effects)==len(biggest) and
            {(t['start_cm'],t['subgroup']):t['score'] for t in effects}==biggest,'Influence scores')
    for t in effects:
        info = list(zip(map(int,t['qed_end_bases'].split(',')),
                        map(int,t['qed_mapping_quality'].split(',')),strict=True))
        require(int(t['start_cm'])<=float(t['cm'])<int(t['start_cm'])+4 and
                0<=int(t['strict_erfurt'])<=int(t['erfurt']) and int(t['erfurt'])>0 and
                int(t['strict_erfurt'])*int(t['strict_qed'])==0 and
                len(info)==int(t['qed'])>0 and all(x>=5 and 30<=m<255 for x,m in info) and
                sum(x>=8 and m>=35 for x,m in info)==int(t['strict_qed']),t)
    for key,(lo,hi) in spans.items():
        for arm in ('primary','transversions','strict'):
            chunk = [t for t in parts if lo<=int(t['start_cm'])<hi and
                     (arm!='transversions' or t['subgroup']=='transversion')]
            fields = ('strict',) if arm=='strict' else ('original_kept','original_lost')
            require(abs(sum(float(t[k]) for t in chunk for k in fields)-value(z[arm,key]))<2e-8
                    and sum(int(t['kept' if arm=='strict' else 'sites']) for t in chunk)==
                    int(z[arm,key]['sites']),('Filter totals',key,arm))
    prior, = rows(OUT/'overlap.tsv')
    totals = [int(prior[k]) for k in ('shared','outside','unique','common_frequency','clean','transversions')]
    require(totals==sorted(totals,reverse=True) and totals[-1]>0,prior)
    controls = rows(OUT/'controls.tsv')
    require([int(r['start_cm']) for r in controls]==[x for x in range(0,216,8) if x+8<=57 or x>=73],
            'Control windows')
    for r in controls:
        require(int(r['end_cm'])==int(r['start_cm'])+8 and (r['sites']=='0' or
                abs(float(r['observed'])/int(r['sites'])-float(r['per_site']))<1e-8),r)
    compare('interpretation.tsv',check_scores())
    compare('budget.tsv',budget())
    coverage = rows(OUT/'supply.tsv')
    for t,r in zip(coverage,[z['primary','core'],*controls],strict=True):
        require(all(t[k]==r[k] for k in ('start_cm','end_cm')) and t['joint']==r['sites']
                and int(t['joint'])<=min(int(t['qed_reads']),int(t['possible'])),t)
    require(coverage[0]['possible']=='1961' and coverage[0]['qed_reads']=='74' and
            max(int(t['possible']) for t in coverage[1:])==1812,coverage[0])
    forecast_windows=rows(OUT/'availability.tsv')
    require(len(forecast_windows)==8 and
            {(t['scenario'],t['efficiency'],t['fit']) for t in forecast_windows}==
            set(product(('six_small','all_seven'),('0.5','1.0'),('shared','per_window'))),
            'Control coverage projections')
    for t in forecast_windows:
        require(int(t['profiles'])==4096 and 0<=int(t['minimum'])<=float(t['median'])<=
                int(t['maximum'])<10 and t['ten_or_more']=='0',t)
    forecast = rows(OUT/'projection.tsv')
    require(len(forecast)==8 and len({(r['scenario'],r['efficiency'],r['subset']) for r in forecast})==8,
            'Projection scenarios')
    for r in forecast:
        arm = 'primary' if r['subset']=='all' else 'transversions'
        require(r['observed_sites']==z[arm,'core']['sites'] and
                r['observed_reads']==z[arm,'core']['lebanon_reads'] and
                r['depth_fit_reads_all']==z['primary','core']['lebanon_reads'] and
                int(r['trials'])==512 and int(r['profiles'])==32,r)
        for key,lo,hi in [('sites',int(r['observed_sites']),int(r['erfurt_sites'])),('recovered',0,512)]:
            require(lo<=int(r[key+'_min'])<=float(r[key+'_median'])<=int(r[key+'_max'])<=hi,r)
    print('Seven runs, one pilot, two verified count sets, 25 score comparisons and eight planning scenarios.')
    print(rows(OUT/'interpretation.tsv')[0])


if __name__=='__main__':
    inputs()
    scores()
