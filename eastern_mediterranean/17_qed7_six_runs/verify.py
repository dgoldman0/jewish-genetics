"""Compact audit of the public Erfurt and Qornet ed-Deir extension. No genotype files."""
from itertools import product
from pathlib import Path
import re
from tempfile import TemporaryDirectory
from shared import PILOT, OUT, RUNS, FIRST, lanes, transfer_record, rows, require, save
from record import manifest, totals, comparison
import readout


def compare(file,data):
    with TemporaryDirectory() as tmp:
        p = Path(tmp)/file
        save(p,data)
        require(p.read_bytes()==(OUT/file).read_bytes(),file)


def verify_inputs():
    compare('inputs.tsv',manifest())
    compare('summary.tsv',[totals()])
    for r in rows(OUT/'inputs.tsv'):
        require(int(r['bytes'])>0 and re.fullmatch('[a-f0-9]{64}',r['sha256']),r)
    require(rows(OUT/'I14741_counts.tsv')==rows(PILOT/'outputs/I14741_counts.tsv'),'Erfurt digest')
    t, = rows(OUT/'QED-7_counts.tsv')
    require(t['id']=='QED-7' and int(t['mapped'])==int(t['passed']) and int(t['panel_sites'])==86470 and
            0<int(t['positions'])<=int(t['bases']) and
            0<max(int(t['separate_bases']),int(t['strict_bases']))<=int(t['bases']),t)
    summary = totals()
    require(summary['additional_bytes']==3952822659 and summary['pairs']*2==135243360 and
            summary['kept']==int(t['mapped']) and
            summary['mapped']-summary['removed']==summary['kept'],'Joint totals')
    files = rows(OUT/'lanes.tsv')
    table = lanes()
    require([r['run'] for r in files]==list(RUNS),'Exactly five new lanes')
    for r in files:
        k = r['run']
        require(all(r[key]==v for key,v in transfer_record(k).items()),r)
        require(int(r['pairs'])*2==int(table[k]['reads']) and
                0<int(r['mapped'])<=int(r['merged'])<=int(r['pairs']) and
                r['sample_alias']=='lbancient7252122' and r['library_code']=='20625865' and
                r['run_alias'].replace('#','%23')==Path(r['url']).stem and
                re.fullmatch('[a-f0-9]{64}',r['sorted_sha256']) and
                sum(int(r[j]) for j in ('size_bytes','fastq_bytes','sai_bytes','sorted_bytes'))==
                int(r['stage_bytes']),r)
    dupe = rows(OUT/'duplicates.tsv')
    require([r['run'] for r in dupe]==[FIRST,*RUNS],'All six read groups')
    for i,r in enumerate(dupe):
        require(int(r['mapped'])-int(r['removed'])==int(r['retained'])>0 and
                int(r['removed'])>=0 and (not i or r['mapped']==files[i-1]['mapped']),r)
    require(int(dupe[0]['retained'])<=int(rows(PILOT/'outputs/alignment.tsv')[0]['deduplicated']),
            'Pilot after joint duplicate removal')
    identified = rows(OUT/'identity.tsv')
    for subset in ('common','common_tv'):
        a = [r for r in identified if r['subset']==subset]
        require(len(a)==4 and len({r['observations'] for r in a})==1,a)
        require(a[0]['id']=='QED-7.SG' and
                all(int(a[0]['matches'])>int(r['matches']) for r in a[1:]),a)
    for r in identified:
        require(float(r['agreement'])==round(int(r['matches'])/int(r['observations']),8),r)
    for r in rows(OUT/'recovery.tsv'):
        f, = [x for x in files if x['run']==r['run']]
        require(r['recovered_md5']==f['md5']!=r['received_md5'] and
                r['recovered_sha256']==f['sha256']!=r['received_sha256'] and
                r['bytes']==f['size_bytes'] and
                int(r['end_exclusive'])-int(r['first_byte'])==int(r['block_bytes']) and
                0<int(r['changed_bytes'])<=int(r['block_bytes'])<1000000,r)
    perf = rows(OUT/'performance.tsv')
    require([r['run'] for r in perf if r['stage']=='verified']==list(RUNS)
            and all(float(r['seconds'])>0 and int(r['peak_kib'])>0 for r in perf)
            and [r['stage'] for r in perf if r['run']=='six']==['count','evaluate','replay'],'Timings')


def verify_scores():
    compare('comparison.tsv',comparison())
    readout.OUT = OUT
    compare('interpretation.tsv',readout.check_scores())
    spans = dict(core=(61,69),first=(57,69),second=(61,73),left=(61,65),right=(65,69))
    arms = ('primary','strict','transversions','global','separate')
    tables = []
    def value(r):
        return float(r['observed']) if int(r['sites']) else 0.
    for name in ('scores','additional'):
        data = rows(OUT/(name+'.tsv'))
        index = {(r['arm'],r['span']):r for r in data}
        require(len(data)==25 and set(index)==set(product(arms,spans)),name)
        for (arm,span),r in index.items():
            require((int(r['start_cm']),int(r['end_cm']))==spans[span] and
                    int(r['sites'])<=int(index['primary',span]['sites']) and
                    int(r['sites'])<=min(int(r['erfurt_reads']),int(r['lebanon_reads'])),r)
            if int(r['sites']):
                require(int(r['trials'])==4096 and
                        all(0<=int(r[k])<=4096 for k in ('recovered','null_ge','shared_le')) and
                        abs(value(r)/int(r['sites'])-float(r['per_site']))<1e-8,r)
            else:
                require(int(r['trials'])==0 and r['observed']=='NA',r)
        for arm in arms:
            mid,l,r = [index[arm,k] for k in ('core','left','right')]
            require(abs(value(mid)-value(l)-value(r))<2e-8 and all(
                int(mid[k])==int(l[k])+int(r[k]) for k in ('sites','lebanon_reads','erfurt_reads')),mid)
        tables.append(index)
    joint,added = tables
    for k in joint:
        require(int(joint[k]['sites'])>=int(added[k]['sites']),k)
    support=rows(OUT/'support.tsv')
    require(len(support)==5 and {r['span'] for r in support}==set(spans),'Position partition')
    for r in support:
        k = r['span']
        require(r['joint']==joint['primary',k]['sites'] and r['new']==added['primary',k]['sites'] and
                int(r['joint'])==int(r['new'])+int(r['earlier']) and
                r['new_tv']==added['transversions',k]['sites'],r)
    parts=rows(OUT/'filters.tsv')
    require(len(parts)==8 and {(int(t['start_cm']),t['subgroup']) for t in parts}==
            set(product(range(57,73,4),('transition','transversion'))),'Filter parts')
    for r in parts:
        require(int(r['sites'])==int(r['kept'])+int(r['lost']) and
                int(r['lost'])==sum(int(r[k]) for k in ('erfurt_only','qed_only','both')),r)
    for k,(lo,hi) in spans.items():
        for arm in ('primary','strict','transversions'):
            group = [r for r in parts if lo<=int(r['start_cm'])<hi
                     and (arm!='transversions' or r['subgroup']=='transversion')]
            fields = ('strict',) if arm=='strict' else ('original_kept','original_lost')
            require(abs(sum(float(r[f]) for r in group for f in fields)-value(joint[arm,k]))<2e-8,
                    ('Filter sum',k,arm))
    for r,t in zip(rows(OUT/'influence.tsv'),rows(PILOT/'outputs/influence.tsv'),strict=True):
        require(r['pilot']==t['score'] and all(r[k]==t[k] for k in
                ('bp37','cm','erfurt','strict_erfurt','subgroup')),r)
        if int(r['qed']):
            a = list(zip(r['source'].split(','),map(int,r['end_bases'].split(',')),
                         map(int,r['mapping'].split(',')),strict=True))
            require(len(a)==int(r['qed']) and all(k in (FIRST,*RUNS) and x>=5 and 30<=m<255 for k,x,m in a)
                    and sum(x>=8 and m>=35 for k,x,m in a)==int(r['strict_qed']),r)
    bg = rows(OUT/'background.tsv')
    controls = rows(OUT/'controls.tsv')
    for name in ('controls.tsv','additional_controls.tsv'):
        for t,r in zip(rows(OUT/name),rows(PILOT/'outputs/controls.tsv'),strict=True):
            require(all(t[field]==r[field] for field in ('start_cm','end_cm')) and
                    abs(float(t['observed'])/int(t['sites'])-float(t['per_site']))<1e-8,t)
    more = rows(OUT/'additional_controls.tsv')
    require(all(int(t['sites'])<=int(r['sites']) for t,r in zip(more,controls,strict=True)),
            'Additional control counts')
    raw, = rows(OUT/'overlap.tsv')
    profile = [int(raw[k]) for k in ('shared','outside','unique','common_frequency','clean','transversions')]
    require(profile==sorted(profile,reverse=True) and profile[-1]>0,raw)
    require(len(bg)==25 and [int(r['start_cm']) for r in controls]==
            [i for i in range(0,216,8) if i+8<=57 or i>=73],'Window grid')
    for r,t in zip(bg,[joint['primary','core'],*controls],strict=True):
        require(all(r[k]==t[k] for k in ('start_cm','end_cm','sites','observed'))
                and int(r['trials'])==4096 and 0<=int(r['background_ge'])<=4096,r)
    require(bg[0]['background_ge']==joint['primary','core']['null_ge'] and
            bg[0]['recovered']==joint['primary','core']['recovered'],'Fixed score calibration')
    require([int(t['start_cm']) for t in bg[1:] if
             int(t['background_ge'])<=int(bg[0]['background_ge'])]==[80,128,208]
            and max(int(r['sites']) for r in controls)==390,'Reported control ranks')
    require(joint['primary','core']['sites']=='400' and added['primary','core']['sites']=='330' and
            rows(OUT/'interpretation.tsv')[0]['outcome']=='open','Reported result')
    print(totals())
    print(rows(OUT/'interpretation.tsv')[0])
    print('Controls with background fraction as low or lower:',
          sum(int(t['background_ge'])<=int(bg[0]['background_ge']) for t in bg[1:]),'of',len(controls))


if __name__=='__main__':
    verify_inputs()
    verify_scores()
