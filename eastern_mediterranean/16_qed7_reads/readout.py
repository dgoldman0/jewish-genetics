"""Interpret the prespecified checks and separate resource forecasts from observations."""
from statistics import quantiles
import argparse
from archive import OUT, rows, save


def check_scores():
    t = rows(OUT/'scores.tsv')
    index = {(r['arm'],r['span']):r for r in t}
    def observed(arm,span='core'):
        return float(index[arm,span]['observed'])
    def positive(arm,span='core'):
        return index[arm,span]['sites']!='0' and observed(arm,span)>0
    for name,lower,upper in [('core',61,69),('first',57,69),('second',61,73)]:
        row = index['primary',name]
        same = name=='core'
        pool = [float(r['per_site']) for r in rows(OUT/'controls.tsv')
                if int(r['sites'])>=int(row['sites']) and int(r['sites'])>0] if same else []
        eligible = int(row['sites'])>0
        ref95 = quantiles(pool,n=20,method='inclusive')[-1] if len(pool)>=10 else None
        above = int(row['recovered'])/4096 if eligible else None
        cases = dict(primary=eligible and observed('primary',name)>float(row['null95']),
                     halves=positive('primary','left') and positive('primary','right') if same else None,
                     transversions=positive('transversions',name),global_panel=positive('global',name),
                     strict=positive('strict',name),
                     controls=float(row['per_site'])>ref95 if eligible and ref95 is not None else None)
        low = (eligible and above>=.8 and observed('primary',name)<float(row['shared025'])
               and all(index[k,name]['sites']!='0' and observed(k,name)<0 for k in ('transversions','strict')))
        answer = 'priority' if same and all(cases.values()) else 'against_full_copy' if low else 'open'
        yield dict(span=name,start_cm=lower,end_cm=upper,sites=row['sites'],
                   sensitivity=round(above,6) if eligible else 'NA',
                   control_windows=len(pool) if same else 'NA',
                   control_ge=sum(x>=float(row['per_site']) for x in pool) if pool else 'NA',
                   control95=round(ref95,10) if ref95 is not None else 'NA',
                   **{k:int(v) if v is not None else 'NA' for k,v in cases.items()},
                   outcome=answer if same else 'sensitivity_only')


def budget():
    source = rows(OUT/'archive.tsv')
    pilot, = (r for r in source if r['run']=='ERR3210477')
    perf = {r['step']:r for r in rows(OUT/'performance.tsv')}
    base, = rows(OUT/'alignment.tsv')
    per_chunk = sum(int(base[k]) for k in ('fastq_bytes','sai_bytes'))
    for label,selected in [('five_other_small',[r for r in source if r['run'] not in ('ERR3210477','ERR3210506')]),
                            ('all_remaining',[r for r in source if r['run']!='ERR3210477'])]:
        mult = sum(int(r['reads']) for r in selected)/int(pilot['reads'])
        total = sum(int(r['bytes']) for r in selected)
        peak = max(int(r['bytes']) for r in selected)
        hours = lambda steps:round(sum(float(perf[k]['seconds']) for k in steps)*mult/3600,3)
        # Keep the largest input, a pilot-sized FASTQ/SAI chunk and up to three
        # copies of chromosome 3 records for chunk sorting and joint deduplication.
        temporary = peak + per_chunk + 3*int(base['sorted_bytes'])*(1+mult)
        yield dict(scope=label,files=len(selected), bytes=total, largest_bytes=peak,
                   read_ratio=round(mult,4),
                   transfer_h=round(total*float(perf['pilot_download']['seconds'])/int(pilot['bytes'])/3600,3),
                   merge_h=hours(['merge']), alignment_h=hours(['align']),
                   temporary_bytes=round(temporary), peak_measured_kib=max(int(r['peak_kib']) for r in perf.values()
                                                                   if r['peak_kib']!='NA'))


def timing(work):
    def measure(label,key):
        t,peak = (work/(key+'.time')).read_text().strip().split()
        if key=='erfurt_fetch' and (work/'first_fetch.time').exists():
            t0,peak0 = (work/'first_fetch.time').read_text().splitlines()[-1].split()
            t = f'{float(t)+float(t0):.2f}'
            peak = str(max(int(peak),int(peak0)))
        return dict(step=label,seconds=t,peak_kib=peak)
    text = (work/'pilot_fetch.log').read_text()
    line, = [x for x in text.splitlines() if x.startswith('ERR3210477 576453749 ')]
    yield dict(step='pilot_download',seconds=line.split()[2],peak_kib='NA')
    for label,key in [('merge','merge'),('100k','pilot'),('align','align'),('aln_only','align.aln'),
                      ('samse_only','align.samse'),('qed_counts','qed'),('erfurt_download','erfurt_fetch'),
                      ('erfurt_counts','erfurt'),('score','test'),('projection','estimate')]:
        yield measure(label,key)


if __name__=='__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--timing',action='store_true')
    args=ap.parse_args()
    if args.timing:
        from archive import WORK
        save(OUT/'performance.tsv',timing(WORK))
    save(OUT/'interpretation.tsv',check_scores())
    save(OUT/'budget.tsv',budget())
