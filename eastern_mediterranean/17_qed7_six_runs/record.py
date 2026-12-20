"""Create provenance and performance records for the completed six-run read test."""
from hashlib import sha256
from pathlib import Path
from shared import HERE,PILOT,OUT,rows,save,require,RUNS,FIRST

PILOT_REV = '56db6c817fb2ec2f3b62c898840a28224cf57610'
DESIGN = 'd7dca2807f31b8f2eb436823a81830491142df9c'


def manifest():
    yield from rows(PILOT/'outputs/inputs.tsv')
    sources = [PILOT/f for f in ('archive.py','score.py','extract.py','counter.cpp','readout.py',
                                 'filters.py','transfer.py','DESIGN.md','PROJECTION.md','CONTROLS.md')]
    sources += [PILOT/'outputs'/f for f in (
        'inputs.tsv','archive.tsv','ERR3210477_verified.tsv','I14741_counts.tsv','QED-7_counts.tsv',
        'network.tsv','alignment.tsv','scores.tsv','identity.tsv','controls.tsv','projection.tsv',
        'interpretation.tsv','influence.tsv','supply.tsv','availability.tsv','budget.tsv')]
    for f in [*sources,HERE/'DESIGN.md']:
        yield dict(source='jewish-genetics',version=DESIGN if f.parent==HERE else PILOT_REV,
                   file=f.relative_to(HERE.parents[1]),bytes=f.stat().st_size,sha256=sha256(f.read_bytes()).hexdigest())
    yield dict(source='AdapterRemoval',version='2.3.4-1build1',file='usr/bin/AdapterRemoval',
               bytes=412104,sha256='3f735507023212582989b759b4f89f82bf85da957d29056769d48f6282c2e1bd')
    yield dict(source='ENA browser',version='ERR3210471',file='ERR3210471.xml',bytes=2211,
               sha256='f97b2c7164e680d33bc856ceef9432e80d0c9313bc073f8499fd330a76d4d060')
    for r in rows(OUT/'recovery.tsv'):
        yield dict(source='PRJEB31618 indexed CRAM container',version=r['run'],
                   file='container_'+r['container'],bytes=r['block_bytes'],sha256=r['block_sha256'])
    for r in rows(OUT/'lanes.tsv'):
        yield dict(source=r['project']+' '+r['sample'],version=r['run'],file=Path(r['url']).name,
                   bytes=r['size_bytes'],sha256=r['sha256'])
    for r in rows(PILOT/'outputs/alignment.tsv'):
        yield dict(source='PRJEB31618 ERS3189338',version=FIRST,file='chr3.predup.bam',
                   bytes=r['sorted_bytes'],sha256=r['sorted_sha256'])
    for name in ('I14741','QED-7'):
        t, = rows(PILOT/'outputs'/(name+'_counts.tsv'))
        yield dict(source='PRJEB106907' if name=='I14741' else 'PRJEB31618',
                   version='ERR16136697' if name=='I14741' else FIRST,file=name+'.npz',
                   bytes=t['counts_bytes'],sha256=t['counts_sha256'])


def comparison():
    base = rows(PILOT/'outputs/scores.tsv')
    initial = {(r['arm'],r['span']):r for r in base}
    combined = {(r['arm'],r['span']):r for r in rows(OUT/'scores.tsv')}
    more = {(r['arm'],r['span']):r for r in rows(OUT/'additional.tsv')}
    for k in initial:
        a,b,c = initial[k],combined[k],more[k]
        yield dict(arm=k[0],span=k[1],pilot_sites=a['sites'],joint_sites=b['sites'],
                   new_sites=c['sites'],pilot_score=a['observed'],joint_score=b['observed'],
                   new_score=c['observed'],joint_ge=b['null_ge'],new_ge=c['null_ge'],
                   joint_sensitivity=round(int(b['recovered'])/int(b['trials']),6) if int(b['trials']) else 'NA')


def totals():
    lanes = rows(OUT/'lanes.tsv')
    pilot, = rows(PILOT/'outputs/alignment.tsv')
    duplicates = rows(OUT/'duplicates.tsv')
    require([r['run'] for r in lanes]==list(RUNS),'Run order')
    n = lambda table,k:sum(int(r[k]) for r in table)
    sec = lambda *keys:round(sum(float(r[k]) for r in lanes for k in keys),2)
    perf = rows(OUT/'performance.tsv')
    elapsed = lambda *keys:round(sum(float(t['seconds']) for t in perf if t['stage'] in keys),2)
    return dict(files=len(lanes)+1,additional_bytes=n(lanes,'size_bytes'),
                pairs=n(lanes,'pairs')+int(pilot['pairs']),merged=n(lanes,'merged')+int(pilot['merged']),
                mapped=n(duplicates,'mapped'),removed=n(duplicates,'removed'),kept=n(duplicates,'retained'),
                fetch_calls_s=elapsed('verified','failed_digest','partial_preserved'),
                recovery_s=elapsed('restore'),merge_s=sec('merge_s'),align_s=sec('aln_s','samse_s'),
                counts_s=elapsed('count'),score_s=elapsed('evaluate'),replay_s=elapsed('replay'),
                largest_lane_bytes=max(int(r['stage_bytes']) for r in lanes),
                peak_worker_kib=max(int(r['peak_kib']) for r in lanes))


if __name__=='__main__':
    save(OUT/'inputs.tsv',manifest())
    save(OUT/'comparison.tsv',comparison())
    save(OUT/'summary.tsv',[totals()])
