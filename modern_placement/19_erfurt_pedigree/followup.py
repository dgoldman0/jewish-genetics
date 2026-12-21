"""Distinguish reference counts from site selection and replay the two unspaced inputs."""
import subprocess
import sys
from tempfile import TemporaryDirectory

import numpy as np
from stage import HERE, IDS, OUT, REF, WORK, check, digest, read, save
from package import SUPPLEMENT
from prepare import validate
from compare import TOL, contrasts, engine, load, selections
from simulate import accuracy, trials

PACKAGE = '404d9335005638857cef358ae1558d2a9d333651c32419fd83c7d8e4ae6fe5df'


def replay(src, scores, dest, r):
    panel = r['panel']
    folder = dest/('cli_'+panel)
    subprocess.run([sys.executable, '-B', '-m', 'genetic_kinship', 'network', str(REF/'panel'),
                    '--evidence', str(REF/'evidence'), '--trio', *IDS,
                    '--observations', str(src/(panel+'.npz')), '--out', str(folder)],
                   cwd=REF, check=True)
    summary, = read(folder/'summary.tsv')
    check(summary['observations_sha256'] == r['input_sha256'] and
          summary['marker_stage'] == 'unspaced', 'observations')
    check(all(summary[k] == v for k,v in r.items()
              if k not in ('panel','peers','eligible','input_sha256')), 'site selection')
    check(read(src/'models.tsv') == read(folder/'models.tsv'), 'role constraints')
    ref = {(s['map'],s['view'],s['model']):s for s in read(scores/'scores.tsv')
           if s['panel'] == panel and s['map'] != 'legacy'}
    counts = {(s['map'],s['view']):s for s in read(scores/'comparison.tsv') if s['panel']==panel}
    errors = []
    for s in read(folder/'scores.tsv'):
        key = ({'all':'all','tv':'revised'}[s['markers']],s['view'])
        check(all(s[k] == counts[key][k] for k in ('sites','ab','bc','ac')), 'call masks')
        orig = ref.pop((*key,s['model']))
        check(orig['best'] == s['best'], 'leading set')
        errors.append(abs(float(orig['log_ratio'])-float(s['log_ratio'])))
    check(not ref and len(errors)==420 and max(errors)<=TOL, 'package scores')
    return dict(panel=panel, maps=2, templates=70, views=3, scores=len(errors),
                max_error=max(errors), winners_equal=1, joint_status=summary['joint_status'])


def fixed(fn, data, scores):
    wide, small = data['erfurt'], data['capture']
    def key(d):
        return d['chrom'].astype('i8')*1000000000 + d['bp']
    row = np.searchsorted(key(wide),key(small))
    for k in ('chrom','bp','cm','tv','calls'):
        check(np.array_equal(wide[k][row], small[k]), k)
    for k in ('ones','zeros'):
        check(np.all(wide[k][row] >= small[k]), k)
    base = {(r['panel'],r['map']):float(r['difference'])
            for r in read(scores/'comparison.tsv') if r['view']=='joint'}
    for tag,idx in selections(small).items():
        start, end = base['erfurt',tag], base['capture',tag]
        check(contrasts(fn,small,idx) == end, 'restricted baseline')
        middle = contrasts(fn,wide,row[idx])
        yield dict(map=tag, restricted_sites=len(idx), wide=start,
                   restricted_map_wide_counts=middle, restricted=end,
                   change_sites=round(middle-start,7), change_counts=round(end-middle,7))


def main(src,scores,dest):
    validate()
    check(digest(HERE/'SUPPLEMENT.md')==SUPPLEMENT and digest(OUT/'package.tsv')==PACKAGE, 'plan')
    for r in read(OUT/'package.tsv'):
        check(digest(REF/r['key'])==r['sha256'],r['key'])
    dest.mkdir()
    maps = read(src/'maps.tsv')
    data = {r['panel']:load(src,r) for r in maps}
    save(dest/'replay.tsv', (replay(src,scores,dest,r) for r in maps))
    with TemporaryDirectory() as tmp:
        fn = engine(tmp)
        save(dest/'fixed.tsv',fixed(fn,data,scores))
        rows = list(trials(fn,data['capture'],256,seed_base=200000))
        save(dest/'capture_trials.tsv',rows)
        save(dest/'capture_power.tsv',accuracy(rows))


if __name__=='__main__':
    main(*(WORK/x for x in sys.argv[1:]))
