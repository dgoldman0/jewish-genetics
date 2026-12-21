"""Compare the three family members at the same previously selected intervals."""
import sys
import numpy as np
from stage import HERE, WORK, REF, MOM, SON, GIRL, TYPES, check, read, save, digest
from diagnostics import LEAD, WINS, load_grid
from prepare import validate, classify
from regions import load
from contacts import tests, targets, details

PLAN = '6e275c9ce9479bc97c70bccedb64ec974cde17a4761fffdba84ce5c54aaf50d7'


def main(src,results,dest):
    check(digest(HERE/'FAMILY.md')==PLAN and
          digest(results/'window_checks.tsv')=='5f263b1f59216df1a0df767da5c8bf91d59b28e8918ff63005a072cb2ee7f616',
          'family diagnostic and selected windows')
    files = validate()
    dest.mkdir()
    z = load(src)
    groups,assigned = classify(z)
    ids = [r['id'] for r in targets(src)]
    j = ids.index(LEAD)
    _,x = load_grid(files,ids)
    omit = np.zeros(len(x['ch']),bool)
    omit[z['loc'][assigned&(groups['different']|groups['new']|groups['repeat'])]] = True
    use = x['part']>0
    v = dict(part=x['part'][use],tv=x['tv'][use],omit=omit[use],
             key=(x['ch'].astype('i8')*10**9+x['bp'])[use])
    controls = [r for r in read(results/'window_checks.tsv') if r['query']=='additional' and r['id']==LEAD]
    controls.extend(r for r in read(results/'fixed_checks.tsv') if r['id']==LEAD)
    windows = {r['window']:r for r in read(REF/'windows')}
    windows.update({r['source']:r for r in read(REF/'prior')})
    rows,sites = [],[]
    for tag in (*WINS,'W0200','old_365'):
        c,l,h = (int(windows[tag][k]) for k in ('chrom','start_bp','end_bp'))
        for person in (GIRL,SON,MOM):
            v['direct'] = np.column_stack([x['direct'][p][use] for p in (person,LEAD)])
            for remove in (False,True):
                for result in tests(v,0,c,l,h,tag,LEAD,remove):
                    if person==GIRL and (remove or tag=='old_365'):
                        r, = [r for r in controls if r['source']==tag and
                              r['partition']==result['partition'] and int(r['exclude_assigned'])==remove]
                        check(all(str(val)==r[k] for k,val in result.items()),'daughter replay')
                    rows.append(dict(query=person,**result))
        inside = (z['chrom']==c)&(z['bp']>=l)&(z['bp']<=h)
        for markers,subset in [('all',True),('tv',z['tv'])]:
            for kind in TYPES[:3]:
                selected = inside&assigned&groups[kind]&subset
                for mode in ('observed','imputed'):
                    sites.append(dict(source=tag,kind=kind,markers=markers,method=mode,
                                      assigned=int(selected.sum()),**details(z,z[mode][:,j],selected)))
    save(dest/'family.tsv',rows)
    save(dest/'family_sites.tsv',sites)


if __name__=='__main__':
    main(*(WORK/x for x in sys.argv[1:]))
