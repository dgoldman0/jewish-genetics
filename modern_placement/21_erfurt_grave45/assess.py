"""Apply the registered side and degree criteria to compact fits and calibration counts."""
from stage import OUT, read, save, check
from models import GROUPS, MODELS, agreement

MAPS = ('all','tv')


def table(key):
    return read(OUT/(key+'.tsv'))


def assessment():
    controls = table('controls')
    fits = {(r['panel'],r['markers']):r for r in table('choices')}
    predictions = {r['markers']:r for r in table('predictions') if r['region']=='combined'}
    drops = [r for r in table('omissions') if r['panel']=='erfurt']
    power = {r['truth']:r for r in table('power')}
    false = sum(int(r['joint_wrong']) for r in power.values() if r['group']=='outside')
    primary = [fits['erfurt',mode] for mode in MAPS]
    group,degree = agreement(*primary)
    for side in GROUPS[1:]:
        names = sorted({name for r in primary for name in r['retained'].split(',')
                        if MODELS[name]['group']==side})
        counts = [min((int(power[n][k]) for n in names),default=-1) for k in ('joint_correct','joint_degree')]
        rows = []
        for mode in MAPS:
            main = fits['erfurt',mode]
            restricted = fits['capture',mode]
            leading = sum(MODELS[r['lead']]['group']==side for r in drops if r['markers']==mode)
            peers = [r for r in controls if r['markers']==mode and r['subgroup']=='Erfurt-ME']
            wins = sum(float(r[side+'_delta'])>0 for r in peers)
            check(len(peers)==5,'Erfurt-ME count')
            held = float(predictions[mode][side])
            ok = (main['resolved']==side and leading==19 and restricted['resolved'] in (side,'open')
                  and wins==len(peers) and held>0)
            rows.append(dict(side=side,markers=mode,primary=main['resolved'],omission_leads_of19=leading,
                             restricted=restricted['resolved'],frozen_model=main[side],reserved_log_difference=held,
                             stronger_than_ME_of5=wins,observed_pass=int(ok)))
        passed = (group==side and all(r['observed_pass'] for r in rows) and counts[0]>=24 and false<=4)
        for r in rows:
            yield dict(**r,retained_on_either_map=','.join(names) or 'none',
                       min_correct_of32=counts[0] if names else 'NA',min_degree_of32=counts[1] if names else 'NA',
                       false_sides_of96=false,side_pass=int(passed),
                       assigned_degree=degree if passed and counts[1]>=24 else 'open')


if __name__=='__main__':
    dest = OUT/'assessment.tsv'
    rows = list(assessment())
    if not dest.exists():
        save(dest,rows)
    check(read(dest)==[{k:str(v) for k,v in r.items()} for r in rows],'decisions')
    print('Passing sides',sorted({r['side'] for r in rows if r['side_pass']}))
