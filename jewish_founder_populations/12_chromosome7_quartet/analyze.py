"""Summarize the distinct continuity, comparison and second-array results."""
from quartet import *
from compare import calculate
from score import calibration

def decisions():
    recovery=table('recovery')
    known=[r for r in recovery if r['kind']=='shared']
    calibrated=all(r['meets_target']=='True' for r in recovery if r['kind']!='observed')
    positive=sum(int(r['passes']) for r in recovery if r['kind']=='observed')
    first=table('population_decision')[0]
    panel=table('withheld')[0]
    sub=next(r for r in table('halves') if r['side']=='right' and r['grid']=='combined')
    return [dict(test='continuous_controls',numerator=sum(int(r['passes']) for r in known),
                 denominator=sum(int(r['n']) for r in known),result='calibrated' if calibrated else 'insufficient_recovery'),
            dict(test='four_copies',numerator=positive,denominator=4,
                 result='supported' if calibrated and positive==4 else 'unresolved'),
            dict(test='western_label_allocations',numerator=next(r['extreme'] for r in table('comparisons')
                 if r['method']=='pool' and r['metric']=='matches' and r['omit']=='none'),denominator=5005,
                 result='difference' if first['passes']=='True' else 'unresolved'),
            dict(test='bray_trio_full_conflicts',numerator=panel['bad'],denominator=panel['typed'],
                 result='compatible' if panel['passes']=='True' else 'fails'),
            dict(test='bray_five_right_conflicts',numerator=sub['bad'],denominator=sub['typed'],
                 result='exploratory_compatible' if sub['passes']=='True' else 'fails')]

def plot():
    from charts import panels,bars,finish,TEAL,STEEL,COPPER,INK
    a,b=panels('Italian Jewish matches and the chromosome 7 comparison',
               'Matches outside chromosome 7','Five additional Ashkenazi participants',
               'The left panel counts matches with Italian Jewish participants. The right panel shows conflicts on two sets of additional markers.')
    a.figure.subplots_adjust(left=.169,right=.960,wspace=.65,bottom=.247,top=.70)
    z=[r for r in table('totals') if r['omit']=='none' and r['method']=='pool']
    vals=[float(r['per_pair']) for r in z]
    bars(a,['French Jewish','Other western\nAshkenazi','Eastern Ashkenazi'],vals,
         'Matches per available pair',[TEAL,STEEL,STEEL])
    for i,(v,r) in enumerate(zip(vals,z)):
        a.text(v+.012,i,f"{r['matches']} / {r['pairs']}",fontsize=9,va='center')
    a.set_xlim(0,.66)
    a.set_xticks([0,.15,.3,.45,.6])
    b.set_yticks([0,1],['First half','Second half'])
    b.set_ylim(1.42,-.42)
    for k,(name,color,label) in enumerate([('earlier',STEEL,'Earlier markers'),('withheld',COPPER,'Withheld markers')]):
        subset=[r for r in table('halves') if r['grid']==name and r['side']!='all']
        vals=[100*int(r['bad'])/int(r['typed']) for r in subset]
        ys=np.arange(2)+(k-.5)*.29
        b.barh(ys,vals,height=.245,color=color,label=label)
        for y,v,r in zip(ys,vals,subset):
            if not v:
                b.plot(0,y,marker='o',markersize=4,color=color,clip_on=False,zorder=5)
            b.text(v+.38,y,f"{r['bad']} / {r['typed']}",fontsize=9,va='center')
    b.set_xlabel('Conflicting markers (%)',labelpad=7)
    b.set_xlim(0,18.8)
    b.set_xticks([0,4,8,12,16])
    b.legend(frameon=False,loc='upper center',bbox_to_anchor=(.48,-.29),fontsize=9,ncol=2,columnspacing=1.3)
    a.figure.text(.17,.047,'Each match spans at least 8 centimorgans.',fontsize=9,color=INK)
    finish(HERE)

if __name__=='__main__':
    for name,rows in calculate().items():
        save(name,rows)
    save('recovery',calibration(table('scores')))
    save('decisions',decisions())
    plot()
