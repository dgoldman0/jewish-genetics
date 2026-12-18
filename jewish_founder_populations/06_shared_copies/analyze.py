"""Derive the decisions and figure from the compact tables."""
from config import CASES,SCENARIOS,REPS,OUT,HERE,read,Evidence

def rate(r):
    return int(r['identical'])/int(r['markers']) if int(r['markers']) else 0.

def calculate():
    copies=read(OUT/'copies.tsv')
    observations=read(OUT/'direct.tsv')
    calibration=read(OUT/'recovery.tsv')
    local=read(OUT/'quarters.tsv')
    decisions=[]
    fixed=[]
    margins=[]
    for c in CASES:
        def rows(rows):
            return [r for r in rows if int(r['chrom'])==c]
        support=[]
        for run in (1,2,3):
            grids={}
            for tag in ['train','test','earlier','new','tv','strict']:
                options=[r for r in rows(copies) if r['grid']==tag and int(r['run'])==run]
                chosen,=[r for r in options if r['chosen']=='True']
                idx=int(chosen['copies'],2)
                assert len(options)==8
                gain=[int(chosen['identical'])-int(options[idx^bit]['identical']) for bit in (4,2,1)]
                record=dict(chrom=c,run=run,grid=tag,copies=chosen['copies'],n=int(chosen['markers']),
                            identical=int(chosen['identical']),rate=rate(chosen),
                            italian_gain=gain[0],ashkenazi_gain=gain[1],medieval_gain=gain[2],smallest_gain=min(gain))
                grids[tag]=record
                fixed.append(record)
            assert grids['test']['n']==grids['new']['n']+grids['earlier']['n']
            q=[r for r in rows(local) if int(r['run'])==run]
            assert sum(int(r['fixed_identical']) for r in q)==grids['test']['identical']
            support.append(grids['train']['n']>=30 and grids['test']['n']>=30 and grids['new']['n']>=15
                           and grids['test']['rate']>=.95 and grids['new']['rate']>=.90 and
                           all(grids[t]['smallest_gain']>0 for t in (['test','tv','strict'] if run==1 else ['test'])))
        direct=[]
        for tag in ['earlier','earlier_tv','all','all_tv','drop1','drop2','drop3','drop4']:
            v=[r for r in rows(observations) if r['grid']==tag]
            first,=[r for r in v if r['model']=='shared']
            other=max((r for r in v if r['model']!='shared'),key=lambda r:float(r['log_score']))
            delta=float(other['shared_minus_model'])
            n=int(first['n'])
            margins.append(dict(chrom=c,grid=tag,observations=n,closest_alternative=other['model'],margin=delta))
            if tag not in ('all','all_tv'):
                direct.append(n>=dict(earlier=50,earlier_tv=10).get(tag,1) and delta>1e-9)
        flags={}
        for method,passed in [('copies',all(support)),('observed',all(direct))]:
            check=[r for r in rows(calibration) if r['method']==method]
            assert len(check)==len(SCENARIOS)
            assert all(r['observed_pass']==str(passed) for r in check)
            rates={r['scenario']:int(r['accepted'])/int(r['total']) for r in check}
            positive=rates.pop('shared')
            worst=max(rates.values())
            flags[method+'_pass']=passed
            flags[method+'_sensitivity']=positive
            flags[method+'_max_false']=worst
            flags[method+'_calibrated']=positive>=.80 and worst<=.05
        verdict=all(flags[k] for k in ['copies_pass','observed_pass','copies_calibrated','observed_calibrated'])
        decisions.append(dict(chrom=c,**flags,full_copy_supported=verdict))
    return dict(fixed=fixed,margins=margins,decisions=decisions)

def figure(tables):
    from charts import panels,finish,TEAL,COPPER,STEEL
    l,r=panels('Can one chromosome copy explain each trio?','Agreement at additional markers','Recovery of a known shared copy',
               'Left, the same three copy labels throughout each interval. Right, 150 simulated trios per interval with known chromosomes.')
    for axis in (l,r):
        axis.set_yticks([1,0],['Chromosome 5','Chromosome 15'])
        axis.set_xlim(-1,103)
        axis.set_ylim(-.53,1.48)
    for i,rec in enumerate(tables['decisions']):
        c=rec['chrom']
        for run in (1,2,3):
            f=next(s for s in tables['fixed'] if s['chrom']==c and s['grid']=='test' and s['run']==run)
            l.barh(1-i+.18*(2-run),f['rate']*100,height=.14,color=TEAL)
        for j,(tag,col,label) in enumerate([('copies',STEEL,'Three phased copies'),('observed',COPPER,'Direct medieval alleles')]):
            power=rec[tag+'_sensitivity']*100
            r.barh(1-i+.13*(1-2*j),power,height=.20,color=col,label=label if i==0 else None)
            r.text(power+2 if power<89 else power-2,1-i+.13*(1-2*j),f'{power:.1f}%',va='center',
                   ha='left' if power<89 else 'right',color=None if power<89 else 'white',fontsize=9)
    l.axvline(95,ls='--',lw=1,c='grey')
    r.axvline(80,ls='--',lw=1,c='grey')
    l.set_xlabel('All three alleles agree (%) in each of three runs',labelpad=8)
    r.set_xlabel('Known shared copies passing the test (%)',labelpad=8)
    l.figure.subplots_adjust(bottom=.255)
    l.figure.legend(loc='lower center',ncol=2,frameon=False)
    finish(HERE)

if __name__=='__main__':
    t=calculate()
    e=Evidence(HERE)
    for k,v in t.items():
        e.save(k,v)
    figure(t)
