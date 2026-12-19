"""Evaluate known dates and apply the registered decision to each locus."""
import numpy as np
from study import HERE,OUT,PRE,CASES,DATES,OFFSET,read,dump
from lengths import matrix,SCENARIOS

def classify(values,mode):
    # Date x replicate. Hold out the same replicate index at every date.
    n,m=values.shape
    probs=np.zeros((n,n))
    for j in range(m):
        if mode=='direct':
            centers=(2000-np.array(DATES))/28
            obs=values[:,j]
        else:
            centers=np.median(np.log(np.delete(values,j,axis=1)),axis=1)
            obs=np.log(values[:,j])
        d=np.abs(obs[:,None]-centers)
        winners=(d==d.min(axis=1,keepdims=True))
        probs+=winners/winners.sum(axis=1,keepdims=True)
    return probs/m

def assignments():
    rows=read(OUT/'comparison.tsv')
    def tup(cut,grid,assay):
        r,=[r for r in rows if (float(r['min_gp']),r['grid'],r['assay'])==(cut,grid,assay)]
        return int(r['proposed']),int(r['opposite'])
    for col,name in enumerate(('proposed','opposite')):
        m=[tup(c,'all','imputed_homozygote') for c in (.9,.99)]
        direct=[tup(c,g,a) for c in (.9,.99) for g in ('all','tv') for a in ('capture','shotgun')]
        yield dict(copy=name,markers=sum(m[0]),agreement_90=m[0][col]/sum(m[0]),
                   agreement_99=m[1][col]/sum(m[1]),direct_majorities=sum(q[col]>q[1-col] for q in direct),
                   comparisons=len(direct),assigned=sum(m[0])>=10 and all(q[col]>=.9*sum(q) for q in m)
                   and all(q[col]>q[1-col] for q in direct))

def evaluate():
    source=read(OUT/'genealogies.tsv')
    recovery=[]
    summary=[]
    binary=[]
    times=[]
    for c in CASES:
        for label in ('relate','coalnn'):
            key=label+'_gen'
            for phase in ('ideal','switches','observed'):
                trials=[r for r in source if int(r['chrom'])==c and r['phase']==phase]
                if phase=='observed':
                    a=np.array([float(r[key]) for r in trials])
                    assert len(a)==3
                    times.append(dict(chrom=c,method=label,phase=phase,year_ce='unknown',n=3,
                                      low=a.min(),median_gen=np.median(a),high=a.max(),too_recent=(a<OFFSET).sum()))
                    continue
                values=np.zeros((4,16))
                assert len(trials)==values.size
                for r in trials:
                    values[DATES.index(int(r['year_ce'])),int(r['replicate'])-1]=float(r[key])
                assert (values>0).all() and np.isfinite(values).all()
                for year,a in zip(DATES,values):
                    times.append(dict(chrom=c,method=label,phase=phase,year_ce=year,n=len(a),
                                      low=a.min(),median_gen=np.median(a),high=a.max(),too_recent=(a<OFFSET).sum()))
                for mode in ('direct','trained'):
                    p=classify(values,mode)
                    recovery.extend(matrix(c,label,phase+'_'+mode,p,values.shape[1]))
                # Withhold entire replicate numbers across both dates in each broad class.
                wide=values.reshape(2,2,-1)
                correct=np.zeros(2)
                for j in range(wide.shape[2]):
                    centers=np.median(np.log(np.delete(wide,j,axis=2)),axis=(1,2))
                    d=np.abs(np.log(wide[:,:,j,None])-centers)
                    best=d==d.min(axis=2,keepdims=True)
                    probs=(best/best.sum(axis=2,keepdims=True)).mean(axis=1)
                    correct+=probs.diagonal()
                early,late=correct/wide.shape[2]
                binary.append(dict(chrom=c,method=label,setting=phase,earlier=early,later=late,accuracy=(early+late)/2))
    rows=recovery+read(OUT/'length_recovery.tsv')
    for c,method,setting in dict.fromkeys((r['chrom'],r['method'],r['setting']) for r in rows):
        rs=[r for r in rows if (r['chrom'],r['method'],r['setting'])==(c,method,setting)]
        assert len(rs)==4
        v=[float(r['correct']) for r in rs]
        summary.append(dict(chrom=c,method=method,setting=setting,accuracy=np.mean(v),lowest=min(v),
                            qualifies=np.mean(v)>=.8 and min(v)>=.7))
    decisions=[]
    for c in CASES:
        prev,=[r for r in read(PRE/'outputs/decisions.tsv') if int(r['chrom'])==c]
        continuous=prev['full_copy_supported']=='True'
        scoped=[q for q in summary if q['chrom'] in (c,'both') and q['setting']!='exploratory']
        def passes(k):
            return all(q['qualifies'] for q in scoped if q['method']==k)
        clocks={k:passes(k) for k in ('relate','coalnn','length')}
        # Any passing result requires a separate check on the observed phase
        # and length assignments. Fail closed if new data reach this stage.
        assert not (continuous and sum(clocks.values())>=2), 'Review assignment concordance'
        decisions.append(dict(chrom=c,continuity_supported=continuous,**clocks,
                              calibrated=sum(clocks.values()),historical_date='unresolved'))
    return dict(assignment=list(assignments()),recovery=recovery,accuracy=summary,binary=binary,
                diagnostics=times,decisions=decisions)

def figure(results):
    from charts import panels,bars,finish,INK,TEAL,COPPER,STEEL
    a,b=panels('Can the chromosome matches distinguish four historical dates?',
               'Recovery of known dates','Which copy did I14738 share with I13864?',
               'Left, held-out controls with equal numbers per date. Right, chromosome 5 markers that distinguish the two copies of I13864.')
    a.figure.subplots_adjust(left=.165,right=.974,wspace=.70)
    names=['Segment lengths','Relate   •   chr 5','Relate   •   chr 15','CoalNN   •   chr 5','CoalNN   •   chr 15']
    def score(method,c,setting):
        return next(q['accuracy'] for q in results['accuracy'] if
                    (q['method'],q['chrom'],q['setting'])==(method,c,setting))
    values=[score('length','both','primary')]+[score(k,c,'switches_trained') for k in ('relate','coalnn') for c in CASES]
    bars(a,names,np.array(values)*100,'Correct assignments (%)',[TEAL]+[STEEL]*4)
    a.set_xlim(0,100)
    a.set_xticks([0,25,50,75,100])
    for v,text in [(25,'Chance'),(80,'Required')]:
        a.axvline(v,color=INK,lw=1,ls='--')
        a.text(v,4.84,text,ha='center',va='top',fontsize=8,bbox={'fc':'white','ec':'none','pad':1})
    a.set_ylim(5.42,-.6)
    for i,v in enumerate(values):
        a.text(2,i,f'{v*100:.0f}%',va='center',fontsize=9,fontweight='bold',color='white')
    comp=[r for r in read(OUT/'comparison.tsv') if r['min_gp']=='0.9' and r['grid']=='all']
    names=['Imputed','Capture','Shotgun']
    shares=[int(q['opposite'])/int(q['compared']) for q in comp]
    bars(b,names,np.array(shares)*100,'Agreement with the other copy (%)',COPPER)
    b.set_xlim(0,100)
    b.set_xticks([0,25,50,75,100])
    b.axvline(50,color=INK,lw=1,ls='--')
    for i,r in enumerate(comp):
        b.text(3,i,r['opposite']+' of '+r['compared'],color='white',va='center',fontsize=10,fontweight='bold')
    finish(HERE)

if __name__=='__main__':
    results=evaluate()
    for k,rows in results.items():
        dump(OUT/(k+'.tsv'),rows)
    figure(results)
