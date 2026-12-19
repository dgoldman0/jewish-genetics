"""Summarize the distinct conditions for historical interpretation."""
from background import HERE,OUT,OLD,HIST,dump,read

def results():
    trials=read(OUT/'recovery.tsv')
    fits=read(OUT/'fit.tsv')
    decisions=[]
    for r in trials:
        if r['scope']=='joint' and r['task']=='six':
            decisions.append(dict(check='recovery',block=r['block'],pooled=r['pooled'],
                                  value=r['recovery'],passes=float(r['recovery'])>=.80 and float(r['minimum'])>=.70))
    for block in ('even','main','all'):
        for pool in (['False'] if block=='even' else ['False','True']):
            compatible=[r['history'] for r in fits if r['block']==block and r['pooled']==pool and r['passes']=='True']
            decisions.append(dict(check='fit',block=block,pooled=pool,value=','.join(compatible) or 'none',
                                  passes=len(compatible)==(len(HIST) if block=='even' else 1)))
    consistent=[k for k in HIST if all(r['passes']=='True' for r in fits if r['history']==k)]
    ok=len(consistent)==1 and all(r['passes'] for r in decisions)
    decisions.append(dict(check='historical_assignment',block='joint',pooled='both',
                          value=consistent[0] if ok else 'unresolved',passes=ok))
    return decisions

def chart():
    from charts import panels,bars,finish,TEAL,STEEL,COPPER
    labels=['200–500 CE','500–900 CE','900–1200 CE','Medieval contact','Later contact','Both contacts']
    a,b=panels('How often do simulations reproduce each feature of the modern sample?',
               'At least 56 shared segments','A segment of at least 20 centimorgans',
               'Each history has 1,800 test panels of 180 Italian Jewish–Ashkenazi pairs. The contact models start with separation in 200–500 CE.')
    a.figure.subplots_adjust(left=.171,wspace=.68)
    rows=[r for r in read(OUT/'tails.tsv') if r['block']=='all']
    assert [r['history'] for r in rows]==list(HIST)
    for ax,key,limit,ticks in [(a,'IA',735,[0,150,300,450,600]),(b,'any20',110,[0,25,50,75,100])]:
        v=[int(r[key]) for r in rows]
        bars(ax,labels,v,'Test panels out of 1,800',[STEEL]*3+[TEAL]*3)
        ax.set_xticks(ticks)
        ax.set_xlim(0,limit)
        for i,n in enumerate(v):
            ax.text(n+limit*.022,i,str(n),va='center',ha='left',fontsize=9)
    finish(HERE)

if __name__=='__main__':
    dump(OUT/'decisions.tsv',results())
    chart()
