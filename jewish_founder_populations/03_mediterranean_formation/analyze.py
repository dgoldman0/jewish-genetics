"""Constrained mixture prediction on withheld axes, with chromosome deletions."""
import numpy as np
from collections import defaultdict
from sources import HERE,OUT,AXES,TARGETS,BACKGROUNDS,Evidence
from public import read

def dot(x,y):
    return (x[...,:5]*y[...,:5]).sum(-1,keepdims=True)

def fit(y,a,b,c):
    # Minimise training error over the three edges and the feasible interior.
    def edge(x,z):
        d=z-x
        return np.clip(dot(d,y-x)/dot(d,d),0,1)
    d=b-a
    h=c-a
    v=y-a
    ab=edge(a,b)
    ac=edge(a,c)
    bc=edge(b,c)
    det=dot(d,d)*dot(h,h)-dot(d,h)**2
    assert np.all(det>0)
    p=(dot(v,d)*dot(h,h)-dot(v,h)*dot(d,h))/det
    q=(dot(v,h)*dot(d,d)-dot(v,d)*dot(d,h))/det
    best=v-ab*d
    u,w=ab,np.zeros_like(ab)
    for j,k in [(0,ac),(1-bc,bc),(p,q)]:
        r=v-j*d-k*h
        improve=(dot(r,r)<dot(best,best))&(j>=0)&(k>=0)&(j+k<=1)
        u,w,best=np.where(improve,j,u),np.where(improve,k,w),np.where(improve,r,best)
    return ab,u,w,(v-ab*d)[...,5:],best[...,5:]

def estimate(y,src,n):
    def means(x):
        total=x.sum(axis=-2,keepdims=True)
        return np.concatenate((total,total-x),axis=-2)/np.r_[n.sum(),n.sum()-n][:,None]
    ab,u,w,r,s=fit(means(y),*[means(z) for z in src])
    loss0=(r*r).sum(-1)
    loss1=(s*s).sum(-1)
    delta=loss0-loss1
    se=np.std(delta[...,1:],axis=-1)*np.sqrt(21)
    passes=(delta[...,0]>2.40*se)&(np.abs(s[...,0,:])<np.abs(r[...,0,:])).all(-1)
    return ab,u,w,r,s,delta,se,passes

def sensitivity(y,src,n,seed):
    ab,*_=estimate(y,src,n)
    baseline=src[0]+ab[0,0]*(src[1]-src[0])
    err=y-baseline
    err-=n[:,None]/n.sum()*err.sum(0)
    signs=np.random.default_rng(seed).choice([-1,1],(500,22,1))
    def trials(weight):
        sim=(1-weight)*baseline+weight*src[2]+err*signs
        return estimate(sim,src,n)[-1].mean()
    return trials(0.),trials(.1)

def calculate():
    panels=defaultdict(lambda:defaultdict(list))
    for row in read(OUT/'products.tsv'):
        key=(row['target'],row['variant'],row['markers'])
        panels[key][row['source']].append(row)
    results=[]
    recovery=[]
    for (name,var,mode),panel in panels.items():
        n=np.array([int(r['n']) for r in panel['Target']])
        assert len(n)==22 and n.min()>0
        def get(label):
            rows=panel[label]
            assert [int(r['chrom']) for r in rows]==list(range(1,23)) and np.array_equal([int(r['n']) for r in rows],n)
            return np.array([[float(r[k]) for k in AXES] for r in rows])
        y=get('Target')
        for background in BACKGROUNDS:
            src=[get(x) for x in ('Levant',background,'Morocco')]
            ab,u,w,r,s,delta,se,passes=estimate(y,src,n)
            results.append(dict(target=name,variant=var,markers=mode,background=background,n=n.sum(),
                europe_two=ab[0,0],europe_three=u[0,0],morocco=w[0,0],minimum=w[1:].min(),maximum=w[1:].max(),
                guanche_two=r[0,0],guanche_three=s[0,0],neolithic_two=r[0,1],neolithic_three=s[0,1],
                improvement=delta[0],se=se,better=bool(np.all(abs(s[0])<abs(r[0]))),passes=bool(passes)))
            if var=='primary' and mode=='all':
                null,power=sensitivity(y,src,n,24561+len(recovery))
                recovery.append(dict(target=name,background=background,reps=500,false_rate=null,
                                     power_10=power,calibrated=null<=.05 and power>=.8))
    verdict=[]
    for name in TARGETS:
        v=[r for r in results if r['target']==name]
        main=all(r['passes'] for r in v if r['variant']=='primary' and r['markers']=='all')
        stable=all(r['better'] and r['improvement']>0 for r in v)
        calibrated=all(r['calibrated'] for r in recovery if r['target']==name)
        verdict.append(dict(target=name,main=main,stable=stable,power=calibrated,supported=main and stable and calibrated))
    return dict(predictions=results,recovery=recovery,decisions=verdict)

def figure(t):
    from charts import panels,TEAL,STEEL,COPPER,finish
    axes=panels('North African affinity across Mediterranean backgrounds','Fitted weight on modern Morocco','Recovery of a 10% addition',
                'Common markers in all three targets. Each model includes a Levantine sample and one European sample.')
    for a in axes:
        a.set_yticks([2,1,0],['Erfurt core','Tàrrega Iberian','Tàrrega western'])
        a.set_ylim(-.48,2.48)
    for j,(tag,col) in enumerate(zip(BACKGROUNDS,[TEAL,STEEL,COPPER])):
        for i,name in enumerate(TARGETS):
            row=next(r for r in t['predictions'] if r['target']==name and r['background']==tag and r['variant']=='primary' and r['markers']=='all')
            rec=next(r for r in t['recovery'] if r['target']==name and r['background']==tag)
            y=2-i+.21*(1-j)
            axes[0].plot([100*row['minimum'],100*row['maximum']],[y,y],c=col,lw=1.8)
            axes[0].scatter(row['morocco']*100,y,c=col,s=28,label=tag if i==0 else None)
            axes[1].scatter(rec['power_10']*100,y,c=col,s=28)
    axes[0].set_xlabel('Weight (%) and range after chromosome omissions',labelpad=8)
    axes[1].set_xlabel('Simulations passing the prediction test (%)',labelpad=8)
    axes[1].axvline(80,ls='--',lw=1,c='grey')
    axes[1].set_xlim(-2,102)
    axes[0].figure.legend(loc='lower center',bbox_to_anchor=(.53,-.005),ncol=3,frameon=False)
    axes[0].figure.subplots_adjust(bottom=.255)
    finish(HERE)

if __name__=='__main__':
    e=Evidence(HERE)
    tables=calculate()
    for k,v in tables.items():
        e.save(k,v)
    figure(tables)
