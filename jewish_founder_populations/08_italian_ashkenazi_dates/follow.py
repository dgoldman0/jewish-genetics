"""Exploratory tests of the longest Italian–Ashkenazi match."""
import numpy as np
from panel import OUT,WORK,NETWORK,BEHAR,SITES,FAMILIES,EDGES,read,resume,arrays
from model import simulate,shape_features,indices,N
from power import TRAIN,TEST,check_distance,scores,features

def inspect(e):
    ch,bp,cm,x,key,tv,g,main=arrays(e)
    med=e.table(NETWORK,'medieval',BEHAR+', '+SITES)
    tags={r['id'] for r in read(OUT/'burials.tsv')}
    rows=read(OUT/'segments.tsv')
    all_ia=[r for r in rows if r['group']=='IA' and r['passes']=='True']
    focal,=[r for r in all_ia if r['method']=='pool' and float(r['cm'])>14]
    assert focal['chrom']=='4' and float(focal['cm'])==22.925
    signals=[]
    quarters=[]
    for r in all_ia:
        if r['left']!=focal['left']:
            continue
        low,high=int(r['start_bp']),int(r['end_bp'])
        c=int(r['chrom'])
        def overlap(h):
            return h['chrom']==r['chrom'] and int(h['start_bp'])<=high and int(h['end_bp'])>=low
        linked=[{h['person'] for h in med if h['index']==r[k] and h['person'] in tags and overlap(h)}
                for k in ('left','right')]
        signals.append(dict(method=r['method'],left=r['left'],right=r['right'],chrom=c,start_bp=low,end_bp=high,
                            cm=r['cm'],italy_erfurt=len(linked[0]),ashkenazi_erfurt=len(linked[1]),
                            same=len(linked[0]&linked[1])))
        if r['right']!=focal['right'] or not overlap(focal):
            continue
        s,t=np.searchsorted(main,[c*10**9+low,c*10**9+high])
        l,u=np.searchsorted(key,[main[s],main[t]])
        ix=np.arange(l,u)
        coords=np.interp(key[ix],main[s:t+1],cm[s:t+1])
        part=np.minimum(3,np.floor((coords-cm[s])*4/(cm[t]-cm[s])).astype(int))
        a,b=g[[int(r['left']),int(r['right'])],l:u]
        ok=(a<3)&(b<3)
        assert ok.sum()==int(r['unused'])
        opposite=ok&(((a==0)&(b==2))|((a==2)&(b==0)))
        assert opposite.sum()==int(r['opposite'])
        for j in range(4):
            for label,mask in [('all',ok),('tv',ok&tv[ix])]:
                v=(part==j)&mask
                quarters.append(dict(method=r['method'],quarter=j+1,grid=label,n=v.sum(),
                                     opposite=(v&opposite).sum(),span=r['cm']))
    e.save('leverage',signals)
    e.save('quarters',quarters)

def without():
    rows=[r for r in read(OUT/'pairs.tsv') if r['group']=='IA']
    x=np.array([[int(r['b'+str(k)]) for k in EDGES] for r in rows])
    assert x[:,-1].sum()==1
    x[:,-1]=0
    return shape_features(x[None],'IA',N)[0]

def pool(x):
    return np.concatenate([x[:,:,:2],x[:,:,2:5].sum(axis=2,keepdims=True),x[:,:,5:]],axis=2)

def run():
    from observations import observed
    e=resume()
    inspect(e)
    _,obs,_=observed()
    real=obs[:2].copy()
    real[1]=real[0]
    real[1,0]=without()
    results=[]
    tails=[]
    fit=[]
    for k,setting in enumerate(('primary','short')):
        tags=FAMILIES+(('postmedieval',) if k else ())
        if not k:
            with np.load(WORK/'reference.npz') as f:
                a,y,b,t=(f[r] for r in ('train','y','val','t'))
        else:
            a,_,y,_=simulate(240616,TRAIN,setting)
            b,_,t,_=simulate(990188,TEST,setting)
        for i,label in enumerate(tags):
            tracts=b[t==i,0,:5]
            ash=b[t==i,2,:5].sum(axis=1)
            tails.append(dict(setting=setting,history=label,draws=TEST,
                              any20=(tracts[:,4]>0).sum(),at_least_56=(tracts.sum(axis=1)>=56).sum(),
                              ash_low=np.quantile(ash,.025),ash_median=np.median(ash),ash_high=np.quantile(ash,.975)))
        for merge in (False,True):
            train,test,data=[features(pool(d) if merge else d,6) for d in (a,b,real)]
            for tag,limit,distances in check_distance(train,y,test,data,tags):
                for z,distance in enumerate(distances):
                    fit.append(dict(setting=setting,history=tag,pooled=merge,drop_longest=bool(z),
                                    distance=distance,cutoff=limit,within=bool(distance<=limit)))
            votes=scores(train,y,test,81006+2*k+merge)
            for label,choices in [('all',list(range(len(tags))))]+([('pulses',[3,4])] if k else []):
                pred=np.array(choices)[votes[:,choices].argmax(axis=1)]
                for i in choices:
                    v=pred[t==i]
                    results.append(dict(setting=setting,pooled=merge,test=label,history=tags[i],
                                        panels=len(v),correct=(v==i).sum(),accuracy=(v==i).mean()))
    e.save('tail_tests',tails)
    e.save('tail_fit',fit)
    e.save('tail_power',results)
    e.close()
    print('Within threshold',[(r['setting'],r['history'],r['pooled'],r['drop_longest']) for r in fit if r['within']])

if __name__=='__main__':
    run()
