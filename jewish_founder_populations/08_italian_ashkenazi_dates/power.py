"""Independent simulation tests of timing information before fitting the observations."""
from time import monotonic
import sys
import numpy as np
from scipy.spatial import cKDTree
from panel import WORK,OUT,GROUPS,KINDS,FAMILIES,N,EDGES,dump
from model import simulate,calibration,EXPANDED,W,FEATURES
sys.path.insert(0,str(WORK/'pydeps'))
from sklearn.ensemble import RandomForestClassifier
from sklearn import __version__

SETTINGS=('primary','known','loss','long','expanded')
SELECTIONS={'lengths':0,'modern':3,'with_mixed':5,'full':6}
TESTS={'four':[0,1,2,3],'exchange':[0,3],'extremes':[0,2]}
TRAIN=1800
TEST=1200

def features(x,n):
    return np.log1p(x[:,:n].reshape(len(x),-1))

def scores(train,y,val,seed):
    rf=RandomForestClassifier(n_estimators=128,min_samples_leaf=10,max_features='sqrt',
                              n_jobs=2,random_state=seed)
    rf.fit(train,y)
    return rf.predict_proba(val)

def reduce_votes(prob,y,choices):
    return np.array(choices)[prob[:,choices].argmax(axis=1)]

def summary(setting,scope,prob,y):
    for test,choices in TESTS.items():
        pred=reduce_votes(prob,y,choices)
        for i in choices:
            counts=np.bincount(pred[y==i],minlength=4)
            yield dict(setting=setting,scope=scope,test=test,truth=FAMILIES[i],n=counts.sum(),
                       **{k:n for k,n in zip(FAMILIES,counts)})

def paired(y,first,second,scope):
    difference=(second.argmax(axis=1)==y).astype(int)-(first.argmax(axis=1)==y)
    return [dict(comparison=scope,truth=label,helped=(v>0).sum(),hurt=(v<0).sum(),tied=(v==0).sum())
            for label,v in [(FAMILIES[i],difference[y==i]) for i in range(4)]+[('all',difference)]]

def check_distance(train,y,val,real,tags=FAMILIES):
    # Ten-neighbor distance after scaling all features on training panels alone.
    scale=train.std(axis=0)
    scale[scale<1e-10]=1
    for i,tag in enumerate(tags):
        sample=train[y==i]/scale
        tree=cKDTree(sample)
        test_distance=tree.query(val[i*TEST:(i+1)*TEST]/scale,k=10)[0][:,-1]
        fit=tree.query(real/scale,k=10)[0][:,-1]
        yield tag,np.quantile(test_distance,.95),fit

def main():
    assert __version__=='1.7.2'
    dump(OUT/'recovery.tsv',calibration())
    start=monotonic()
    rows=[]
    changes=[]
    predicted=[]
    trials=[]
    for i,regime in enumerate(SETTINGS):
        sizes=EXPANDED if regime=='expanded' else N
        train,x,y,_=simulate(65012+233*i,TRAIN,regime,sizes)
        val,z,t,means=simulate(83012+233*i,TEST,regime,sizes)
        assert (x.sum(axis=1)==56).all() and (z.sum(axis=1)==56).all()
        scopes=list(SELECTIONS) if i==0 else ['full']
        if regime=='expanded':
            scopes.insert(0,'modern')
        calls={}
        for k,scope in enumerate(scopes):
            n=SELECTIONS[scope]
            a,b=(features(train,n),features(val,n)) if n else (x,z)
            votes=scores(a,y,b,81003+i*80+k)
            calls[scope]=votes
            rows.extend(summary(regime,scope,votes,t))
            print(regime,scope,(votes.argmax(1)==t).mean(),round(monotonic()-start,1),flush=True)
        if i==0:
            for earlier,later in [('modern','full'),('modern','with_mixed'),('with_mixed','full')]:
                changes.extend(paired(t,calls[earlier],calls[later],earlier+'_to_'+later))
            np.savez(WORK/'reference.npz',train=train,val=val,y=y,t=t)
            shuffle=np.random.default_rng(49192).permutation(t)
            rows.extend(summary('shuffled','full',calls['full'],shuffle))
            pos=scores(np.eye(4)[y],y,np.eye(4)[t],9402)
            rows.extend(summary('positive','full',pos,t))
        for f,fam in enumerate(FAMILIES):
            for j,group in enumerate(GROUPS):
                counts=val[t==f,j,:5].sum(axis=1)
                truth=means[t==f,j].sum(axis=1)
                trials.append(dict(setting=regime,history=fam,group=group,panels=TEST,
                                   expected=truth.mean(),simulated=counts.mean(),
                                   residual_se=(counts-truth).std(ddof=1)/np.sqrt(TEST)))
                if i!=0:
                    continue
                for name,array in [('total',counts),('long',val[t==f,j,2:5].sum(axis=1))]+[
                        (k,val[t==f,j,h]) for h,k in enumerate(FEATURES)]:
                    l,m,u=np.quantile(array,[.025,.5,.975])
                    predicted.append(dict(history=fam,group=group,measure=name,lower=l,median=m,upper=u))
    dump(OUT/'confusion.tsv',rows)
    dump(OUT/'added.tsv',changes)
    dump(OUT/'predictions.tsv',predicted)
    dump(OUT/'simulations.tsv',trials)

if __name__=='__main__':
    main()
