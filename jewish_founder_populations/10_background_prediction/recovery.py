"""Out-of-background simulation tests, without access to the focal comparisons."""
import itertools
import sys
import numpy as np
from background import OLD,OUT,WORK,HIST,SPLIT,TRAIN,TEST,WIDTHS,transform,dump,frozen
sys.path.insert(0,str(OLD/'work/pydeps'))
import sklearn
from sklearn.ensemble import RandomForestClassifier

def test():
    frozen()
    assert sklearn.__version__=='1.7.2'
    train=dict(np.load(WORK/'train.npz'))
    test=dict(np.load(WORK/'test.npz'))
    y=np.repeat(np.arange(len(HIST)),SPLIT*TRAIN)
    z=np.repeat(np.arange(len(HIST)),SPLIT*TEST)
    choices=[list(range(len(HIST)))]+[list(c) for c in itertools.combinations(range(len(HIST)),2)]
    conf=[]
    rng=np.random.default_rng(49828751)
    for block in ('main','all'):
        for scope,ix in WIDTHS.items():
            for pooled in (False,True):
                a=transform(train[block][:,ix],pooled)
                b=transform(test[block][:,ix],pooled)
                rf=RandomForestClassifier(n_estimators=128,min_samples_leaf=10,max_features='sqrt',
                       n_jobs=2,random_state=int(rng.integers(0,2**30)))
                prob=rf.fit(a,y).predict_proba(b)
                for which in [*choices,None]:
                    actual=rng.permutation(z) if which is None else z
                    if which is None:
                        options=choices[0]
                        task='shuffled'
                    else:
                        options=which
                        task='six' if len(which)==6 else '_vs_'.join(HIST[i] for i in which)
                    pred=np.array(options)[prob[:,options].argmax(1)]
                    for i in options:
                        sub=pred[actual==i]
                        counts=np.bincount(sub,minlength=len(HIST))
                        conf.append(dict(block=block,scope=scope,pooled=pooled,task=task,truth=HIST[i],
                                         **dict(zip(HIST,counts))))
                    if task!='shuffled':
                        correct=(pred==z).reshape(len(HIST),TEST,SPLIT)[options]
                        by_bg=correct.mean((0,1))
                        yield dict(block=block,scope=scope,pooled=pooled,task=task,n=correct.size,
                                   recovery=correct.mean(),minimum=correct.mean((1,2)).min(),
                                   background_se=by_bg.std(ddof=1)/np.sqrt(SPLIT))
    dump(OUT/'confusion.tsv',conf)

if __name__=='__main__':
    dump(OUT/'recovery.tsv',list(test()))
