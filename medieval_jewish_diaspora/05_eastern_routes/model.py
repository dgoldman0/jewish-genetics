"""Fit a common set of allele-frequency contrasts and score held-out predictions."""
import csv
from hashlib import sha256
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
OUT = HERE / "outputs"
PREV = HERE.parent / "03_eastern_affinity"
WEST = ["French", "Sardinian", "BedouinB", "Adygei", "Kalash"]
CHECK = ["Orcadian", "Palestinian", "English"]
EAST = ["Finnish", "Yakut", "Oroqen", "Dai", "Hazara", "Karitiana", "Papuan"]
PAIRS = [(k, "Basque") for k in WEST] + [("Han", "Mbuti")] + [
    (k, "Basque") for k in CHECK] + [(k, "Han") for k in EAST]
LABELS = [a+"_"+b for a,b in PAIRS]
NAMES = ["Poland_only", "European", "Additional"]


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


def load(name):
    return read(OUT / (name+".tsv"))


def save(name, rows):
    rows = list(rows)
    with (OUT / (name+".tsv")).open("w") as f:
        w = csv.DictWriter(f, fieldnames=rows[0].keys(), delimiter="\t", lineterminator="\n")
        w.writeheader()
        for r in rows:
            w.writerow({k:format(x,".14g") if isinstance(x,(np.floating,float)) else x for k,x in r.items()})


def digest(p):
    h = sha256()
    with p.open("rb") as f:
        for block in iter(lambda:f.read(1<<20), b""):
            h.update(block)
    return h.hexdigest()


def fit(y, p, d=None, train=6):
    """Closest point on the line from zero to p, or triangle with third vertex d."""
    a, x = p[...,:train], y[...,:train]
    def dot(u,v):
        return np.sum(u*v,axis=-1)
    aa = dot(a,a)
    u = np.clip(dot(a,x)/aa,0,1)
    v = np.zeros_like(u)
    if d is None:
        return u,v,y-u[...,None]*p
    b = d[...,:train]
    bb, ab = dot(b,b), dot(a,b)
    det = aa*bb-ab*ab
    assert np.all(det>0)
    U = (bb*dot(a,x)-ab*dot(b,x))/det
    V = (aa*dot(b,x)-ab*dot(a,x))/det
    t = np.clip(dot(a-b,x-b)/dot(a-b,a-b),0,1)
    A = np.stack((u,v,t,U))
    B = np.stack((v,np.clip(dot(x,b)/bb,0,1),1-t,V))
    loss = np.sum((x-A[...,None]*a-B[...,None]*b)**2,axis=-1)
    loss[-1][(U<0)|(V<0)|(U+V>1)] = np.inf
    best = loss.argmin(0),np.arange(len(x))
    u,v = A[best],B[best]
    return u,v,y-u[:,None]*p-v[:,None]*d


def rms(r):
    return np.sqrt(np.mean(r[...,9:]**2,axis=-1))


def jack(n,x):
    return (x[1:]-x[0])*np.sqrt((n.sum()/n-1)/len(n)).reshape((-1,)+(1,)*(x.ndim-1))


def draws(n,b):
    tot = b.sum(axis=0)
    return np.concatenate([(tot/n.sum())[None],(tot-b)/(n.sum()-n)[:,None,None]])


def evaluate(n,b,labels,info,train=6,profile=False):
    """b contains block sums for target and three donors, all relative to core."""
    x = draws(n,b)
    y,p,h,j = x.transpose(1,0,2)
    def sd(v):
        return np.linalg.norm(jack(n,v),axis=0)
    rows,components,grid = [],[],[]
    pair = []
    for method,extra in zip(NAMES,[None,h,j]):
        u,v,r = fit(y,p,extra,train)
        err = sd(r)
        z = r[0]/err
        score = rms(r)
        pair.append(score)
        out = dict(**info,train=train,model=method,sites=n.sum(),blocks=len(n),core=1-u[0]-v[0],
                   polish=u[0],extra=v[0],extra_se=sd(v),broad_z=z[5],
                   west_max=max(abs(z[6:9])),east_max=max(abs(z[9:])),error=score[0],error_se=sd(score))
        out["passes"] = bool(n.sum()>=20000 and max(abs(z[5:]))<3)
        rows.append(out)
        for k,name in enumerate(LABELS):
            components.append(dict(**info,train=train,model=method,contrast=name,observed=y[0,k],
                                   predicted=y[0,k]-r[0,k],difference=r[0,k],se=err[k],z=z[k]))
    hold = []
    for fold in (1,0):
        mask = (labels//1000)%2==fold
        training,test = [b[ix].sum(axis=0)/n[ix].sum() for ix in [mask,~mask]]
        pred = []
        for k in (2,3):
            u,v,_ = fit(training[[0]],training[[1]],training[[k]],train)
            pred.append(rms(test[0]-u[0]*test[1]-v[0]*test[k]))
        hold.append(pred[1]-pred[0])
    gap = pair[2]-pair[1]
    comp = dict(**info,train=train,sites=n.sum(),difference=gap[0],se=sd(gap),z=gap[0]/sd(gap),
                predict_even=hold[0],predict_odd=hold[1])
    if profile:
        for a in np.arange(33)/400:
            u,v,r = fit(y-a*j,(1-a)*p,(1-a)*h)
            z = r[0]/sd(r)
            k = 5+np.argmax(abs(z[5:]))
            grid.append(dict(**info,jinan=a,poland=(1-a)*u[0],shekshovo=(1-a)*v[0],
                             core=(1-a)*(1-u[0]-v[0]),largest=LABELS[k],max_z=abs(z[k]),
                             passes=bool(n.sum()>=20000 and abs(z[k])<3)))
    return rows,components,comp,grid


def simulations(means,cov,mode,sites):
    """Generate with different reference people from those used to classify."""
    rng = np.random.default_rng(12182026)
    reps = 10000
    p,h,j,H,J = means
    out = []
    def draw(name,a,u,v,w):
        y = u*p+v*H+w*J+rng.multivariate_normal(np.zeros(len(p)),cov,size=reps)
        gap = rms(fit(y,p,j)[2])-rms(fit(y,p,h)[2])
        return dict(mode=mode,sites=sites,equivalent=a,truth=name,poland=u,shekshovo=v,jinan=w,
                    trials=reps,choose_europe=int((gap>0).sum()),choose_extra=int((gap<0).sum()),
                    tied=int((gap==0).sum()),median_gap=np.median(gap))
    out.append(draw("Poland_only",0,.31,0.,0.))
    for a in (.01,.03,.05):
        u,v,_ = fit((.31*p+a*J)[None],p[None],H[None])
        out.append(draw("European",a,u[0],v[0],0.))
        out.append(draw("Additional",a,.31,0.,a))
    return out
