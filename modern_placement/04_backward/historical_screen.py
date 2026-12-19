"""Screen historical observations on the frozen modern spans, then fit tract models."""
import base64
from collections import defaultdict
import ctypes as C
from pathlib import Path
import sys
import zlib
import numpy as np
from common import OUT, WORK, N, PERIOD, compile_tool, sources, table, save, require
from history import eligible, lock, unpack

COLUMNS = ['n','tv','z','ztv','ratio','zero','one']
TRACT = ['gain','tv_gain','post_left','post_right','priority','balanced']
HEADER = ['seed','id']+[side+'_'+k for side in ('left','right') for k in COLUMNS]+TRACT


def encode(a):
    return base64.b85encode(zlib.compress(np.packbits(a,bitorder='little').tobytes())).decode('ascii')


def decode(s,n):
    data = zlib.decompress(base64.b85decode(s))
    bits = np.unpackbits(np.frombuffer(data,'u1'),bitorder='little')
    require(len(bits)==((n+7)//8)*8 and not bits[n:].any(),'Mask')
    return bits[:n].astype(bool)


def kernel():
    lib = C.CDLL(compile_tool('direct')).centers
    b,i,d = [np.ctypeslib.ndpointer(dtype=x,flags='C_CONTIGUOUS') for x in ('u1','i4','f8')]
    lib.argtypes = [C.c_int]*4+[b,i,i,d,d,b,b,d]
    lib.restype = None
    return lib


def data(cache):
    lock()
    t,files = sources(cache)
    with np.load(files['matrix']) as z:
        packed = np.ascontiguousarray(z['packed_mat'])
    with np.load(WORK/'map.npz') as z:
        q,tv,cm = (z[k] for k in ('q','tv','cm'))
    return packed,q,tv,cm


def raw(packed,idx,loci):
    return ((packed[idx[:,None],loci//4] >> (6-2*(loci%4)).astype('u1'))&3)


def groups():
    return {r['window']:[int(r[k]) for k in ('left','mid','right')] for r in table('windows')}


def modern_data():
    grids = {}
    for tag in ('AA','AB','BB'):
        with np.load(WORK/(tag+'.npz')) as z:
            grids[tag] = z['loc'],z['g'],z['p']
    return grids


def template(row,grids,w,q):
    tag = row['grid']
    loc,g,p = grids[tag]
    l,m,h = np.searchsorted(loc,w[row['window']])
    def number(k):
        return int(k[1:])+(N[0] if tag=='AB' and k[0]=='B' else 0)
    a,b = g[number(row['a']),l:h],g[number(row['b']),l:h]
    f = q[loc[l:h]]
    use = (a<3)&(b<3)&(a+b!=2)&(f>=.05)&(f<=.95)
    ix = np.flatnonzero(use)+l
    return loc[ix].astype('i4'),int(np.sum(ix<m)),(a[use]+b[use]>2).astype('u1'),p[ix]


def metrics(a,y,p,q,tv):
    # Numerical reference for the C++ search and for the added ancient pairs.
    # y holds allele fractions, with NaN for missing calls.
    use = np.isfinite(y)&np.isfinite(a)
    delta = np.where(use,a-p,0.)
    residual = delta*np.where(use,y-q,0.)
    var = delta**2*q*(1-q)
    den = (use*(p+q-2*p*q)).sum(-1)
    s = residual.sum(-1)
    return np.stack((use.sum(-1),(use&tv).sum(-1),
                     s/np.sqrt(np.maximum(1e-15,var.sum(-1))),
                     (residual*tv).sum(-1)/np.sqrt(np.maximum(1e-15,(var*tv).sum(-1))),
                     1-2*s/np.maximum(1e-15,den),
                     (residual*(a==0)).sum(-1),(residual*(a==1)).sum(-1)),axis=-1)


def both(a,y,p,q,tv,mid):
    return np.stack([metrics(a[...,k],y[...,k],p[k],q[k],tv[k])
                     for k in (slice(None,mid),slice(mid,None))],axis=-2)


def assess(v,cut=2.5):
    adequate = (v[...,0]>=25)&(v[...,1]>=5)
    return adequate,(adequate & (v[...,2]>=cut)&(v[...,3]>1.e-12))


def model(cm,mis,e0):
    # Forward likelihood in units of the all-background likelihood.
    # The backward recursion yields marginal probabilities within the window.
    lr = np.exp(mis*np.log(.75)+(1.-mis)*np.log((1.-.75*e0)/(1.-e0)))
    gap = np.maximum(0,np.diff(cm.astype(float)))
    enter,leave = 1.-np.exp(-.004*gap),1.-np.exp(-.08*gap)
    state = .015
    gain = 0.
    prob = []
    for i,x in enumerate(lr):
        if i:
            state = (1.-state)*enter[i-1]+state*(1.-leave[i-1])
        size = 1.-state+x*state
        gain += np.log(size)
        state *= x/size
        prob.append(state)
    beta = 1.
    for i in range(len(prob)-1,-1,-1):
        alpha = prob[i]
        prob[i] = alpha*beta/(1.-alpha+alpha*beta)
        if i:
            x = lr[i]*beta
            beta = (leave[i-1]+(1.-leave[i-1])*x)/(1.-enter[i-1]+enter[i-1]*x)
    return float(gain),np.array(prob)


def fit(a,y,q,tv,cm,mid):
    use = np.isfinite(a)&np.isfinite(y)
    mismatch = a+y-2*a*y
    e0 = a+q-2*a*q
    gain,prob = model(cm[use],mismatch[use],e0[use])
    v = use&tv
    tv_gain,_ = model(cm[v],mismatch[v],e0[v])
    split = int(use[:mid].sum())
    left = prob[:split].max(initial=0.)
    right = prob[split:].max(initial=0.)
    return gain,tv_gain,left,right


def fraction(g):
    return np.where(g==3,np.nan,g*.5)


def detail(row,person,v,a,y,q,tv,cm,mid):
    values = fit(a,y,q,tv,cm,mid)
    priority = min(values[:2])>0 and min(values[2:])>=.5
    balanced = (v[:,5:].sum(0)>0).all()
    item = dict(seed=row['seed'],id=person)
    for side,nums in zip(('left','right'),v):
        for k,x in zip(COLUMNS,nums):
            item[side+'_'+k] = int(x) if k in ('n','tv') else round(float(x),8)
    item.update(dict(zip(TRACT,[round(float(x),8) for x in values]+[int(priority),int(balanced)])))
    return item


def screen(cache,pilot=False):
    packed,q,tv,cm = data(cache)
    grids,w = modern_data(),groups()
    people = eligible()
    idx = np.array([int(r['idx']) for r in people],'i4')
    labels = np.array([r['coverage'] for r in people])
    strata = [(k,np.flatnonzero(labels==k)) for k in ('low','middle','high')]
    fn = kernel()
    v = np.empty((len(idx),2,7),'f8')
    rng = np.random.default_rng(1850)
    controls = defaultdict(lambda:np.zeros(4,'i8'))
    masks,hits = [],[]
    seeds = table('seeds')
    if pilot:
        seeds = seeds[::80]
    for num,row in enumerate(seeds):
        pos,mid,a,p = template(row,grids,w,q)
        f,t = q[pos],tv[pos]
        fn(len(idx),packed.shape[1],len(pos),mid,packed,idx,pos,f,p,a,t.view('u1'),v)
        possible,passed = assess(v)
        joint = possible.all(1)
        left,right = passed.T
        weaker = assess(v,1.5)[1].all(1)
        masks.append(dict(seed=row['seed'],sites=len(pos),mid=mid,enough=int(joint.sum()),
            left=int(left.sum()),right=int(right.sum()),both=int((left&right).sum()),
            possible_mask=encode(joint),left_mask=encode(left),right_mask=encode(right),
            weaker_mask=encode(weaker)))
        ix = np.flatnonzero(left&right)
        sampled = np.concatenate([rng.choice(sel,8,replace=False) for _,sel in strata])
        y = fraction(raw(packed,idx[sampled],pos))
        require(np.allclose(both(a,y,p,f,t,mid),v[sampled],atol=1e-10),row['seed'])
        simulated = np.where((rng.random(y.shape)<.5)&np.isfinite(y),a,y)
        rec = assess(both(a,simulated,p,f,t,mid))[1].all(1)
        for k,(coverage,_) in enumerate(strata):
            part = slice(k*8,k*8+8)
            subset = sampled[part]
            controls[row['grid'],coverage] += (8,joint[subset].sum(),(left&right)[subset].sum(),rec[part].sum())
        for i,y in zip(ix,fraction(raw(packed,idx[ix],pos))):
            hits.append(detail(row,people[i]['id'],v[i],a,y,f,t,cm[pos],mid))
        if (num+1)%1000==0:
            print('Starts',num+1,'matches',len(hits),flush=True)
    print(len(masks),'starts',len(hits),'matches',sum(r['priority'] for r in hits),'priorities',flush=True)
    if not pilot:
        save('masks',masks)
        save('hits',hits,HEADER)
        save('power',[dict(grid=tag,coverage=coverage,total=z[0],enough=z[1],original=z[2],planted=z[3])
                      for (tag,coverage),z in sorted(controls.items())])


if __name__=='__main__':
    screen(Path(sys.argv[-1]),'--pilot' in sys.argv)
