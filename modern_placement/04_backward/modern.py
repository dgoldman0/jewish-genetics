"""Select modern windows genome-wide without reading any historical observations."""
from collections import Counter, defaultdict
import ctypes as C
from pathlib import Path
import sys
import numpy as np
from common import (WORK, SERIES, N, compile_tool, code, sources, strata,
                    table, save, require)


def kernel():
    lib = C.CDLL(compile_tool('pairs'))
    ptr = lambda t:np.ctypeslib.ndpointer(dtype=t,flags='C_CONTIGUOUS')
    u,f,i,d,b = map(ptr,[np.uint64,np.float32,np.int32,np.float64,np.uint8])
    lib.kin.argtypes = [C.c_int]*4+[u,f]
    lib.kin.restype = None
    lib.scan.argtypes = [C.c_int]*8+[u,u,b,d,b,f,i,i,C.c_void_p]
    lib.scan.restype = None
    return lib


def pack(x,values):
    w = (x.shape[1]+63)//64
    a = np.zeros((len(x),len(values),w),'u8')
    for k,v in enumerate(values):
        binary = np.packbits(x==v,axis=1)
        a[:,k].view('u1')[:,:binary.shape[1]] = binary
    return a


def likelihood(p):
    q = 1.-p
    odds = np.stack([1/q,.5/q,0*p,.5/q,.25/(p*q),.5/p,0*p,.5/p,1/p],1)
    return np.log(.008+.992*odds)


def setup(lib,t,tag,rng):
    with np.load(WORK/(tag+'.npz')) as z:
        loc,g,p,tv = (z[k] for k in ('loc','g','p','tv'))
    n,m = [N[int(a=='B')] for a in tag]
    offset = n if tag=='AB' else 0
    pairs = n*m if offset else n*(n-1)//2
    kin = np.zeros((n,m),'f4')
    a = pack(g,[0,1,2])
    lib.kin(n,m,offset,a.shape[-1],a,kin)
    excluded = int((kin>=.0884).sum())
    groups = defaultdict(list)
    for i in range(len(g)):
        key = ('Bray','Bray') if tag=='BB' or i>=N[0] else (t['labels'][i]['broad'],t['labels'][i]['population'])
        groups[key].append(i)
    perm = np.tile(np.arange(len(g),dtype='i4'),(4,1))
    for ix in groups.values():
        perm[1:,ix] = [rng.permutation(ix) for _ in range(3)]
    details = dict(grid=tag,pairs=pairs,excluded=excluded,retained=pairs-excluded,
                   movable=sum(len(ix) for ix in groups.values() if len(ix)>=2))
    return loc,g,likelihood(p),tv.astype('u1'),kin,perm,details


def spans(loc,tv):
    spans = []
    for r in table('windows'):
        l,m,h = np.searchsorted(loc,[int(r[k]) for k in ('left','mid','right')])
        if min(m-l,h-m)>=50 and min(tv[l:m].sum(),tv[m:h].sum())>=5:
            spans.append((r,l,m,h))
    return spans


def scalar(x,y,tv,lr):
    use = (x<3)&(y<3)
    a,b = x[use].astype(int),y[use].astype(int)
    hits = np.sum(np.abs(a-b)==2)
    valid = (len(a)>=50 and 10*len(a)>=9*len(x) and tv[use].sum()>=5 and np.sum(a+b!=2)>=32)
    score = lr[use,3*a+b].sum()
    return int(hits),float(score),bool(valid and score>=6)


def passes(x,y,tv,lr,mid):
    a,b = [scalar(x[s],y[s],tv[s],lr[s]) for s in (slice(None,mid),slice(mid,None))]
    return int(a[2] and b[2] and a[0]+b[0]<=1),a[1],b[1]


def injections(tag,sp,g,tv,lr,rng):
    result = []
    for _ in range(512):
        row,l,m,h = sp[rng.integers(len(sp))]
        if tag=='AB':
            i,j = rng.integers(N[0]),rng.integers(N[0],len(g))
        else:
            i,j = rng.choice(len(g),2,replace=False)
        x,y = g[i,l:h],g[j,l:h]
        z = y.copy()
        use = (x<3)&(y<3)
        z[use] = ((rng.random(use.sum())<.5*x[use]).astype('u1')+(rng.random(use.sum())<.5*y[use]))
        result.append([passes(x,b,tv[l:h],lr[l:h],m-l)[0] for b in (y,z)])
    original,planted = np.sum(result,axis=0)
    return dict(grid=tag,trials=len(result),original=original,planted=planted,
                adequate=int(original<.01*512 and planted>=.70*512))


def collect(lib,tag,bundle,short,rng):
    loc,g,lr,tv,kin,perm,summary = bundle
    n,z = kin.shape
    buf = np.empty(n*z,dtype=[('i','i4'),('j','i4'),('a','f8'),('b','f8')])
    sp = spans(loc,tv)
    shift = N[0] if tag=='BB' else 0
    audit = injections(tag,sp,g,tv,lr,rng)
    rows,found = [],[]
    if short:
        sp = sp[::max(1,len(sp)//15)][:15]
    for row,l,m,h in sp:
        x = np.ascontiguousarray(g[:,l:h])
        a,b = [pack(part,[0,2]) for part in (x[:,:m-l],x[:,m-l:])]
        totals = np.zeros(5,'i4')
        lib.scan(n,z,n if tag=='AB' else 0,len(x),h-l,m-l,a.shape[-1],b.shape[-1],a,b,x,
                 lr[l:h],tv[l:h],kin,perm,totals,buf.ctypes.data)
        require(totals[0]==totals[4],'Hit counter')
        rows.append(dict(grid=tag,window=row['window'],left=m-l,right=h-m,passes=totals[0],
                         shift1=totals[1],shift2=totals[2],shift3=totals[3]))
        for k,(i,j,s,t) in enumerate(buf[:totals[0]]):
            if k<2:
                passed,u,v = passes(x[i],x[j],tv[l:h],lr[l:h],m-l)
                require(passed and abs(s-u)+abs(t-v)<1e-8,'Scalar screen check')
            found.append((int(i+shift),int(j+shift),row['window'],round(float(s),6),round(float(t),6),tag))
    summary.update(windows=len(sp),passes=len(found),**{'shift'+str(i):sum(r['shift'+str(i)] for r in rows)
                                                       for i in range(1,4)})
    return rows,found,audit


def select(t,found,rng):
    windows = {r['window']:r for r in table('windows')}
    seen = defaultdict(list)
    retained = defaultdict(list)
    for i,j,key,a,b,tag in sorted(found,key=lambda r:(-min(r[3],r[4]),r[2],r[0],r[1])):
        r = windows[key]
        k = (i,j,r['chrom'])
        left = int(r['start_cm'])
        if any(abs(left-x)<12 for x in seen[k]):
            continue
        seen[k].append(left)
        block = strata(t,i,j)
        retained[key,tag,block].append(dict(window=key,grid=tag,stratum=block,a=code(i),b=code(j),
                                           left_lr=a,right_lr=b))
    out,counts = [],[]
    prior = t['starts']+t['regions']
    for (key,tag,block),hits in sorted(retained.items()):
        r = windows[key]
        old = sum(r['chrom']==x['chrom'] and int(x['start_bp'])<=int(r['end_bp']) and
                  int(x['end_bp'])>=int(r['start_bp']) for x in prior)
        for j in rng.permutation(len(hits))[:2]:
            out.append(dict(seed='M%05d'%(len(out)+1),**hits[j],chrom=r['chrom'],start_bp=r['start_bp'],
                            end_bp=r['end_bp'],prior_spans=old))
        counts.append(dict(window=key,grid=tag,stratum=block,nonoverlapping=len(hits),selected=min(2,len(hits))))
    return counts,out


def modern(short=False):
    t,_ = sources()
    lib = kernel()
    rng = np.random.default_rng(1349)
    windows,found,controls,totals = [],[],[],[]
    for tag in SERIES:
        data = setup(lib,t,tag,rng)
        rows,hits,audit = collect(lib,tag,data,short,rng)
        totals.append(data[-1])
        windows.extend(rows)
        found.extend(hits)
        controls.append(audit)
        print(totals[-1],audit,flush=True)
    if not short:
        counts,starts = select(t,found,rng)
        print(len(starts),Counter(x['stratum'] for x in starts),flush=True)
        for key,out in [('modern',totals),('modern_windows',windows),('implants',controls),
                        ('sampling',counts),('seeds',starts)]:
            save(key,out)


if __name__=='__main__':
    modern('--pilot' in sys.argv)
