"""Modern pair scans and within-population chromosome shuffles, using only public modern arrays."""
from argparse import ArgumentParser
from concurrent.futures import ThreadPoolExecutor
import ctypes
from hashlib import sha256
from time import monotonic
import subprocess
import numpy as np
from common import OLD, OUT, WORK, PANELS, CONTROL, ASH, PUBLIC, people, read, record, save, sha


def build():
    cpp = OLD/"scan.cpp"
    assert sha(cpp)=="def4790688c5d3d219cdd1a17ba4fc1085e19f74e881d6f6e06784399ccecf48"
    WORK.mkdir(exist_ok=True)
    file = WORK/"modern.so"
    subprocess.run(["g++","-std=c++17","-O3","-fopenmp","-shared","-fPIC",str(cpp),"-o",str(file)],check=True)
    fun = ctypes.CDLL(str(file)).scan
    i = ctypes.c_int
    def arr(t):
        return np.ctypeslib.ndpointer(dtype=t,flags="C_CONTIGUOUS")
    fun.argtypes = [i,i,i,arr(np.int32),arr(np.float64),arr(np.uint8),arr(np.uint8),arr(np.float64),
                    i,i,ctypes.c_uint32,i,i,arr(np.int32)]
    fun.restype = i
    return fun


class Grid:
    def __init__(self):
        files = [OLD/"outputs"/(k+".tsv") for k in ("people","alignment","search_inputs")]
        manifest = [record(f,PUBLIC) for f in files+[OLD/"scan.cpp"]]
        assert manifest[0]["sha256"]=="e06aff7ed5986fa57216a8fbfca5f5d2493ab0470e5eef96dbedf7613c139a6c"
        orig = read(files[2])
        manifest.extend(r for r in orig if r["source"].startswith("khazar3"))
        paths = [OLD/"work"/(key+".npz") for key in ("discovery","observed")]
        for path in paths:
            manifest.append(record(path,PUBLIC+" with GRCh37 grid from the archived Tàrrega search"))
        assert [v["sha256"] for v in manifest[-2:]]==[
            "e83cc40578bb9ad032b641c9e7ca02cdd263b7efa23f70ecde640827216d2893",
            "1f9f2fe8817360707903dabf2404567552fcaecb41862ecbe2e10b9e22a3fc60"]
        self.manifest = manifest
        with np.load(paths[0]) as f:
            self.ch,self.bp,self.cm,self.x = (f[k] for k in ("chrom","bp","cm","modern"))
        with np.load(paths[1]) as f:
            self.c,self.pos,self.hold = (f[k] for k in ("chrom","bp","modern"))
        self.ch = self.ch.astype(np.int32)
        self.x,self.hold = map(np.ascontiguousarray,(self.x,self.hold))
        alignment = read(files[1])[0]
        def fingerprint(c,bp):
            return sha256(np.column_stack([c,bp]).astype("<i4").tobytes()).hexdigest()
        assert fingerprint(self.ch,self.bp)==alignment["search_sha256"]
        assert fingerprint(self.c,self.pos)==alignment["unused_sha256"]
        assert len(self.ch)==94891 and len(self.c)==97897 and len(self.x)==len(self.hold)==325
        key = self.c.astype(np.int64)*10**9+self.pos
        main = self.ch.astype(np.int64)*10**9+self.bp
        assert (np.diff(key)>0).all() and not np.intersect1d(key,main).size
        self.lo = np.searchsorted(key,main)
        self.hcm = np.empty(len(key))
        self.maps = []
        for chrom in range(1,23):
            k,v = self.ch==chrom,self.c==chrom
            self.hcm[v] = np.interp(self.pos[v],self.bp[k],self.cm[k])
            self.maps.append(dict(chrom=chrom,discovery=k.sum(),check=v.sum(),cm=np.ptp(self.cm[k])))
        self.pool = self.freq(self.x)
        self.fun = build()

    def freq(self,x,prior=0):
        n = (x<3).sum(0)*2.
        ac = np.where(x<3,x,0).sum(0).astype(float)
        if prior:
            ac += prior*self.pool
            n += prior
        return np.clip(ac/np.maximum(n,1),.01,.99)

    def calls(self,a,b,h,g,f):
        out = np.empty((20000,5),np.int32)
        s = self.fun(len(self.ch),len(a),len(b),self.ch,self.cm,a,b,f,0,1,0,1,len(out),out)
        assert s>=0
        for _,i,j,l,r in out[:s]:
            size = round(float(self.cm[r]-self.cm[l]),3)
            if size<8:
                continue
            sl = slice(self.lo[l],self.lo[r])
            n,op,valid = validate(h[i,sl],g[j,sl])
            yield i,j,dict(chrom=self.ch[l],start_bp=self.bp[l],end_bp=self.bp[r],cm=size,
                           markers=r-l+1,unused=n,opposite=op,passes=valid)


def validate(x,y):
    called = (x<3)&(y<3)
    n = int(called.sum())
    op = int((((x==0)&(y==2))|((x==2)&(y==0))).sum())
    return n,op,n>=75 and op*100<=n


def observed(grid):
    book = people()
    result = []
    for panel in PANELS+CONTROL+(ASH,):
        left = [i for i in book if book[i][0]==panel]
        right = [i for i in book if book[i][0]==ASH]
        for method in ("pool","regularized"):
            for side in ("Western_Ashkenazi","Eastern_Ashkenazi"):
                col = [j for j in right if book[j][1]==side]
                freq = grid.pool if method=="pool" else (grid.freq(grid.x[left],20)+grid.freq(grid.x[col],20))/2
                for i,j,hit in grid.calls(grid.x[left],grid.x[col],grid.hold[left],grid.hold[col],freq):
                    if panel==ASH and left[i]>=col[j]:
                        continue
                    result.append(dict(method=method,panel=panel,left=left[i],right=col[j],side=side,**hit))
    save("segments",result)
    save("map",grid.maps)
    save("search_inputs",grid.manifest)


def shuffle(grid,reps,workers):
    book = people()
    dest = [i for i in book if book[i][0]==ASH]
    d,h = grid.x[dest],grid.hold[dest]
    output = []
    for group,panel in enumerate(PANELS):
        src = [i for i in book if book[i][0]==panel]
        for width in (1,2):
            first = grid.ch*1000+np.floor(grid.cm/width).astype(int)
            second = grid.c.astype(int)*1000+np.floor(grid.hcm/width).astype(int)
            blocks = np.union1d(first,second)
            ii,jj = (np.searchsorted(blocks,k) for k in (first,second))
            def one(k):
                rng = np.random.default_rng(90210+group*10000+width*1000+k)
                perm = rng.permuted(np.tile(src,(len(blocks),1)),axis=1)
                x = np.ascontiguousarray(grid.x[perm[ii],np.arange(len(ii))[:,None]].T)
                y = np.ascontiguousarray(grid.hold[perm[jj],np.arange(len(jj))[:,None]].T)
                calls = [r["cm"] for i,j,r in grid.calls(x,d,y,h,grid.pool) if r["passes"]]
                return dict(panel=panel,width=width,trial=k,n8=len(calls),n12=sum(v>=12 for v in calls),
                            cm=round(sum(calls),3))
            with ThreadPoolExecutor(workers) as pool:
                output.extend(pool.map(one,range(reps)))
            print(panel,width,reps,round(monotonic()-start,2),flush=True)
    if reps==99:
        save("shuffles",output)


if __name__=="__main__":
    parser = ArgumentParser()
    parser.add_argument("--pilot",action="store_true")
    args = parser.parse_args()
    start = monotonic()
    grid = Grid()
    observed(grid)
    shuffle(grid,3 if args.pilot else 99,6)
