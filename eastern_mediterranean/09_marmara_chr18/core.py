"""Verified read counts, sampled alleles and windows shared by both investigations."""
import sys
from types import SimpleNamespace as NS

import numpy as np

from prepare import OUT, SOURCE, WOMAN, INFANT, BOY, TRIO, NAMES, check, rows, save, verify

C = 18
START, MID, END = 49., 54.25, 59.5
WIDTH = END-START
LENGTHS = (3.,4.,5.25,6.)
FIXED = {"first":(0.,5.25),"second":(5.25,10.5),"full":(0.,10.5)}
TESTS = tuple((i/4,i/4+length) for length in LENGTHS for i in range(round((WIDTH-length)*4)+1))
BOUNDS = np.asarray([*TESTS,*FIXED.values()])
N = 2048
K = 256


def rounded(v):
    return round(float(v),7)


def percentile(x, q=.95):
    return float(np.quantile(x,q,method="higher"))


def biological_calls(path):
    # The two submitted libraries are unphased. The diploid rule matches the earlier caller.
    r = np.load(path,mmap_mode="r")
    check(r.shape==(1243531,1,3),"Read matrix")
    a,b,other = r[:,0].astype(np.int32).T
    depth = a+b
    high, low = np.log(.99), np.log(.01)
    values = np.column_stack([b*high+a*low,depth*np.log(.5),a*high+b*low])
    gt = values.argmax(1).astype("i1")
    values.sort(axis=1)
    gt[(depth<6)|((values[:,2]-values[:,1])<np.log(20))] = -1
    return NS(a=a,b=b,other=other,depth=depth,g=gt)


def inputs(old,woman,infant):
    pins = {p["file"]:p for p in rows(OUT/"inputs.tsv")}
    for path,key in [(old/"wide/panel.npz","wide/panel.npz"),(old/"late/panel.npz","late/panel.npz"),
                     (infant/"map.npz","map.npz"),(woman/"I14820.npy","I14820.npy"),
                     (infant/"I14844.npy","I14844.npy"),
                     (SOURCE/"pedigree_model.py","03_adaptive_kinship/pedigree_model.py")]:
        verify(path,pins[key])
    for name in ("references","reserved","conflicts"):
        key, = [k for k in pins if k.endswith("/"+name+".tsv")]
        verify(SOURCE/(name+".tsv"),pins[key])
    sys.path.insert(0,str(SOURCE))
    import pedigree_model
    with np.load(infant/"map.npz") as m:
        p = NS(**{k:m[k] for k in ("take","cm","chrom","bp","tv","first","second")})
    t = p.take
    check(len(t)==1145078 and np.all(np.diff(t)>0) and len(p.bp)==1243531,"Public map")
    check(np.all(np.diff(p.chrom.astype("i8")*10**9+p.bp)>0) and
          np.array_equal(p.tv,~np.isin(p.first+p.second,[136,151])),"Marker axes and transversions")
    p.is_grid = np.zeros(len(p.bp),bool)
    p.is_grid[t] = True
    p.regular = ~(((p.chrom==6)&(p.bp>=25000000)&(p.bp<=35000000)) |
                  ((p.chrom==8)&(p.bp>=7000000)&(p.bp<=13000000)))
    p.block = [np.flatnonzero(p.chrom==ch) for ch in range(1,23)]
    check(all(np.all(np.diff(p.cm[ii])>=0) for ii in p.block),"Map order")
    x,y = biological_calls(woman/"I14820.npy"),biological_calls(infant/"I14844.npy")
    people = {r["id"]:r for r in rows(OUT/"people.tsv")}
    targets = [i for i,r in people.items() if r["role"] in ("query","boy")]
    with np.load(old/"wide/panel.npz") as m:
        names = list(m["genetic_id"].astype(str))
        wide = m["packed_mat"]
    with np.load(old/"late/panel.npz") as m:
        later = list(m["genetic_id"].astype(str))
        packed = m["packed_mat"]
    check(len(names)==len(set(names))==392 and len(later)==len(set(later))==130,"Historical panels")
    check(set(later)&set(people)==set(targets)|{WOMAN,INFANT} and BOY in targets,"Roster")
    check(all(np.array_equal(packed[i],wide[names.index(k)]) for i,k in enumerate(later)),"Panel overlap")
    lut = ((np.arange(256)[:,None]>>np.array([6,4,2,0]))&3).astype("u1")
    cache = {}
    def allele(i):
        if i not in cache:
            code = lut[wide[names.index(i)]].ravel()[:len(t)]
            check(not np.any(code==1),i)
            cache[i] = np.where(code==3,2,code//2).astype("u1")
        return cache[i]
    for k,r in ((WOMAN,x),(INFANT,y)):
        a = allele(k)
        same = (r.depth[t]>=3)&(r.other[t]==0)&((r.a[t]==0)|(r.b[t]==0))&(a<2)
        check(same.sum()>1000 and np.mean((r.a[t][same]>0)!=a[same])<.025,k)
    ref = rows(SOURCE/"references.tsv")
    blocked = {people[k]["family"] for k in TRIO}
    ids = {k:[v["id"] for v in ref if v["kind"]==k and v["family"] not in blocked] for k in NAMES}
    check([len(ids[k]) for k in NAMES]==[43,42],"Read references")
    for group in ("earlier","expanded"):
        ids[group] = [i for i,r in people.items() if r[group]=="1"]
    def frequencies(keys):
        a = np.zeros(len(t),"i2")
        b = np.zeros_like(a)
        for i in keys:
            v = allele(i)
            a += v==1
            b += v==0
        return a,b
    freq = {k:frequencies(v) for k,v in ids.items()}
    check(all(not set(v)&set(TRIO) for v in ids.values()),"Hold out the three families")
    for panel in ("earlier","expanded"):
        check(not {people[k]["family"] for k in ids[panel]} &
              {people[k]["family"] for k in targets},"Query family in earlier reference")
    return NS(p=p,x=x,y=y,people=people,targets=targets,ids=ids,freq=freq,allele=allele,
              model=pedigree_model)


def candidate_windows(p):
    yield C,START
    for ch,ii in enumerate(p.block,1):
        cm = p.cm[ii]
        i = int(np.ceil((cm[0]-START)/WIDTH))
        while START+(i+1)*WIDTH<=cm[-1]:
            a = START+i*WIDTH
            i += 1
            if ch==C and a<END+WIDTH and a+WIDTH>START-WIDTH:
                continue
            inside = ii[slice(*np.searchsorted(cm,[a,a+WIDTH]))]
            if len(inside) and p.regular[inside].all():
                yield ch,a


def indices(p,ch,lo,hi):
    ii = p.block[ch-1]
    return ii[slice(*np.searchsorted(p.cm[ii],[lo,hi]))]


def genotype_masks(d):
    x,y = d.x,d.y
    confident = (x.g>=0)&(y.g>=0)
    conflicts = confident & (np.abs(x.g-y.g)==2)
    ambiguous = confident & (x.g==1)&(y.g==1)
    good = confident & ~conflicts & ~ambiguous & (x.other==0)&(y.other==0)
    return NS(confident=confident,conflicts=conflicts,ambiguous=ambiguous,good=good,
              high=(x.depth>=10)&(y.depth>=10),first=(x.g==2)|(y.g==2))
