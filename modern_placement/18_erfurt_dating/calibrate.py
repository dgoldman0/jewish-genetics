"""Held-out recovery of conditional dates and splits after local modern pair selection."""
import ctypes as ct
import itertools
import sys
import time
import numpy as np
from scipy.spatial import cKDTree

from ledger import WORK, check, save, read
from endpoints import QUARTET, lr, verify
DATES = {4: (300,700,1050,1225,1500,1750), 5: (300,700,1050,1225)}
SETTINGS = {"primary":(0,28,1338.5), "core_only":(1,28,1338.5), "uniform":(2,28,1338.5),
            "errors":(3,28,1338.5), "short":(0,25,1288), "long":(0,30,1389)}
FEATURES = ("crossovers","phased","transversions","genotypes")
PAIRS = ("AB|CD","AC|BD","AD|BC")


def simulator(src, ends):
    lib = ct.CDLL(str(WORK/"simulate.so"))
    func = lib.sample
    val = np.ctypeslib.ndpointer(dtype=np.float64, flags="C_CONTIGUOUS")
    integer = np.ctypeslib.ndpointer(dtype=np.int8, flags="C_CONTIGUOUS")
    func.argtypes = [ct.c_int]*7 + [ct.c_double]*2 + [val] + [integer]*5 + [val,val,ct.POINTER(ct.c_int)]
    func.restype = ct.c_int
    with np.load(src/"aligned6.npz") as z:
        d = dict(z)
    truth = np.ascontiguousarray(np.vstack([d["bray"][list(QUARTET)], d["pat"]]), "i1")
    other = np.ascontiguousarray(truth[:4]-np.load(ends/"selected.npy"), "i1")
    check(np.isin(other, [0,1]).all(), "second copy")
    pool = np.load(ends/"donors.npy")
    # Fill missing alleles for simulated donors only. Target missingness stays fixed.
    i,j = np.where(pool == 3)
    pool[i,j] = (np.random.default_rng(18410).random(len(i)) < d["p"][j])
    check(np.isin(pool,[0,1]).all(), "donor library")
    ll = lr(np.where(d["original"], d["p"], .5))
    old, tv = d["original"].astype("i1"), d["btv"].astype("i1")
    cm = np.ascontiguousarray(d["cm"], "f8")
    check(truth.shape == (5,len(cm)) and other.shape == (4,len(cm)) and
          pool.shape == (922,len(cm)) and ll.shape == (len(cm),9) and
          tv.shape == old.shape == cm.shape and np.isfinite(ll).all(), "sampler dimensions")
    # Fixed masks preserve all three opportunities' site and transversion checks.
    for row in read(ends/"selection.tsv"):
        n, m, v = (int(row[k]) for k in ("n","sites","tv"))
        check(n>=50 and 10*n>=9*m and v>=5, "discovery coverage")
    def run(n, scenario, year, N, cap, seed):
        check(n in DATES and year in DATES[n] and 0 < N <= cap < 2**31, "sampling arguments")
        mode, gen, stamp = SETTINGS[scenario]
        root = (2000-year)/gen
        age = (2000-stamp)/gen if n==5 else 0.
        pairs = n*(n-1)//2
        samples = np.empty((N, 1+8*pairs))
        tries = ct.c_int()
        done = func(n,N,cap,seed,mode,len(cm),len(pool),root,age,
                    cm,tv,old,truth,other,pool,ll,samples,ct.byref(tries))
        check(0 <= done <= N, ("sampler",done))
        v = samples[:done]
        check(np.isfinite(v).all() and (v>=0).all() and np.isin(v[:,0],[0,1,2]).all(), "simulated lengths")
        return v, tries.value
    return run


def pilot(src,ends):
    start = time.monotonic()
    run = simulator(src,ends)
    for n in DATES:
        for s in ("primary","uniform","core_only"):
            for y in (DATES[n][0], DATES[n][-1]):
                t = time.monotonic()
                a,k=run(n,s,y,100,30000,18502+n+y)
                print(n,s,y,len(a),k,round(time.monotonic()-t,3))
    print("pilot", round(time.monotonic()-start,3),flush=True)


def predict(X, train, test, classes):
    # Equal-class weights for the split and for modern pre/post bins.
    nclass = len(classes)
    counts = np.bincount(train, minlength=nclass)
    check(counts.min() > 0, "absent label")
    votes = np.eye(nclass)[train] / counts
    raw = votes[X].sum(axis=1)
    ties = np.isclose(raw, raw.max(axis=1,keepdims=True), atol=1e-12, rtol=1e-12)
    probs = ties / ties.sum(1,keepdims=True)
    seen = np.bincount(test, minlength=nclass)
    check(seen.min()>0,"no test examples")
    matrix = np.eye(nclass)[test].T @ probs
    rate = np.diag(matrix)/seen
    se = np.sqrt(np.sum(rate*(1-rate)/seen))/nclass
    score = float(rate.mean())
    lowest = float(rate.min())
    fields = dict(accuracy=round(score,6), least=round(lowest,6), mc_se=round(float(se),6),
                  qualifies=int(score>=.8 and lowest>=.7 and seen.min()>=200))
    return fields, [dict(true_class=classes[j], predicted=classes[k], n=int(seen[j]),
                         credit=round(float(matrix[j,k]),6), fraction=round(float(matrix[j,k]/seen[j]),8))
                    for j in range(nclass) for k in range(nclass)]


def check_structure(data, n):
    # Every triple has two equal shortest extensions in each direction.
    pairs = list(itertools.combinations(range(n), 2))
    for side in range(2):
        exact = data[:,1+side*len(pairs):1+(side+1)*len(pairs)]
        check((exact>0).all(), "strict distances")
        for triple in itertools.combinations(range(n), 3):
            columns = [j for j,(x,y) in enumerate(pairs) if x in triple and y in triple]
            vals = np.sort(exact[:,columns], axis=1)
            check(np.array_equal(vals[:,0],vals[:,1]), "crossovers inconsistent with tree")


def calibrate(src,ends,dest,scenarios,N):
    dest.mkdir()
    run = simulator(src,ends)
    ledger, matrix, summary = [], [], []
    for setting in scenarios:
        start = time.monotonic()
        for n, years in DATES.items():
            sets, classes = [], []
            for sample in range(2):
                draws = []
                for j, year in enumerate(years):
                    seed = 180000 + 2000*list(SETTINGS).index(setting) + 100*n + 20*sample + j
                    batch, tried = run(n,setting,year,N,500*N,seed)
                    check(len(batch)==N, ("insufficient draws", setting,n,year,len(batch)))
                    draws.append(batch)
                    ledger.append(dict(scenario=setting,tips=n,sample=["train","test"][sample],year=year,
                                       seed=seed,proposed=tried,retained=len(batch)))
                all_rows = np.vstack(draws)
                check_structure(all_rows,n)
                y = np.repeat(np.arange(len(years)),N)
                classes.append((y, (y >= (4 if n==4 else 2)).astype(int), all_rows[:,0].astype(int)))
                sets.append(np.log1p(all_rows[:,1:]).reshape(len(y),4,-1))
            for q,feature in enumerate(FEATURES):
                training,testing = (data[:,q] for data in sets)
                tree = cKDTree(training)
                neighbors = tree.query(testing,k=51,workers=1)[1]
                labels = (years,("pre1300","post1400") if n==4 else ("300_700","1050_1225"), PAIRS)
                for j,task in enumerate(("date","coarse","split")):
                    keys = dict(scenario=setting,tips=n,features=feature,task=task)
                    stats, conf = predict(neighbors, classes[0][j], classes[1][j], labels[j])
                    summary.append(dict(**keys, chance=round(1/len(labels[j]),6), **stats))
                    matrix.extend(dict(**keys,**r) for r in conf)
        print(setting, round(time.monotonic()-start,2), "seconds", flush=True)
    save(dest/"draws.tsv",ledger)
    save(dest/"confusion.tsv",matrix)
    save(dest/"accuracy.tsv",summary)


if __name__ == "__main__":
    verify()
    src, ends = WORK/sys.argv[1], WORK/sys.argv[2]
    if len(sys.argv)==3:
        pilot(src, ends)
    else:
        calibrate(src,ends,WORK/sys.argv[3], list(SETTINGS) if sys.argv[4]=="all" else [sys.argv[4]],int(sys.argv[5]))
