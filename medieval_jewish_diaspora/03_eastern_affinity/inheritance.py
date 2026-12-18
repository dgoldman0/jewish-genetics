"""Measure eastern European affinity on one chromosome set and test the other set."""
from itertools import product
from panel import BASE, MED, PAIRS, TEST, Panel, freq, np, save
from moments import probes, Sums, N, mix

SEED = 960034
COUNT = 10000


def scores(p):
    g = p.groups
    panels = [g[x] for x in BASE["modern"]]
    axes = probes(g)
    result = []
    for k in MED[:2]:
        for i in p.ids[k]:
            x = freq(p.data[i][None,:])
            s = Sums(p,axes,panels+[x])
            mat = np.stack([s.project(v-panels[0]) for v in [x,*panels[1:]]])
            for label,parity in (("odd",1),("even",0)):
                use = s.labels//1000%2==parity
                for mode in ("all","tv"):
                    idx = slice(None) if mode=="all" else slice(1,None)
                    n = s.totals[use,idx].sum()
                    y,a,b = mat[:,use,idx].sum(axis=(1,2))/n
                    # The signed coordinate preserves rank near the simplex boundary.
                    # Report it alongside the nonnegative fit used to predict the residuals.
                    signed = np.linalg.lstsq(np.column_stack([a[:N],b[:N]]),y[:N],rcond=None)[0][1]
                    w,r = mix(y[None,:],[a[None,:],b[None,:]])
                    result.append(dict(person=i.split(".")[0],group=k,mode=mode,chromosomes=label,sites=n,
                                       european_axis=signed,constrained=w[0,2],
                                       **dict(zip(TEST,y[-4:])), **dict(zip(["res_"+x for x in TEST],r[0,-4:]))))
    return result


def standardize(a):
    a = a-a.mean(axis=0)
    return a/np.linalg.norm(a,axis=0)


def correlations(rows):
    rng = np.random.default_rng(SEED)
    results = []
    for scope in ("Erfurt_EU","both"):
        for omitted in product(*PAIRS):
            for mode in ("all","tv"):
                data = {(r["person"],r["chromosomes"]):r for r in rows if r["person"] not in omitted
                        and (scope=="both" or r["group"]==scope) and r["mode"]==mode}
                ids = sorted(set(i for i,_ in data))
                cols = ["european_axis"]+TEST+["res_"+t for t in TEST]
                odd,even = [standardize(np.array([[float(data[i,j][k]) for k in cols] for i in ids]))
                            for j in ("odd","even")]
                # Preserve dependence between the two halves of each person's response.
                ix = rng.permuted(np.tile(np.arange(len(ids)),(COUNT,1)),axis=1)
                for j,key in enumerate(cols[1:],1):
                    f,r = odd[:,0]@even[:,j], even[:,0]@odd[:,j]
                    observed = (f+r)/2
                    simulated = (even[ix,j]@odd[:,0]+odd[ix,j]@even[:,0])/2
                    p = (1+np.sum(np.abs(simulated)>=abs(observed)-1.e-13))/(1+COUNT)
                    results.append(dict(scope=scope,omitted="_".join(omitted),mode=mode,test=key,n=len(ids),
                                        odd_predicts_even=f,even_predicts_odd=r,mean_r=observed,p_two_sided=p,
                                        passes=(p<.05 and f>0 and r>0)))
    return results


if __name__=="__main__":
    rows = scores(Panel())
    save("individuals",rows)
    save("inheritance",correlations(rows))
