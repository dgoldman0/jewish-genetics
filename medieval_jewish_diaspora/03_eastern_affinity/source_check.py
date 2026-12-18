"""Exploratory check of the five geographic fits when the European reference changes."""
from panel import CHECK, DONORS, EAST, FIT, MED, PROXIES, Panel, np, save
from moments import Sums, influences, mix, se, slope
from geography import classify, project


def main():
    p = Panel()
    g = p.groups
    base = g[MED[1]]
    axes = [g[k]-g["Basque"] for k in FIT]+[g[k]-g["Mbuti"] for k in EAST]
    axes += [g[k]-g["Basque"] for k in CHECK]
    proxies = [p.mean(p.ids[k][j::2]) for k in PROXIES for j in (0,1)]
    rng = np.random.default_rng(441302)
    rows = []
    for other in DONORS[1:]:
        mats = [g[MED[0]],g["Poland"],g[other],*proxies]
        s = Sums(p,axes,mats+[base])
        for mode,n,(y,poland,alternative,*refs) in s.samples([s.project(x-base) for x in mats]):
            polish_signed = {}
            for model,d in (("Poland",poland),(other,alternative)):
                w,r = mix(y,[d])
                alpha = w[0,1]
                ref = np.stack([x[0,:13] for x in refs[::2]])
                templates,b = project(ref,d[0,:13])
                cap = np.full(len(PROXIES),.10)
                for j,z in enumerate(b):
                    if z>0:
                        cap[j] = min(cap[j],alpha/z)
                    if z<1:
                        cap[j] = min(cap[j],(1-alpha)/(1-z))
                pseudo = influences(n,r[:,5:13])
                cov = pseudo.T@pseudo
                inv = np.linalg.inv(cov)
                obs = r[0,5:13]
                f,gain = classify(obs,templates,inv,cap)
                null = rng.multivariate_normal(np.zeros(len(obs)),cov,size=20000)
                maxima = classify(null,templates,inv,cap)[1].max(axis=1)
                cut = np.quantile(maxima,.95)
                west = r[:,13:]
                val = max(abs(west[0]/se(n,west)))
                for j,k in enumerate(PROXIES):
                    # Paired, signed slope differences conditional on the two
                    # estimated covariance metrics. Refit both western projections.
                    q = refs[2*j]
                    prop = slope(q[:,:5],d[:,:5])
                    h = q[:,5:13]-prop[:,None]*d[:,5:13]
                    signed = ((h@inv)*r[:,5:13]).sum(axis=1)/((h@inv)*h).sum(axis=1)
                    if model=="Poland":
                        polish_signed[k]=signed
                    change = polish_signed[k]-signed
                    rows.append(dict(paired_with=other,model=model,mode=mode,sites=n.sum(),
                                     european_weight=alpha,max_validation_z=val,proxy=k,fitted=f[j],
                                     signed=signed[0],signed_se=se(n,signed),change=change[0],change_se=se(n,change),
                                     gain=gain[j],cutoff=cut,p_max=(1+(maxima>=gain[j]).sum())/20001))
    save("exploratory_geography",rows)


if __name__=="__main__":
    main()
