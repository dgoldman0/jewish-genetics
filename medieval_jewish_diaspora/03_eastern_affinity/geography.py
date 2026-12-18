"""Separate the ability to detect a perturbation from the ability to identify its source."""
from panel import EAST, FIT, MED, PROXIES, Panel, np, save
from moments import Sums, influences, mix, slope

DRAWS = 10000
DOSES = (0,.01,.03,.05)
SEED = 20703


def classify(x,templates,inv,upper):
    """Return squared-distance gain relative to zero, conditional on the covariance."""
    norm = np.sum((templates@inv)*templates,axis=1)
    prod = x@inv@templates.T
    fraction = np.clip(prod/norm,0,upper)
    return fraction, 2*fraction*prod-fraction**2*norm


def project(sample,poland):
    # Additional source as a fraction of the entire target. Hold the observed
    # western moments fixed and refit the Polish weight for each new fraction.
    b = slope(sample[:,:5],poland[:5])
    return sample[:,5:]-b[:,None]*poland[5:], b


def main():
    p = Panel()
    g = p.groups
    base = g[MED[1]]
    axes = [g[k]-g["Basque"] for k in FIT]+[g[k]-g["Mbuti"] for k in EAST]
    ids = [(k,part,p.ids[k][j::2]) for k in PROXIES for j,part in enumerate(["training","test"])]
    save("proxy_split",[dict(proxy=k,role=part,people=",".join(ii)) for k,part,ii in ids])
    pools = [p.mean(ii) for _,_,ii in ids]
    mats = [g[MED[0]],g["Poland"]]+pools
    s = Sums(p,axes,mats+[base])
    rng = np.random.default_rng(SEED)
    results,sim,covariances,profiles = [],[],[],[]
    for mode,n,(y,d,*refs) in s.samples([s.project(x-base) for x in mats]):
        w,res = mix(y,[d])
        obs = res[0,5:]
        pseudo = influences(n,res[:,5:])
        cov = pseudo.T@pseudo
        assert np.linalg.cond(cov)<1e5
        inv = np.linalg.inv(cov)
        for key,row in zip(EAST,cov):
            covariances.append(dict(mode=mode,probe=key,**dict(zip(EAST,row))))
        samples = np.stack([x[0] for x in refs])
        projected,b = project(samples,d[0])
        templates = projected[::2]
        alpha = w[0,1]
        # Nonnegative European and baseline shares at the extremes imply
        # feasibility along each full template, from zero through the cap.
        cap = np.full(len(PROXIES),.10)
        for j,z in enumerate(b[::2]):
            if z>0:
                cap[j] = min(cap[j],alpha/z)
            if z<1:
                cap[j] = min(cap[j],(1-alpha)/(1-z))
        for name,vec in zip(["observed"]+[k+"_"+a for k,a,_ in ids],[obs,*projected]):
            profiles.append(dict(mode=mode,label=name,**dict(zip(EAST,vec))))
        def noise(m):
            return rng.multivariate_normal(np.zeros(len(obs)),cov,size=m)
        # Separate draws for the cutoff, empirical rejection rate and each alternative.
        threshold = np.quantile(classify(noise(2*DRAWS),templates,inv,cap)[1].max(axis=1),.95)
        null = classify(noise(DRAWS),templates,inv,cap)[1].max(axis=1)
        false_rate = np.mean(null>threshold)
        f,gain = classify(obs,templates,inv,cap)
        print(mode,n.sum(),"base",alpha,"null rejection",false_rate,"cutoff",threshold)
        for j,name in enumerate(PROXIES):
            results.append(dict(mode=mode,sites=n.sum(),proxy=name,base_poland=alpha,maximum=cap[j],
                                fitted=f[j],poland=alpha-f[j]*b[2*j],gain=gain[j],cutoff=threshold,
                                best=(j==np.argmax(gain)),passes=gain[j]>threshold,
                                p_max=(1+(null>=gain[j]).sum())/(DRAWS+1)))
            for dose in DOSES:
                if dose==0 and j:
                    continue
                if dose==0:
                    # Use a second explicit sample for the recorded confusion table.
                    x = noise(DRAWS)
                else:
                    mixed = ((1-dose)*alpha*d[0]+dose*samples[2*j+1])[None,:]
                    expected = mix(mixed,[d[:1]])[1][0,5:]
                    x = expected+noise(DRAWS)
                _,score = classify(x,templates,inv,cap)
                winner = score.argmax(axis=1)
                found = score.max(axis=1)>threshold
                correct = np.mean((winner==j)&found) if dose else np.mean(~found)
                sim.append(dict(mode=mode,source=name if dose else "none",fraction=dose,draws=DRAWS,
                                validation_fpr=false_rate,detected=found.mean(),correct=correct,
                                missed=int((~found).sum()),**{k:int(((winner==i)&found).sum())
                                                           for i,k in enumerate(PROXIES)}))
            print(name,round(f[j],4),round(gain[j],2),round(correct,3))
    save("geography",results)
    save("noise",covariances)
    save("profiles",profiles)
    save("recovery",sim)


if __name__=="__main__":
    main()
