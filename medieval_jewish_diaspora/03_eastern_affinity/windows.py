"""Genome-wide maxima from exact call masks, negative controls and one-copy insertions."""
import argparse
from panel import CONTROL, JEWS, MED, OUT, Panel, np, read, save

MATCHED = ["Sicily","Cyprus","Spain","Lebanon","Abruzzo","Syria","Ukraine_array","Lithuania","FR_control"]
SEED = 181223


def haploid(g,rng):
    assert g.max()<=2
    return np.where(g==1,rng.integers(0,2,g.shape,dtype=np.uint8)*2,g)


def calibration(p,rng,broader):
    array = p.kind=="array"
    g = p.groups
    ids = [i for k in (MATCHED if array else CONTROL) for i in p.ids[k]]
    rng.shuffle(ids)
    negative = np.stack([p.data[i] for i in ids])
    held = np.stack([p.data[i] for i in p.ids["Han"][8:]])
    han = p.mean(p.ids["Han"][:8])
    axes = [han-g[k] for k in ("Karitiana","Papuan")]
    base = (g["TSI"]+g["Druze"])/2
    valid = (negative<3).all(axis=0)&(held<3).all(axis=0)&np.isfinite(base+axes[0]+axes[1])
    if broader:
        axes = [g["Dai"]-g["Sardinian"],g["Oroqen"]-g["Basque"]]
        valid &= np.isfinite(axes[0]+axes[1])
    ix = np.flatnonzero(valid)
    ix = ix[np.argsort(p.block[ix],kind="stable")]
    neg = np.ascontiguousarray(negative[:,ix])
    # Each control copy is sampled from a different person, shared over the call masks.
    positive = haploid(held[:,ix],rng)//2 + haploid(neg[:len(held)],rng)//2
    if not array:
        neg = haploid(neg,rng)
        positive = haploid(positive,rng)
    return (ix,ids,np.concatenate((neg,positive)),base[ix],np.stack(axes)[:,ix])


def search(p,k,i,inputs,broader,original,follow):
    ix,ids,controls,base,axes = inputs
    use = np.flatnonzero(p.data[i][ix]<3)
    sites = ix[use]
    tv = p.tv[sites]
    labels,starts,n = np.unique(p.block[sites],return_index=True,return_counts=True)
    m = np.add.reduceat(tv.astype(int),starts)
    ok = (n>=200)&(m>=40)
    assert ok.any(),i
    x = np.empty((1+len(controls),len(use)),np.float32)
    x[0] = p.data[i][sites]
    for j,c in enumerate(controls):
        x[j+1] = c[use]
    if p.kind=="full":
        assert not np.any(x[0]==1)
    x *= .5
    b = base[use]
    x -= b
    variance = b*(1-b)/(2 if p.kind=="array" else 1)
    scores = []
    for mask in (1.,tv):
        for a in axes:
            v = a[use]*mask
            scale = np.sqrt(np.add.reduceat(variance*v*v,starts)[ok])
            assert (scale>0).all()
            raw = np.add.reduceat(x*v.astype(np.float32),starts,axis=1,dtype=np.float64)[:,ok]
            scores.append(raw/scale)
    scores = np.stack(scores)
    statistic = scores.min(axis=0)
    maxima = statistic.max(axis=1)
    top = statistic[0].argmax()
    loc = labels[ok][top]
    null = maxima[1:1+len(ids)]
    names = ("D_all","O_all","D_tv","O_tv") if broader else ("K_all","P_all","K_tv","P_tv")
    if i in original:
        old = original[i]
        code = int(old["chr"])*1000+int(old["start_cm"])//5
        j, = np.flatnonzero(labels[ok]==code)
        v = statistic[0,j]
        follow.append(dict(id=i,group=k,chr=old["chr"],start_cm=old["start_cm"],
                           original=old["peak"],broader=v,n=n[ok][j],tv=m[ok][j],
                           **dict(zip(names,scores[:,0,j])),
                           p_genome=(1+np.sum(null>=v))/(1+len(ids))))
    result = dict(panel=p.kind,group=k,id=i,eligible=ok.sum(),sites=n[ok].sum(),tv=m[ok].sum(),
                  chr=loc//1000,start_cm=5*(loc%1000),peak_n=n[ok][top],peak_tv=m[ok][top],
                  **dict(zip(names,scores[:,0,top])),peak=maxima[0],
                  p_genome=(1+np.sum(null>=maxima[0]))/(1+len(null)))
    return result,null,statistic[-4:]


def run(array,pilot,broader=False):
    p = Panel(array)
    rng = np.random.default_rng(SEED+array)
    inputs = calibration(p,rng,broader)
    original = {r["id"]:r for r in read(OUT/"windows.tsv") if r["passes"]=="True"} if broader else {}
    follow = []
    ids = inputs[1]
    targets = [(k,i) for k in (JEWS if array else MED) for i in p.ids[k]]
    assert len(targets)<=len(ids)
    if pilot:
        targets = targets[:2]
    people,nulls,power = [],[],[]
    for k,i in targets:
        person,null,positive = search(p,k,i,inputs,broader,original,follow)
        people.append(person)
        nulls.append(null)
        power.append(positive)
    # Offset rows in the shuffled control order. A rotation never uses a person twice.
    rotation = np.stack([np.roll(row,-j) for j,row in enumerate(nulls)])
    mx = rotation.max(axis=0)
    rank = int(np.floor(.05*(len(mx)+1)))
    cutoff = np.sort(mx)[-rank]
    for row,control,pos in zip(people,nulls,power):
        tail = (1+np.sum(mx>=row["peak"]))/(1+len(mx))
        # Strict exceedance handles ties at the maximum-score cutoff.
        assert (tail<=.05)==(row["peak"]>cutoff)
        row.update(p_panel=tail,cutoff=cutoff,passes=bool(tail<=.05 and row["p_genome"]<=.05 and row["peak"]>0),
                   p_bonferroni=min(1.,len(targets)*row["p_genome"]),
                   insertions=pos.size,recovered=int((pos>max(0,cutoff)).sum()))
        assert cutoff>=np.sort(control)[-rank]
    rotations = [dict(panel=p.kind,rotation=j,first_control=ids[j],maximum=x) for j,x in enumerate(mx)]
    print(p.kind,len(ids),len(people),sum(x["eligible"] for x in people),max(x["peak"] for x in people),cutoff,
          sum(x["passes"] for x in people),sum(x["recovered"] for x in people)/sum(x["insertions"] for x in people))
    return people,rotations,follow


if __name__=="__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--pilot",action="store_true")
    parser.add_argument("--broader",action="store_true")
    args = parser.parse_args()
    results = [run(grid,args.pilot,args.broader) for grid in (False,True)]
    if not args.pilot:
        prefix = "broader_" if args.broader else ""
        save(prefix+"windows",results[0][0]+results[1][0])
        save(prefix+"maxima",results[0][1]+results[1][1])
        if args.broader:
            save("peak_checks",results[0][2]+results[1][2])
