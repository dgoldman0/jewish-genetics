"""Test the two copies of chromosome 1 in the Tàrrega man against the Dobrić library."""
from collections import Counter
from types import SimpleNamespace as NS
import cyvcf2
import h5py
import numpy as np

from register import SRC, WORK, R, D, F, check, save, rows
from evidence import (inputs, people, interval_counts, readings, usable, likelihood, posterior,
                      draw, q95, stats, fmt)
from recount import LO, HI

ASSAYS = (F,"I14852.AG")
NAMES = ("shared","other")


def bounds():
    def one(name,match):
        v, = [r for r in rows(SRC/(name+".tsv")) if match(r)]
        return v
    a = one("candidates",lambda r:r["ref"]=="4b/392")
    check((a["a"],a["b"],a["chrom"],a["raw"],a["masked"],int(a["start_bp"]),int(a["end_bp"]))==
          (D,R,"1","0","0",LO,HI),"Selected call")
    v = one("verdict",lambda r:r["ref"]==a["ref"])
    check(v["check"]=="sparse" and v["audit"]=="pass" and float(a["density"])<220,"Earlier checks")
    for name in ("early","family"):
        one(name,lambda r:r["ch"]=="1" and int(r["start_bp"])<=LO and int(r["end_bp"])>=HI and
            (name=="family" or {r["iid1"],r["iid2"]}=={R,F}))
    return (float(a["start_cm"])+float(a["end_cm"]))/2


def variants(paths,dest):
    mid = bounds()
    with h5py.File(paths["grid_1"]) as z:
        grid = z["variants/POS"][:]
        ix = np.where((grid>=LO)&(grid<=HI))[0]
        check(len(ix)==945 and (np.diff(grid)>0).all() and grid[ix[0]]==LO and grid[ix[-1]]==HI,
              ("Original interval",len(ix),grid[ix[0]],grid[ix[-1]]))
        grid = grid[ix]
        ref,alt = (z["variants/"+s][ix].astype(str) for s in ("REF","ALT"))
        ids = list(z["samples"][:].astype(str))
        ri = ids.index(R)
        g0 = z["calldata/GT"][ix,ri,:].sum(1)
        good0 = z["calldata/GP"][ix,ri,:].max(1)>=.99
    with np.load(paths["extra_"+D]) as z:
        dg = z["gt"][ix].sum(1)
        good = z["gp"][ix].max(1)>=.99
    with np.load(paths["map.npz"]) as m:
        t = m["take"]
        t = t[m["chrom"][t]==1]
        pos,cm = m["bp"][t],m["cm"][t]
        panel = m["bp"][m["chrom"]==1]
    refv = cyvcf2.VCF(str(paths["donor1"]))
    prev = cyvcf2.VCF(str(paths["te1"]))
    check(prev.samples==ids and len(ids)==32,"Medieval order")
    groups = {r["sample"]:r["super_pop"] for r in rows(paths["meta"])}
    eu = np.array([groups[k]=="EUR" for k in refv.samples])
    check(eu.sum()==503 and len(eu)==2504,"Donor roster")
    region = f"1:{LO}-{HI}"
    count = Counter(r.POS for r in refv(region))
    rows1 = []
    for r in refv(region):
        if count[r.POS]!=1:
            continue
        x = r.genotype.array()
        check(len(r.ALT)==1 and len(r.REF)==len(r.ALT[0])==1 and x[:,2].all() and
              x.min()>=0 and x.max()<=1,"Reference alleles")
        a = x[eu,:2].reshape(-1)
        if .05<=a.mean()<=.95 or r.POS in grid:
            rows1.append((r.POS,r.REF,r.ALT[0],a.astype("u1")))
    bp,first,second,haps = (np.array(x) for x in zip(*rows1))
    check((np.diff(bp)>0).all() and np.all(np.diff(pos)>0),"Variant order")
    tv = np.isin(first,list("AG"))!=np.isin(second,list("AG"))
    gt = np.zeros((3,len(bp),2),int)
    ok = np.zeros((3,len(bp)),bool)
    ix = np.array([ids.index(x) for x in (R,*ASSAYS)])
    idx = {p:i for i,p in enumerate(bp)}
    for r in prev(region):
        if r.POS not in idx:
            continue
        j = idx[r.POS]
        check((r.REF,r.ALT)==(first[j],[second[j]]),"Biallelic bases")
        x = r.genotype.array()[ix]
        check(x[:,2].all() and x.min()>=0 and x.max()<=1,"Phased calls")
        gt[:,j] = x[:,:2]
        gp = r.format("GP")[ix]
        ok[:,j] = gp[np.arange(3),x[:,:2].sum(1)]>=.99
        check((ok[:,j]==(gp.max(1)>=.99)).all(),"Dosage")
    refv.close()
    prev.close()
    _,a,b = np.intersect1d(bp,grid,assume_unique=True,return_indices=True)
    check(len(a)==945 and (first[a]==ref[b]).all() and (second[a]==alt[b]).all(),"Grid alleles")
    check((g0[b]==gt[0,a].sum(1)).all() and (good0[b]==ok[0,a]).all(),"Grid genotypes")
    imp = np.full(len(bp),3)
    imp[a[good[b]]] = dg[b[good[b]]]
    d,r = [interval_counts(bp,first,second,WORK/(nm+".npz"),1) for nm in ("I26709",R)]
    qc = []
    for name,v,g in [(D,d,imp),(R,r,np.where(ok[0],gt[0].sum(1),3))]:
        for j in range(2):
            reads = v[:,j]
            hom = usable(reads)&(reads[:,:2].min(1)==0)&((g==0)|(g==2))
            wrong = hom & ((reads[:,1]>0)!=(g==2))
            check(hom.sum()>=50 and wrong.sum()<hom.sum()*.05,("Orientation",name,hom.sum(),wrong.sum()))
            qc.append(dict(person=name,arm=("primary","strict")[j],grid=len(grid),aligned=len(a),
                           homozygotes=int(hom.sum()),disagree=int(wrong.sum()),
                           tv=int((hom&tv).sum()),tv_wrong=int((wrong&tv).sum())))
    save(dest/"orientation.tsv",qc)
    freq = haps.mean(1)
    return NS(bp=bp,cm=np.interp(bp,pos,cm),h=haps.T,p=freq,common=(freq>=.05)&(freq<=.95),
              panel=np.isin(bp,panel),grid=np.isin(bp,grid),imp=imp,gt=gt,ok=ok,mid=mid,
              d=d,r=r,tv=tv,ref=first,alt=second)


def copies(gt,ok):
    """Opposing homozygotes are unusable. Double heterozygotes require concordant flanks."""
    x,y = gt.sum(2)
    both = ok.all(0)
    opp = both&(abs(x-y)==2)
    same = both&(x!=1)&~opp
    anchor = both&(x==1)&(y!=1)
    ab = np.flatnonzero(anchor)
    check(len(ab)>=5,"Too few phase anchors")
    strand = (gt[0,ab,0]!=y[ab]//2).astype(int)
    j = np.arange(len(x))
    k = np.searchsorted(ab,j)
    flank = (k>0)&(k<len(ab))&both&(x==1)&(y==1)
    left = strand[k-1]
    right = strand[np.minimum(k,len(ab)-1)]
    bridge = flank&(left==right)
    q = np.where(same,x//2,np.where(anchor,y//2,np.where(bridge,gt[0,j,left],-1)))
    return NS(q=np.array([q,np.where(q>=0,x-q,-1)]),anchor=anchor,bridge=bridge,
              same=same,opp=opp,switches=int((np.diff(strand)!=0).sum()))


def paired(g,dest):
    data = []
    for j,arm in enumerate(("primary","strict")):
        a,b = g.d[:,j],g.r[:,j]
        both = usable(a)&usable(b)&g.common
        q = posterior(b[None,:,0],b[None,:,1],np.clip(g.p,.001,.999))
        v = likelihood(a[:,0],a[:,1],np.clip(g.p,.001,.999),q)
        sel = (g.cm<g.mid)
        for name,u in (("all",both),("left",both&sel),("right",both&~sel),
                       ("outside_grid",both&~g.grid),("outside_both",both&~g.grid&~g.panel)):
            data.append(dict(arm=arm,region=name,n=int(u.sum()),tv_n=int((u&g.tv).sum()),
                             score=fmt(v[u].sum()),tv=fmt(v[u&g.tv].sum())))
    save(dest/"pair.tsv",data)
    m = g.common&usable(g.r[:,0])&usable(g.d[:,0])
    b = g.r[m,0]
    p = g.p[m]
    q = posterior(b[None,:,0],b[None,:,1],p)
    depth = g.d[m,0,:2].sum(1)
    rng = np.random.default_rng(131071)
    null = []
    for _ in range(32):
        a,c = draw(rng,g.h[:,m],128,2)
        alt = rng.binomial(depth,.01+.49*(a+c))
        null.extend(likelihood(depth-alt,alt,p,q).sum(1))
    save(dest/"pair_trials.tsv",(dict(trial=i,score=fmt(v)) for i,v in enumerate(null)))
    save(dest/"pair_control.tsv",[stats(null,float(data[0]["score"]))])


def measure(g,dest):
    info,table,conflicts,sim = [],[],[],[]
    for i,name in enumerate(ASSAYS,1):
        a = copies(g.gt[[0,i]],g.ok[[0,i]])
        info.append(dict(assay=name,opposed=int(a.opp.sum()),identical=int(a.same.sum()),
                         oriented=int(a.anchor.sum()),bridged=int(a.bridge.sum()),switches=a.switches))
        for j,arm in enumerate(("primary","strict")):
            v = g.d[:,j]
            gt = readings(v)
            use = g.common & usable(v) & (a.q[0]>=0)
            p = np.clip(g.p,.001,.999)
            left = g.cm<g.mid
            for s,label in enumerate(NAMES):
                copy = a.q[s]
                ll = likelihood(v[:,0],v[:,1],p,np.where(copy>=0,.01+.98*copy,.5))
                bad = use & (gt==2*(1-copy))
                for k in np.flatnonzero(bad):
                    conflicts.append(dict(assay=name,arm=arm,copy=label,bp=g.bp[k],cm=fmt(g.cm[k]),
                                          tv=int(g.tv[k]),ref=g.ref[k],alt=g.alt[k],r=v[k,0],a=v[k,1],
                                          expected_alt=copy[k],anchor=int(a.anchor[k]),bridge=int(a.bridge[k]),
                                          imputed_dobric=g.imp[k] if g.imp[k]<3 else "NA"))
                for subset,m in (("all",use),("left",use&left),("right",use&~left),("determined",use&~a.bridge),
                                 ("anchor",use&a.anchor),("outside_grid",use&~g.grid),("original",use&g.grid)):
                    high = m&(g.imp<3)
                    table.append(dict(assay=name,arm=arm,copy=label,subset=subset,n=int(m.sum()),
                                      tv_n=int((m&g.tv).sum()),score=fmt(ll[m].sum()),tv=fmt(ll[m&g.tv].sum()),
                                      resolved=int((m&(gt>=0)).sum()),conflicts=int((m&bad).sum()),
                                      tv_conflicts=int((m&bad&g.tv).sum()),imp=int(high.sum()),
                                      imp_conflicts=int((high&(g.imp==2*(1-copy))).sum())))
            if i==1 and j==0:
                sim = controls(g,a,use,table,dest)
    save(dest/"phase.tsv",info)
    save(dest/"copies.tsv",table)
    save(dest/"incompatible.tsv",conflicts,fields="assay arm copy bp cm tv ref alt r a expected_alt anchor bridge imputed_dobric".split())
    save(dest/"copy_controls.tsv",sim)


def controls(g,a,m,table,dest):
    rng = np.random.default_rng(1130713)
    depth = g.d[m,0,:2].sum(1)
    p,q = g.p[m],a.q[:,m]
    out = []
    for _ in range(32):
        h,j = draw(rng,g.h[:,m],128,2)
        result = []
        for first in (h,q[0],q[1]):
            alt = rng.binomial(depth,.01+.49*(first+j))
            result.append([likelihood(depth-alt,alt,p,.01+.98*x).sum(1) for x in q])
        out.append(result)
    null,s,o = np.concatenate(out,axis=-1)
    save(dest/"copy_trials.tsv",(dict(trial=i,shared=fmt(null[0,i]),other=fmt(null[1,i]),
                                       shared_true=fmt(s[0,i]),other_false=fmt(s[1,i]),
                                       shared_false=fmt(o[0,i]),other_true=fmt(o[1,i]))
                                 for i in range(null.shape[1])))
    peak = np.round(null.max(0),7)
    cut = q95(peak)
    return [dict(copy=name,**stats(peak,next(float(r["score"]) for r in table
                                            if r["copy"]==name and r["subset"]=="all")),
                 carrier_median=fmt(np.median(z[i])),carrier_above=int((z[i]>cut).sum()),
                 wins=int((z[i]>z[1-i]).sum())) for i,(name,z) in enumerate(zip(NAMES,(s,o)))]


def run(paths,dest):
    people(dest)
    g = variants(paths,dest)
    paired(g,dest)
    measure(g,dest)
    print("Medieval pair",rows(dest/"pair.tsv")[0],flush=True)


if __name__=="__main__":
    run(*inputs())
