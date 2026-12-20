"""Compare the registered stretches with other positions on the same chromosome."""
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
from types import SimpleNamespace

import numpy as np

from prepare import STAGE, WORK, PRIOR, OUT, FOCAL, LATER, rows, save, check, sha, bindings
sys.path.insert(0, str(STAGE/"03_adaptive_kinship"))
from pedigree_model import engine, grid, infer, observation, segments, likelihood

BASES = np.frombuffer(b"ACGT", np.uint8)
REGIONS = ("outside","left","first","second","right")
SITES = np.dtype([("chrom","i4"), ("bp","i4"), ("cm","f8"), ("a","u1"), ("b","u1")])


def materials(old, full):
    directory = old/"work/wide"
    snp = old/"work/pilot.snp"
    for r in rows(PRIOR/"wide/inputs.tsv"):
        check(sha(snp if r["input_id"]=="pilot.snp" else directory/r["input_id"])==r["sha256"],r)
    check(sha(full)==next(r["sha256"] for r in rows(PRIOR/"inputs.tsv") if r["file"]==full.name), "2M map")
    def load(file, subset):
        with file.open() as stream:
            for line in stream:
                _,c,m,bp,a,b = line.split()
                if not subset or c in ("3","4","10"):
                    yield int(c),int(bp),100*float(m),ord(a),ord(b)
    pilot = np.fromiter(load(snp,False),dtype=SITES).view(np.recarray)
    check(len(pilot)==1145078, "Discovery map")
    archive = np.fromiter(load(full,True),dtype=SITES).view(np.recarray)
    g = grid(pilot)
    with np.load(directory/"panel.npz") as data:
        ids = list(data["genetic_id"].astype(str))
        check(ids == [r["id"] for r in rows(PRIOR/"wide/status.tsv")], "Roster")
        matrix = data["packed_mat"]
    return pilot,archive,g,ids,matrix


def chromosome(c, pilot, archive, g, ids, matrix):
    take = np.flatnonzero(pilot.chrom==c)
    g.bins = g.original[take]
    base = pilot[take]
    extra = archive[archive.chrom==c]
    positions,loc,cnt = np.unique(extra.bp,return_index=True,return_counts=True)
    other = extra[loc[(cnt==1) & ~np.isin(positions,base.bp)]]
    other = other[np.isin(other.a,BASES) & np.isin(other.b,BASES) & (other.a!=other.b)]
    other.cm = np.interp(other.bp,base.bp,base.cm)
    p = np.sort(np.concatenate([base,other]),order="bp").view(np.recarray)
    fixed = np.isin(p.bp,base.bp)
    check(np.array_equal(p.bp[fixed],base.bp) and np.all(np.isin(base.bp,positions)),"Autosomal map")
    check(np.all(np.diff(p.bp)>0) and np.all(np.diff(p.cm)>=0), "Chromosome order")
    def allele(k):
        vals = ((matrix[ids.index(k),take//4] >> (6-2*(take%4)).astype("u1")) & 3)
        check(not np.any(vals==1), k)
        return np.where(vals==3,2,vals//2).astype("u1")
    tv = ~np.isin(p.a+p.b, [ord("A")+ord("G"),ord("C")+ord("T")])
    return p, fixed, positions, tv, allele


def depth_table(code,p,fixed,called):
    person = code.split(".")[0]
    r, = rows(OUT/(person+"_qc.tsv"))
    later = code in LATER.get(int(r["chrom"]),())[:2]
    path = WORK/(person+(".npz" if later else ".npy"))
    check(r["id"]==code and r["counts_sha256"]==sha(path), person)
    if later:
        with np.load(path) as z:
            raw = z["depth"]
    else:
        raw = np.load(path,mmap_mode="r")
    ds = raw[p.bp-1].astype(np.int32)
    a = ds[np.arange(len(ds)),np.searchsorted(BASES,p.a)]
    b = ds[np.arange(len(ds)),np.searchsorted(BASES,p.b)]
    d = a+b
    minimum = 3 if later else 6
    high = ((ds.sum(1)==d) & (d>=minimum) & ((a==0)|(b==0)))[fixed] & (called<2)
    same = ((a[fixed]>0)==called)
    n, errors = int(high.sum()),int((high & ~same).sum())
    check(n>=50 and errors/n<(.05 if later else .025), (code,n,errors))
    # The same genotype likelihood and coverage threshold as in the interval study.
    ll = likelihood(a,d)
    geno = ll.argmax(0).astype("i1")
    ll.sort(axis=0)
    geno[(d<6) | (ll[2]<20*ll[1])] = -1
    return (raw, SimpleNamespace(a=a,depth=d,g=geno),
            dict(id=code,chrom=r["chrom"],grid=int(fixed.sum()),other=len(p)-int(fixed.sum()),
                 used=int((d>0).sum()),confident=int((geno>=0).sum()),unanimous=n,disagreed=errors))


def references():
    families = {r["id"]:r["family"] for r in rows(OUT/"families.tsv")}
    meta = {r["id"]:r for r in rows(PRIOR/"people.tsv") if r["id"] in families}
    exclude = {families[k] for a,b,_ in FOCAL.values() for k in (a,b)}
    cro = [r["id"] for r in rows(PRIOR/"reads/references.tsv")
           if r["croatian"]=="1" and families[r["id"]] not in exclude]
    def representatives(group):
        used = set(exclude)
        for k in sorted(group,key=lambda k:(-int(meta[k]["snps1240k"]),k)):
            if families[k] not in used:
                used.add(families[k])
                yield k
    west = list(representatives(k for k,v in meta.items() if v["site"].startswith("Erfurt")))
    mixed = list(representatives(cro))[:22]+west[:22]
    check(len(cro)==43 and 14<=len(mixed)<=45 and len({families[k] for k in mixed})==len(mixed),"References")
    ref = {"croatia":cro,"mixed":mixed}
    save(OUT/"references.tsv", (dict(group=group,id=k,family=families[k]) for group in ref for k in ref[group]))
    return ref


def scans(lib,c,p,fixed,tv,allele,g,samples,refs,target):
    id1,id2,lo,hi = target
    base = p[fixed]
    model = SimpleNamespace(chrom=base.chrom,cm=base.cm,tv=tv[fixed])
    x,y = [SimpleNamespace(a=s.a[fixed],depth=s.depth[fixed]) for s in samples]
    for group,names in refs.items():
        data = np.stack([allele(k) for k in names])
        freq = tuple((data==i).sum(0,dtype=np.int16) for i in (1,0))
        for arm in ("reads","tv","single"):
            pair = (allele(id1),allele(id2)) if arm=="single" else (x,y)
            obs = observation(lib,model,g,freq,*pair,tv=arm=="tv")
            cm = base.cm[obs.idx]
            for cost in ([10,8,12] if arm=="reads" else [10]):
                path,info = infer(lib,g,obs.score,cost)
                pieces = list(segments(g,path))
                check(all(cc==c for cc,*_ in pieces), "Other chromosome")
                overlap = sum(max(0,min(hi,b)-max(lo,a)) for _,a,b,_,_ in pieces)
                record = dict(chrom=c,group=group,arm=arm,cost=cost,sites=len(obs.idx),**info,
                              segments=",".join(f"{a}-{b}" for _,a,b,_,_ in pieces) or "none",
                              overlap_cm=float(overlap))
                mid = (lo+hi)/2
                for name,start,end in (("first",lo,mid),("second",mid,hi)):
                    keep = (cm>=start)&(cm<end)
                    record[name+"_sites"] = int(keep.sum())
                    record[name+"_loglr"] = round(float(obs.loglr[keep].sum()),6)
                yield record


def marker_checks(c,p,fixed,tv,x,y,lo,hi):
    both = (x.depth>0)&(y.depth>0)
    diff = (x.a.astype(float)*(y.depth-y.a)+y.a.astype(float)*(x.depth-x.a))/np.maximum(1.,x.depth*y.depth)
    called = (x.g>=0)&(y.g>=0)
    opposite = np.abs(x.g-y.g)==2
    cells = fixed.astype(int)*2+tv
    for s in (x,y):
        cells = 6*cells + np.searchsorted([1,2,5,9,14],s.depth)
    core = (p.cm>=lo)&(p.cm<hi)
    outside = (p.cm<lo-12)|(p.cm>=hi+12)
    for arm,valid,values in (("difference",both,diff),("opposite",called,opposite)):
        for label,mask in (("grid",fixed),("grid_tv",fixed&tv),("extra",~fixed),("extra_tv",~fixed&tv)):
            target = valid & mask & core
            ctrl = valid & mask & outside
            n = np.bincount(cells[ctrl],minlength=144)
            z = np.bincount(cells[ctrl],weights=values[ctrl],minlength=144)
            keep = target & (n[cells]>0)
            keys = cells[keep]
            yield dict(chrom=c,arm=arm,markers=label,sites=int(target.sum()),
                       seen=round(float(values[target].sum()),7),background=int(ctrl.sum()),
                       background_seen=round(float(values[ctrl].sum()),7),
                       matched=int(keep.sum()),observed=round(float(values[keep].sum()),7),
                       expected=round(float((z[keys]/n[keys]).sum()),7))


def off_panel(c,p,positions,x,y,lo,hi,eastern):
    # Separate masks for mutually covered bases and each within-person comparison.
    boundaries = [lo-12,lo,(lo+hi)/2,hi,hi+12]
    removed = np.zeros(len(x),bool)
    removed[positions-1] = True
    totals = np.zeros((3,5,5))
    for start in range(0,len(x),500000):
        a,b = x[start:start+500000],y[start:start+500000]
        keep = np.flatnonzero(a.any(axis=1)&b.any(axis=1)&~removed[start:start+len(a)])
        if not len(keep):
            continue
        cm = np.interp(start+keep+1,p.bp,p.cm)
        region = np.searchsorted(boundaries,cm,side="right")%5
        a,b = a[keep].astype(float),b[keep].astype(float)
        u,v = a.sum(1),b.sum(1)
        r,s = a[:,0]+a[:,2],b[:,0]+b[:,2]
        diff = 1-(a*b).sum(1)/(u*v)
        tv = (r*(v-s)+s*(u-r))/(u*v)
        for j,(data,d,purine) in enumerate(((a,u,r),(b,v,s)),1):
            ok = d>=2
            denom = np.maximum(1,d*(d-1))
            within = 1-(data*(data-1)).sum(1)/denom
            within_tv = 2*purine*(d-purine)/denom
            for k,arr in enumerate((np.ones_like(u),diff,tv,within,within_tv)):
                totals[j,:,k] += np.bincount(region[ok],weights=arr[ok],minlength=5)
                if j==1 and k<3:
                    totals[0,:,k] += np.bincount(region,weights=arr,minlength=5)
    for group,values in zip(("both","erfurt_depth2",eastern+"_depth2"),totals,strict=True):
        for name,v in [*zip(REGIONS,values),("core",values[2]+values[3])]:
            yield dict(chrom=c,group=group,region=name,sites=int(v[0]),
                       between=round(v[1],9),between_tv=round(v[2],9),
                       within=round(v[3],9) if group!="both" else "NA",
                       within_tv=round(v[4],9) if group!="both" else "NA")


def later_refs(a,b):
    family = {r["id"]:r["family"] for r in rows(OUT/"families.tsv")}
    pool = rows(OUT/"short_references.tsv")
    return {kind:[r["id"] for r in pool if r["region"]=="Anatolia" and r["kind"]==kind
                  and r["family"] not in {family[a],family[b]}] for kind in ("mixed","regional")}


def run(old,full,later):
    bindings()
    pilot,archive,g,ids,matrix = materials(old,full)
    g.original = g.bins
    targets = LATER if later else {c:(a,b,lo,lo+12) for c,(a,b,lo) in FOCAL.items()}
    if not later:
        refs = references()
    files = {name:[] for name in ("concordance","scans","markers","outside")}
    with TemporaryDirectory(dir=WORK) as d:
        lib = engine(d)
        for c,(a,b,lo,hi) in targets.items():
            if later:
                refs = later_refs(a,b)
            p,fixed,positions,tv,allele = chromosome(c,pilot,archive,g,ids,matrix)
            check(len(positions)==len(np.unique(positions)), "Distinct positions")
            data = [depth_table(k,p,fixed,allele(k)) for k in (a,b)]
            raw,samples,info = zip(*data,strict=True)
            files["concordance"].extend(info)
            files["scans"].extend(scans(lib,c,p,fixed,tv,allele,g,samples,refs,targets[c]))
            files["markers"].extend(marker_checks(c,p,fixed,tv,*samples,lo,hi))
            files["outside"].extend(off_panel(c,p,positions,*raw,lo,hi,"anatolia" if later else "croatia"))
            print("Completed chromosome",c,info,flush=True)
            del raw,data
    for name,table in files.items():
        save(OUT/(("anatolia_" if later else "")+name+".tsv"),table)


if __name__=="__main__":
    run(Path(sys.argv[1]),Path(sys.argv[2]),sys.argv[3:]==["anatolia"])
