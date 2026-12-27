"""Compare measured ancient alleles with the fixed modern reference, without assigning ancient phase."""
import sys
from region import (orig,np,read,record,digest,WORK,ROOT,HERE,CACHE,EDGE,data,out,
                    SIX,TAGS,DISPUTED,LOW,HIGH,START,EDGE_END,END,STEP,R,T,E)
from archive import verified, RUNS, BIN, FASTA, reads, SAM, KG
from pathlib import Path

TRIMS = (7,2)
PRIMARY = {"syria":R,"wgs":T,"erfurt":E}
KEYS = dict(**PRIMARY,combined=T,capture=T)
PINS = CACHE.parent/"chr6_disagreements/ERR9856820_chr6/counts.npz"
OMIT = DISPUTED+[int(r["bp"]) for r in TAGS]


def locate(bp,sites):
    i = np.searchsorted(bp,sites)
    assert np.array_equal(bp[i],sites)
    return i


def libraries():
    """Use quality-filtered counts. Never pool libraries from different people."""
    provenance = []
    archive = []
    z = {}
    recipes = {}
    for key in RUNS:
        meta = verified(key)
        provenance.append({k:meta[k] for k in ("sample","input","source","bytes","sha256","md5","url")})
        p = CACHE/(key+".npz")
        archive.append(record(p,key+".npz",meta["source"]+" GRCh37 reads, mapping and base quality 30"))
        archive.append(record(p.with_suffix(".json"),key+".json",meta["source"]+" acquisition and software"))
        for name,sha in meta["recipe"].items():
            assert recipes.setdefault(name,sha)==sha
        with np.load(p) as a:
            b = a["pos"]
            calls = np.char.add(a["ref"].view("S1"),a["alt"].view("S1")).astype(str)
            if not z:
                bp,ab = b,calls
            assert np.array_equal(b,bp) and np.array_equal(ab,calls)
            z[key] = np.stack([a[f"t{trim}"].T for trim in TRIMS]).astype("i4")
    overlap = []
    for k,trim in enumerate(TRIMS):
        x,y = z["wgs"][k],z["capture"][k]
        a,b = x.sum(1)>0,y.sum(1)>0
        overlap.append(dict(trim=trim,grid=len(x),wgs=a.sum(),capture=b.sum(),both=(a&b).sum(),
                            counts_identical=(a&b&(x==y).all(1)).sum(),
                            capture_exceeds_wgs=(y>x).any(1).sum(),wgs_calls=x.sum(),capture_calls=y.sum()))
        assert (x>=y).all()
    out("overlap",overlap)
    # The planned sum is preserved for sensitivity only. See LIBRARY_CHECK.md.
    z["combined"]=z["wgs"]+z["capture"]
    for path in (Path(reads.__file__),SAM,Path(reads.SAM_DUMP),BIN/"bwa",FASTA,
                 HERE/"archive.py",HERE/"fetch.py",BIN/"bcftools",KG):
        assert digest(path)==recipes[path.name],path.name
        if path not in (KG,BIN/"bcftools"):
            archive.append(record(path,path.name,"hs37d5 GRCh37" if path==FASTA else "Public read preparation"))
    expected, = [r for r in read(EDGE/"outputs/checkpoints.tsv") if r["input"]=="counts.npz"]
    assert digest(PINS)==expected["sha256"]
    archive.append(record(PINS,"counts.npz","Prior R3359.SG counts, ERR9856820"))
    replay = []
    with np.load(PINS) as prior:
        ix = locate(bp,prior["bp"])
        assert np.array_equal(ab[ix],prior["ref_alt"])
        for k,trim in enumerate(TRIMS):
            new = z["syria"][k,ix]
            old = prior[f"trim{trim}"][:,:2]
            diff = (new!=old).any(1)
            markers = np.isin(prior["bp"],OMIT)
            replay.append(dict(trim=trim,sites=len(ix),old=old.sum(),new=new.sum(),
                               changed=diff.sum(),selected_changed=(diff&markers).sum()))
            assert not (diff&markers).any()
    out("recount",replay)
    out("runs",provenance)
    out("read_inputs",archive)
    return bp,ab,z


def identity(bp,ab,z):
    d = dict(np.load(orig.HIST))
    h,_ = orig.historical(6,LOW,HIGH,d,orig.TESTS["T17"])
    _,a,b = np.intersect1d(bp,h["hbp"],return_indices=True)
    ok = ab[a]==np.array([s[::-1] for s in h["hab"][b]])
    a,b = a[ok],b[ok]
    tv = ~np.isin(ab[a],["CT","TC","AG","GA"])
    rows = []
    for key,who in KEYS.items():
        j = (R,T,E).index(who)
        dosage = h["hist"][j,b]
        raw = np.full(len(h["hbp"]),3,"u1")
        observations = d["g"][d["ids"].tolist().index(who),h["a"]]
        raw[h["b"]] = np.where(h["flip"],orig.FLIP[observations],observations)
        high = np.isin(dosage,[0,2])&(h["gp"][j,b]>=.999)
        for k,trim in enumerate(TRIMS):
            counts = z[key][k,a]
            depth = counts.sum(1)
            observed = 2*counts.argmax(1)
            for label,mask in (("all",np.ones(len(a),bool)),("tv",tv)):
                for name,x,judge in (("gp999",dosage,high),("observed",raw[b],np.isin(raw[b],[0,2])),
                                     ("both",raw[b],high&(raw[b]==dosage))):
                    for n in (1,3):
                        use = (depth>=n)&(counts.min(1)==0)&mask&judge
                        bad = use&(observed!=x)
                        agree = (1-bad.sum()/use.sum()) if use.any() else None
                        status = ("sparse" if use.sum()<20 else "check" if agree<.99 else "pass")
                        rows.append(dict(library=key,sample=who,trim=trim,markers=label,
                                         compare=name,min_depth=n,unanimous=use.sum(),
                                         discordant=bad.sum(),agreement=round(agree,6) if use.any() else ".",
                                         status=status))
    out("identity",rows)


def versions(bp,ab,z):
    detail,summary = [],[]
    for key,who in KEYS.items():
        for k,trim in enumerate(TRIMS):
            for name,items in (("six",SIX),("linked",TAGS)):
                marker=[]
                for r in items:
                    p = int(r["bp"])
                    i = int(np.searchsorted(bp,p))
                    assert bp[i]==p and set(ab[i])=={r["hist"],r["modern"]}
                    x,y = [z[key][k,i,ab[i].index(r[t])] for t in ("hist","modern")]
                    marker.append(dict(library=key,sample=who,trim=trim,group=name,bp=p,tv=r["tv"],
                                       H=r["hist"],M=r["modern"],H_calls=x,M_calls=y))
                detail.extend(marker)
                for label in ("all","tv"):
                    sites = [r for r in marker if label=="all" or r["tv"]=="1"]
                    hist = np.array([r["H_calls"] for r in sites])
                    mod = np.array([r["M_calls"] for r in sites])
                    summary.append(dict(library=key,sample=who,trim=trim,group=name,markers=label,
                                        sites=len(sites),covered=((hist+mod)>0).sum(),
                                        H_calls=hist.sum(),M_calls=mod.sum(),
                                        H_only=((hist>0)&(mod==0)).sum(),M_only=((hist==0)&(mod>0)).sum(),
                                        mixed=((hist>0)&(mod>0)).sum()))
    out("versions",summary)
    out("version_sites",detail)


def measured(d,bp,ab,z):
    pos = d["bp"]
    ix = locate(bp,pos)
    assert np.array_equal(ab[ix],np.array([s[::-1] for s in d["ab"]]))
    keep = (d["proxy"]<2)
    rows = []
    for i in np.flatnonzero(keep):
        row = dict(bp=pos[i],ref=ab[ix[i]][0],alt=ab[ix[i]][1],tv=int(d["tv"][i]),
                   B0047=ab[ix[i]][d["proxy"][i]],selected=int(pos[i] in OMIT),
                   original=int(d["original"][i]),eur_alt=d["kg"][d["kg_eur"],i].sum(),
                   all_alt=d["kg"][:,i].sum())
        for key in RUNS:
            for k,t in enumerate(TRIMS):
                x,y = z[key][k,ix[i]]
                row[f"{key}_{t}_ref"]=x
                row[f"{key}_{t}_alt"]=y
        rows.append(row)
    out("measured",rows)
    return {label:counts[:,ix] for label,counts in z.items()}


def main():
    d = data()
    bp,ab,z = libraries()
    identity(bp,ab,z)
    versions(bp,ab,z)
    ch = measured(d,bp,ab,z)
    from contrasts import compare
    compare(d,ch)


if __name__=="__main__":
    main()
