"""Test directly typed arrays and estimated historical genotypes at existing intervals."""
from common import (np, h5py, old, orig, sc, read, inp, out, previous, PREV, PARENT, ER, ERFURT,
                    PAIR, MODERN, LEFT, RIGHT, REGIONS, WORK)
import compare


def modern_names(key):
    return tuple(f"B{i:04}" for i in MODERN[key])


ORIGINAL = modern_names("original")


def windows():
    spans = {}
    for r in inp("intervals"):
        if r["panel"]=="jewish-exploratory" and r["independent"]=="1":
            k = "short" if r["b"]=="ROQ4" else r["a"].split(".")[0]+"_"+r["b"].split(".")[0]
        elif r["basis"]=="screen":
            k = "long" if r["a"]==ER and r["b"]=="ROQ4" else "reference" if r["b"]=="ROQ4" else "erfurt"
        else:
            continue
        assert k not in spans
        spans[k] = ((r["a"],r["b"]),int(r["start_bp"]),int(r["end_bp"]),".",r["panel"])
    assert len(spans)==8
    for key,lab in [("M29392","tarrega"),("M13692","erfurt")]:
        r, = [r for r in read(PARENT/"outputs/entries.tsv") if r["seed"]==key and r["kept"]=="1"]
        ids = (r["subject"],r["partner"])
        assert ids==modern_names(lab) and r["person"]==("ROQ4" if lab=="tarrega" else ER)
        spans[key] = (ids,int(r["start_bp"]),int(r["end_bp"]),r["person"],r["window"])
    assert spans["reference"][1:3]==REGIONS["full"] and spans["erfurt"][1:3]==REGIONS["erfurt"]
    out("spans",[dict(test=k,first=ids[0],second=ids[1],lo=lo,hi=hi,anchor=who,source=src)
                 for k,(ids,lo,hi,who,src) in spans.items()])
    return spans


def calls(spans,include_chip=False):
    d = dict(np.load(orig.HIST))
    lo,hi = min(r[1] for r in spans.values()),max(r[2] for r in spans.values())
    h,_ = orig.historical(6,lo,hi,d,orig.TESTS["T17"])
    mlo,mhi = spans["M29392"][1],spans["M13692"][2]
    sub,_ = orig.historical(6,mlo,mhi,d,orig.TESTS["T17"])
    g,chip = orig.modern(6,mlo,mhi,d,sub,orig.bray(d))
    prev = dict(np.load(PREV/"work/chr6.npz"))
    v = prev["valid"]
    chip_ix = np.searchsorted(chip["bp"],prev["bp"][v])
    assert np.array_equal(chip["bp"][chip_ix],prev["bp"][v])
    assert np.array_equal(g[list(MODERN["original"])][:,chip_ix],prev["modern"][:,v])
    assert np.array_equal(chip["ab"][chip_ix],prev["ab"][v])
    bp = np.union1d(h["hbp"],chip["bp"][chip["valid"]])
    ih = np.searchsorted(bp,h["hbp"])
    im = np.searchsorted(bp,chip["bp"][chip["valid"]])
    ab = np.empty(len(bp),"U2")
    ab[ih] = h["hab"]
    ab[im] = chip["ab"][chip["valid"]]
    assert np.array_equal(ab[ih],h["hab"])
    tv = ~np.isin(ab,["TC","CT","AG","GA"])
    grid = np.full(len(bp),"other","U12")
    grid[im[chip["on2m"][chip["valid"]]]] = "array_2M"
    grid[ih[h["b"]]] = "original"
    assert np.array_equal(grid[im]=="original",chip["discovery"][chip["valid"]])
    gt,strict,raw = {},{},{}
    def empty():
        return np.full(len(bp),3,dtype="u1")
    for j in sum(MODERN.values(),()):
        name = f"B{j:04}"
        gt[name] = empty()
        gt[name][im] = g[j,chip["valid"]]
        strict[name] = gt[name]
    with h5py.File(old.H5_35_DIR/"ch6.h5") as f:
        start = np.searchsorted(f["variants/POS"][:],lo)
        sl = slice(start,start+len(ih))
        assert np.array_equal(f["variants/POS"][sl],h["hbp"])
        for i,name in enumerate(PAIR+ERFURT):
            if i<3:
                dose,prob = h["hist"][i],h["gp"][i]
            else:
                j = f["samples"][:].astype(str).tolist().index(name)
                geno = f["calldata/GT"][sl,j]
                gp = f["calldata/GP"][sl,j]
                prob = gp.max(1)
                ok = (prob>=.99)&np.isin(geno,[0,1]).all(1)
                assert np.array_equal(geno[ok].sum(1),gp[ok].argmax(1))
                dose = np.where(ok,geno.sum(1),3)
            gt[name],strict[name],raw[name] = empty(),empty(),empty()
            gt[name][ih] = dose
            strict[name][ih] = np.where(prob>=.999,dose,3)
            obs = d["g"][d["ids"].tolist().index(name),h["a"]]
            assert not (obs==1).any()
            raw[name][ih[h["b"]]] = np.where(h["flip"],orig.FLIP[obs],obs)
    ix = np.searchsorted(bp,prev["hbp"])
    assert all(np.array_equal(gt[k][ix],r) for k,r in zip(PAIR+(ER,),prev["hist"]))
    assert all(np.array_equal(raw[k][ix],r) for k,r in zip(PAIR,prev["raw"]))
    # The phase orientation is frozen by agreement between the two original modern people.
    runs = compare.load_runs(6)
    ib = np.searchsorted(bp,prev["bp"][v])
    choices = {int(r["run"]):r["choice"] for r in previous("orientations")
               if r["chrom"]=="6" and r["sites"]=="original" and r["unique"]=="1"}
    for trial,(x,y) in enumerate(runs,1):
        a,b = map(int,choices[trial])
        xx,yy = x[0,a],y[0,b]
        mask = (prev["modern"]<3).all(0)&(xx==yy)&v
        phased = empty()
        phased[ib[mask[v]]] = 2*xx[mask]
        assert not (phased==1).any()
        gt[f"phase{trial}"] = strict[f"phase{trial}"] = phased
    print("Aligned",len(bp),"sites",len(ih),"historical",len(im),"array")
    if include_chip:
        return bp,tv,grid,gt,raw,h,prev,runs,g,chip
    return bp,tv,grid,gt,strict,raw,h,prev,runs


def evaluate(spans, bp,tv,grid,gt,strict,raw,h,prev,runs):
    counts,locations,bounds = [],[],[]
    grids = {k:grid==k for k in ("original","other","array_2M")}
    grids["all"] = np.ones(len(bp),bool)

    def test(key,window,lo,hi,kind,ids,template=()):
        # For fixed-base comparisons, retain each adverse homozygote, including when
        # both additional people are homozygous for the same incompatible allele.
        ids = tuple(dict.fromkeys(ids))
        who = tuple(dict.fromkeys(template+ids))
        within = (lo<=bp)&(bp<=hi)
        for prob,calls in [(99,gt),(999,strict)]:
            if prob==999 and not any(g in raw for g in who):
                continue
            if template:
                allele = sc.build_consensus_template(np.stack([calls[g] for g in template]))[0]
                observed = np.stack([calls[g] for g in ids])
                use = within & np.isin(allele,[0,2]) & (observed<3).all(0)
                bad = use & (observed==2-allele).any(0)
            else:
                _,joint,opposite = sc.build_consensus_template(np.stack([calls[g] for g in who]))
                use,bad = within&joint,within&opposite
            header = dict(test=key,window=window,lo=lo,hi=hi,gp=prob,kind=kind,
                          template=",".join(template) or ".",people=",".join(ids))
            for label,sel in grids.items():
                if label!="all" and not (use&sel).any():
                    continue
                ix = np.flatnonzero(bad&sel)
                counts.append(dict(**header,grid=label,called=(use&sel).sum(),bad=len(ix),
                                   tv=(use&tv&sel).sum(),bad_tv=tv[ix].sum(),
                                   first=bp[ix[0]] if len(ix) else ".",last=bp[ix[-1]] if len(ix) else "."))
            # The largest physical gap between exclusions can include untyped DNA.
            # Gaps with no passing markers are not evidence of sharing.
            ix = np.flatnonzero(bad)
            edges = np.r_[lo-1,bp[ix],hi+1]
            j = np.diff(edges).argmax()
            left,right = edges[j]+1,edges[j+1]-1
            gap = use&(bp>=left)&(bp<=right)
            bounds.append(dict(**header,unexcluded_lo=left,unexcluded_hi=right,
                               bp=right-left+1,called=gap.sum(),tv=(gap&tv).sum(),
                               from_left=edges[1]-lo,from_right=hi-edges[-2]))
            if prob==99 and (kind in ("historical","four","joint","nominee") or
                             (kind=="phase1" and len(ids)==2)):
                for i in ix:
                    locations.append(dict(**header,bp=bp[i],grid=grid[i],tv=int(tv[i]),
                                    dosage=",".join(str(calls[k][i]) for k in who),
                                    raw=",".join(str(raw[k][i]) if k in raw else "." for k in who)))

    def anchored(key,window,lo,hi,ids,phase=False):
        test(key,window,lo,hi,"joint",PAIR+ids)
        test(key,window,lo,hi,"all_people",PAIR+ORIGINAL+ids)
        for subset in ([ids]+[(n,) for n in ids] if len(ids)>1 else [ids]):
            test(key,window,lo,hi,"historical",subset,PAIR)
            test(key,window,lo,hi,"four",subset,PAIR+ORIGINAL)
            if phase:
                for i in (1,2,3):
                    test(key,window,lo,hi,f"phase{i}",subset,(f"phase{i}",))

    for key,(ids,lo,hi,nominee,_) in spans.items():
        test(key,"reported",lo,hi,"pair",ids)
        a,b = max(LEFT,lo),min(RIGHT,hi)
        if nominee!=".":
            test(key,"reported",lo,hi,"nominee",ids+(nominee,))
            test(key,"intersection",a,b,"nominee",ids+(nominee,))
        if key.startswith(("M","I")):
            test(key,"intersection",a,b,"pair",ids)
            anchored(key,"intersection",a,b,ids,True)
    left,right = spans["M13692"][1],spans["M29392"][2]
    together = modern_names("tarrega")+modern_names("erfurt")
    test("modern","mutual",left,right,"pair",together)
    test("modern","mutual",left,right,"joint",PAIR+together)
    test("modern","mutual",left,right,"all_people",PAIR+ORIGINAL+together)
    # Recover the four-person constraints and all earlier inferred-phase exclusions.
    for key in ("full","primary","trim250","erfurt"):
        lo,hi = REGIONS[key]
        test("replay",key,lo,hi,"joint",PAIR+ORIGINAL)
        anchored("erfurt",key,lo,hi,(ER,),True)
        for g in PAIR:
            test("replay",key,lo,hi,"phase1",(g,),("phase1",))
    for lab in ("long","short"):
        lo,hi = spans[lab][1:3]
        anchored(lab,"two_pairs",max(LEFT,lo),min(RIGHT,hi),(ER,))
        a,b = REGIONS["erfurt"]
        anchored(lab,"three_pairs",max(a,lo),min(b,hi),(ER,))
    out("compatibility",counts)
    out("exclusions",locations)
    out("bounds",bounds)
    # Locate the nearest flanking exclusions with all historical genotypes available.
    flanks = []
    for prob,calls in [(99,gt),(999,strict)]:
        for k,who,limits in [("reference",PAIR,REGIONS["full"]),("erfurt",PAIR+(ER,),REGIONS["erfurt"]),
                             ("erfurt_roq",(ER,"ROQ4"),spans["short"][1:3])]:
            a,b = limits
            _,use,bad = sc.build_consensus_template(np.stack([calls[g] for g in who]))
            left = bp[bad&(bp<a)]
            right = bp[bad&(bp>b)]
            inner = (bp>=a)&(bp<=b)
            flanks.append(dict(test=k,people=",".join(who),gp=prob,lo=a,hi=b,
                      left_bad=left[-1] if len(left) else ".",right_bad=right[0] if len(right) else ".",
                      joint=(use&inner).sum(),conflicts=(bad&inner).sum(),bad_tv=(bad&inner&tv).sum(),
                      left_tested=(use&(bp<a)&(bp>(left[-1] if len(left) else 0))).sum(),
                      right_tested=(use&(bp>b)&(bp<(right[0] if len(right) else bp[-1]+1))).sum()))
    out("flanks",flanks)


if __name__=="__main__":
    spans = windows()
    evaluate(spans,*calls(spans))
