"""Count eligible profiles, cross-check rankings, and calibrate with separate simulated targets."""
from common import (np, sc, read, save, previous, inp, out, WORK, CHECKS, PAIR, CONTROL,
                    LEFT, RIGHT, REGIONS, PREV, orig, h5py)
from historical import run, TARGET, DIP, REF


def rows(group,name):
    return read(WORK/group/(name+".tsv"))


def count_bases(target, data, label):
    lo,hi = REGIONS[label]
    m = target.smap
    sp = data.smap_pos
    people = CONTROL if label=="control4" else PAIR
    allele,_,bad = sc.build_consensus_template(data.gt_a1[[data.carrier_to_row[g] for g in people]])
    sel = np.flatnonzero((m.bp[sp]>=lo) & (m.bp[sp]<=hi) & np.isin(allele,[0,2]))
    ref = sp[sel]
    bp,idx,tv,base = m.bp[ref],m.idx[ref],m.tv[ref],allele[sel]
    raw = sc.unpack_subset(target.packed_mat,target.keep_idx,idx)
    assert not (raw==1).any()
    if label=="primary":
        old = {int(r["bp"]):r["historical_pair"] for r in previous("haplotype")
               if lo<=int(r["bp"])<=hi and r["grid"]=="original" and r["historical_pair"] in "ACGT"}
        found = dict(zip(bp,np.where(base==2,m.a1[ref],m.a2[ref])))
        prior = {int(r["bp"]):r for r in previous("haplotype")}
        assert all(found[p]==v for p,v in old.items()) and len(old)==1096
        assert all(prior[p]["historical_pair"]==v for p,v in found.items())
        extra = [dict(bp=p,allele=found[p],grid=prior[p]["grid"],tv=prior[p]["tv"],
                      calls=(raw[:,j]<3).sum()) for j,p in enumerate(bp) if p not in old]
        assert len(extra)==15 and all(r["grid"]=="other" for r in extra)
        out("extra_markers",extra)
    return bp,idx,tv,base,raw


def look(target, d, ref_ids):
    hits,spec,summary,counts,profiles = [],[],[],[],[]
    control = np.isin(target.gids,CHECKS)
    years = np.array([float(r["mean_ce"]) for r in target.rows])
    for group in REF:
        hits += [dict(reference=group,**r) for r in rows(group,"hits")]
        spec += [dict(reference=group,**r) for r in rows(group,"specificity")]
        summary += [dict(reference=group,**r) for r in rows(group,"loci_summary")]
    for label,(lo,hi) in REGIONS.items():
        ch = 4 if label=="control4" else 6
        early = years < (1190 if ch==4 else 741)
        bp,idx,tv,base,raw = count_bases(target,d[ch],label)
        allowed = ~np.isin(target.gids,CONTROL if ch==4 else PAIR)
        half = ((bp-lo)//250000)%2==0
        for group in REF:
            s, = [r for r in summary if r["reference"]==group and r["locus_id"]==label]
            q = sc.compute_chrom_af(target.packed_mat,ref_ids[group],idx)
            f = np.where(base==2,q,1.-q)
            poly = (q>=.05)&(q<=.95)
            both,covered = allowed.copy(),allowed.copy()
            halves = []
            for key,keep in (("d",poly&half), ("h",poly&~half)):
                assert keep.sum()==int(s[key+"_forced"])
                stats = sc.eval_template_stats(raw[:,keep],base[keep],f[keep],tv[keep])
                n,z,nt,zt,_,_,ok = sc._scores_from_stats(*stats,min_n=25,min_tv=5,min_z=2.5,min_ztv=0)
                halves.append(stats)
                covered &= (n>=25)&(nt>=5)
                both &= ok
            this = [r for r in hits if r["reference"]==group and r["locus_id"]==label]
            assert {r["target_id"] for r in this}==set(np.array(target.gids)[both])
            n,z,nt,zt,*_ = sc._scores_from_stats(*(x+y for x,y in zip(*halves)),
                                          min_n=50,min_tv=10,min_z=0,min_ztv=0)
            rankable = np.flatnonzero(allowed&(n>=50)&(nt>=10))
            rank = {i:r for r,i in enumerate(sorted(rankable,key=lambda i:(-z[i],-zt[i],target.gids[i])),1)}
            for r in spec:
                if r["reference"]==group and r["locus_id"]==label:
                    i = target.id_to_pos[r["target_id"]]
                    assert rank[i]==int(r["rank_z"]) and len(rank)==int(r["total_tested"])
                    assert abs(z[i]-float(r["z_full"]))<.000051
            counts.append(dict(reference=group,locus_id=label,nonmembers=allowed.sum(),
                       fixed=len(bp),tv=tv.sum(),polymorphic=poly.sum(),poly_tv=tv[poly].sum(),
                       ranked=len(rank),testable=covered.sum(),testable_candidates=(covered&~control).sum(),
                       earlier_candidates=(covered&~control&early).sum(),earlier_hits=(both&~control&early).sum(),
                       mismatch_both=sum(max(float(r["worst_oh_ratio_all"]),float(r["worst_oh_ratio_tv"]))<.65
                                         for r in this if r["target_role"]=="candidate")))
            for g in CHECKS:
                i = target.id_to_pos[g]
                profiles.append(dict(reference=group,locus_id=label,sample=g,called=n[i],tv=nt[i],
                                     z=round(z[i],4),tv_z=round(zt[i],4),rank=rank.get(i,"."),
                                     eligible=int(covered[i]),both=int(both[i])))
    out("coverage",counts)
    out("controls",profiles)
    out("summary",summary)
    out("hits",hits)
    out("specificity",spec)
    return hits,spec


def review(target, primary, hits, spec):
    bp,idx,tv,base,raw = primary
    m = target.smap
    sp = np.searchsorted(m.idx,idx)
    rows4 = {int(r["bp"]):r["conditional_base"] for r in previous("sequence")
             if LEFT<=int(r["bp"])<=RIGHT and r["grid"]=="original" and r["conditional_base"] in "ACGT"}
    grid = np.isin(bp,list(rows4))
    assert all(rows4[p]==a for p,a in zip(bp[grid],np.where(base==2,m.a1[sp],m.a2[sp])[grid]))
    alleles = np.array([rows4[p] for p in sorted(rows4)])
    sel = np.flatnonzero((m.chrom==6)&np.isin(m.bp,list(rows4)))
    assert np.array_equal(m.bp[sel],sorted(rows4)) and len(sel)==160 and m.tv[sel].sum()==35
    assert ((alleles==m.a1[sel])|(alleles==m.a2[sel])).all()
    mat = sc.unpack_subset(target.packed_mat,target.keep_idx,m.idx[sel])
    assert not (mat==1).any()
    sets = [("four",mat,np.where(alleles==m.a1[sel],2,0),m.tv[sel]),
            ("remainder",raw[:,~grid],base[~grid],tv[~grid]),
            ("historical",raw,base,tv)]
    hit = {(r["reference"],r["locus_id"],r["target_id"]):r for r in hits}
    choice = set(CHECKS) | {g for _,k,g in hit if k=="primary"}
    choice |= {r["target_id"] for r in spec if r["locus_id"]=="primary" and int(r["rank_z"])<=3}
    results,tests = [],[]
    for g in sorted(choice):
        i = target.id_to_pos[g]
        for key,observed,expect,t in sets:
            a = observed[i]
            results.append(dict(sample=g,template=key,sites=len(t),sites_tv=t.sum(),calls=(a<3).sum(),
                   matches=(a==expect).sum(),tv_calls=((a<3)&t).sum(),tv_matches=((a==expect)&t).sum()))
        for group in REF:
            r = hit.get((group,"primary",g),{})
            rank = next((s["rank_z"] for s in spec if s["reference"]==group and
                         s["locus_id"]=="primary" and s["target_id"]==g),r.get("collection_rank_z","."))
            keys = {k:int((group,k,g) in hit) for k in REGIONS if k!="control4"}
            tests.append(dict(sample=g,role="control" if g in CHECKS else "candidate",reference=group,
                     rank=rank,**keys,continuous=int(r.get("continuity_flag")=="continuous_all_carrier")))
    out("observations",results)
    out("comparison",tests)
    keep = choice | {r["target_id"] for r in hits} | set(PAIR)
    fields = ("genetic_id","master_id","country","site","mean_ce","reported","assay","assessment",
              "review","tv_only_guard","cohort_role","networks")
    out("people",[r for r in target.rows if r["genetic_id"] in keep],fields)


def calibrate(t, primary, refs):
    bp,idx,tv,base,raw = primary
    rng = np.random.default_rng(294704)
    called = (raw<3).sum(1)
    bg = refs["west"]
    bands = {"50-199":(50,200), "200-499":(200,500), "500+":(500,2000)}
    controls, panel, expected, trials = [],[],[],[]
    for band,(lo,hi) in bands.items():
        pool = bg[(called[bg]>=lo)&(called[bg]<hi)]
        for i in rng.choice(pool,min(32,len(pool)),replace=False):
            swap = (raw[i]<3)&(rng.random(len(bp))<.5)
            for mode,mask in (("native",np.zeros(len(bp),bool)),("left",swap&(bp<=(LEFT+RIGHT)//2)),("full",swap)):
                key = "sim%04d"%len(trials)
                panel.append(dict(t.rows[i],genetic_id=key,master_id=key))
                controls.append(t.packed_mat[i].copy())
                expected.append(np.where(mask,base,raw[i]))
                trials.append(dict(sim=key,donor=t.gids[i],band=band,mode=mode,
                                   calls=called[i],replaced=mask.sum(),changed=(expected[-1]!=raw[i]).sum()))
    a = np.stack(controls)
    val = np.stack(expected).astype("u1")
    for off in range(4):
        sel = (idx&3)==off
        b = idx[sel]>>2
        shift = 2*(3-off)
        a[:,b] = (a[:,b]&np.uint8(255^(3<<shift)))|(val[:,sel]<<shift)
    assert np.array_equal(sc.unpack_subset(a,np.arange(len(a)),idx),val)
    # Verify byte-wise that only the intended markers changed.
    back = a.copy()
    for off in range(4):
        sel = (idx&3)==off
        b = idx[sel]>>2
        shift = 2*(3-off)
        back[:,b] = (back[:,b]&np.uint8(255^(3<<shift)))|(val[::3,sel].repeat(3,axis=0)<<shift)
    assert np.array_equal(back,controls)
    dest = WORK/"sim_target"
    dest.mkdir(exist_ok=True)
    if not (dest/"markers.snp").exists():
        (dest/"markers.snp").symlink_to(TARGET/"markers.snp")
    ix = np.r_[refs["east"],t.id_to_pos[PAIR[0]]]
    roster = [t.rows[i] for i in ix]+panel
    save(dest/"panel.tsv",roster)
    np.savez(dest/"panel.npz",genetic_id=np.array([r["genetic_id"] for r in roster]),
             packed_mat=np.vstack([t.packed_mat[ix],a]),snp_sha256=t.digests["markers.snp"])
    run("sim",dest,"east",False)
    sim, = rows("sim","loci_summary")
    real, = [s for s in rows("east","loci_summary") if s["locus_id"]=="primary"]
    assert all(sim[k]==real[k] for k in ("d_forced","h_forced","n_poly_sites","length_cm"))
    found = {r["target_id"]:r for r in rows("sim","hits")}
    for r in trials:
        h = found.get(r["sim"],{})
        low = bool(h) and max(float(h["worst_oh_ratio_all"]),float(h["worst_oh_ratio_tv"]))<.65
        bins = bool(h) and int(h["n_bins"])>=2 and float(h["frac_bins_low"])>=.75
        span = low and float(h["min_hmm_all_cm"])>=.70*float(h["length_cm"])
        trans = low and float(h["min_hmm_tv_cm"])>=2.5 and float(h["min_hmm_tv_gain"])>1.
        r.update(both=int(bool(h)),low=int(low),bins=int(bins),span=int(span),tv_span=int(trans),
                 continuous=int(h.get("continuity_flag")=="continuous_all_carrier"))
        assert bool(r["continuous"])==(bins and span and trans)
    out("trials",trials)
    cal = []
    for band in bands:
        for mode in ("native","left","full"):
            group = [r for r in trials if r["band"]==band and r["mode"]==mode]
            cal.append(dict(band=band,mode=mode,profiles=len(group),both=sum(t["both"] for t in group),
                            low=sum(t["low"] for t in group),bins=sum(t["bins"] for t in group),
                            span=sum(t["span"] for t in group),tv_span=sum(t["tv_span"] for t in group),
                            continuous=sum(t["continuous"] for t in group)))
    out("calibration",cal)


def restrict_grid(t):
    # Retain exactly the previous historical map in the interval. Flanks are unchanged.
    dest = WORK/"restricted"
    dest.mkdir(exist_ok=True)
    d = dict(np.load(PREV/"work/chr6.npz"))
    with h5py.File(DIP/"ch6.h5") as f, h5py.File(dest/"ch6.h5","w") as z:
        pos = f["variants/POS"][:]
        keep = (pos<LEFT)|(pos>RIGHT)|np.isin(pos,d["hbp"][d["b"]])
        for name in ("variants/POS","variants/REF","variants/ALT","variants/MAP","calldata/GP"):
            z[name] = f[name][:][keep]
        z["samples"] = f["samples"][:]
    result,top = [],[]
    for group in REF:
        name = "restricted_"+group
        run(name,freq=group,dip=dest,primary_only=True)
        row, = rows(name,"loci_summary")
        result.append(dict(reference=group,**row))
        top.extend(dict(reference=group,**r) for r in rows(name,"specificity")[:5])
    out("restricted",result)
    out("restricted_top",top)
    # Use only actual single-allele observations at the old 2M comparison sites
    # to review the three leading profiles against the frozen modern copies.
    leaders = [r["target_id"] for r in inp("specificity") if r["reference"]=="east"
               and r["locus_id"]=="primary" and int(r["rank_z"])<=3]
    assert leaders==[r["target_id"] for r in inp("specificity") if r["reference"]=="west"
                     and r["locus_id"]=="primary" and int(r["rank_z"])<=3]
    m = t.smap
    b = d["b"]
    a = np.flatnonzero((m.chrom==6)&np.isin(m.bp,d["hbp"][b]))
    assert np.array_equal(m.bp[a],d["hbp"][b])
    ab = np.char.add(m.a1[a],m.a2[a])
    assert ((ab==d["hab"][b])|(np.char.add(m.a2[a],m.a1[a])==d["hab"][b])).all()
    observed = sc.unpack_subset(t.packed_mat,np.array([t.id_to_pos[g] for g in leaders]),m.idx[a])
    rev = ab!=d["hab"][b]
    observed[:,rev] = orig.FLIP[observed[:,rev]]
    assert not (observed==1).any()
    np.savez(WORK/"top_raw.npz",ids=leaders,bp=m.bp[a],alleles=observed)


if __name__=="__main__":
    target = sc.open_packed_bundle(TARGET)
    assert np.array_equal(target.keep_idx,np.arange(len(target.rows)))
    refs = {k:np.array([target.id_to_pos[g] for g in (WORK/(k+".txt")).read_text().splitlines()]) for k in REF}
    data,_,_,_ = sc.load_diploid_from_h5(target,DIP,"ch{chrom}.h5",[6,4],list(PAIR+CONTROL),{})
    first = count_bases(target,data[6],"primary")
    hits,spec = look(target,data,refs)
    review(target,first,hits,spec)
    calibrate(target,first,refs)
    restrict_grid(target)
