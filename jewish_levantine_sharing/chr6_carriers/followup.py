"""Secondary checks chosen after the pair comparisons. All prior copy labels are fixed."""
from extensions import (np, sc, out, previous, WORK, PAIR, ORIGINAL, ER, LEFT, RIGHT, REGIONS,
                        windows, calls, modern_names)
from genetic_kinship.phase_review import (review_phase, study40_replay_config,
                                           SingleAllele, PhasedDiploid, UnphasedDiploid)


def disputed(spans,bp,gt,prev):
    rows = []
    for r in previous("sequence"):
        if r["excludes_modern_phase"]=="." and r["conditional_base"]!=".":
            continue
        p = int(r["bp"])
        j = np.searchsorted(bp,p)
        assert bp[j]==p
        def bases(x):
            return [2*r["ref"],r["ref"]+r["alt"],2*r["alt"],".."][x]
        row = dict(bp=p,rsid=r["rsid"],grid=r["grid"],tv=r["tv"],historical=r["conditional_base"],
                   estimated=r["modern_phase"])
        for key in ("M13692","M29392"):
            ids,lo,hi,_,_ = spans[key]
            row[key] = int(lo<=p<=hi)
            for name in ids:
                row[name] = bases(gt[name][j])
        for name in PAIR+(ER,)+ORIGINAL:
            row[name] = bases(gt[name][j])
        rows.append(row)
    out("disputed",rows)


def specificity(bp,tv,grid,gt,chip,g):
    rows,counts = [],[]
    for label in ("full","primary","trim250","erfurt"):
        lo,hi = REGIONS[label]
        compatible = np.ones(len(g),bool)
        eligible = compatible.copy()
        for trial in (1,2,3):
            phase = gt["phase"+str(trial)]
            ok = (bp>=lo)&(bp<=hi)&(phase<3)
            ix = np.searchsorted(chip["bp"],bp[ok])
            assert np.array_equal(chip["bp"][ix],bp[ok])
            called = g[:,ix]<3
            bad = g[:,ix]==2-phase[ok]
            adequate = called.sum(1)>=.9*len(ix)
            no_conflict = ~bad.any(1)
            compatible &= no_conflict
            eligible &= adequate
            original = grid[ok]=="original"
            extra = grid[ok]=="other"
            for j in np.flatnonzero((bad.sum(1)<=5)|np.isin(np.arange(len(g)),[47,168,258,458,418,462,324])):
                rows.append(dict(window=label,run=trial,sample=f"B{j:04}",markers=len(ix),adequate=int(adequate[j]),
                       called=called[j].sum(),bad=bad[j].sum(),tv=called[j,tv[ok]].sum(),bad_tv=bad[j,tv[ok]].sum(),
                       train=called[j,original].sum(),train_bad=bad[j,original].sum(),
                       withheld=called[j,extra].sum(),withheld_bad=bad[j,extra].sum(),
                       first=bp[ok][bad[j]][0] if bad[j].any() else ".",
                       last=bp[ok][bad[j]][-1] if bad[j].any() else "."))
        counts.append(dict(window=label,people=len(g),adequate=eligible.sum(),
                      compatible=(eligible&compatible).sum(),
                      ids=",".join(f"B{j:04}" for j in np.flatnonzero(eligible&compatible))))
    out("bray",counts)
    out("bray_detail",rows)


def modern_limits(spans,bp,gt,chip):
    rows = []
    for tag,ids in [("original",ORIGINAL),("erfurt",modern_names("erfurt")),
                    ("tarrega",modern_names("tarrega")),("both",modern_names("erfurt")+ORIGINAL),
                    ("five",modern_names("erfurt")+ORIGINAL+("B0458",)),
                    ("six",modern_names("erfurt")+ORIGINAL+modern_names("tarrega"))]:
        _,use,bad = sc.build_consensus_template(np.stack([gt[g] for g in ids]))
        for name,(lo,hi) in [("full",REGIONS["full"]),("primary",REGIONS["primary"]),
                             ("intersection",(spans["M13692"][1],spans["M29392"][2]))]:
            inside = (bp>=lo)&(bp<=hi)
            left,right = bp[bad&(bp<lo)],bp[bad&(bp>hi)]
            a,b = left[-1] if len(left) else int(chip["bp"][chip["valid"]].min())-1, (
                right[0] if len(right) else int(chip["bp"][chip["valid"]].max())+1)
            ix = bp[inside&bad]
            rows.append(dict(group=tag,people=",".join(ids),window=name,lo=lo,hi=hi,called=(inside&use).sum(),
                       conflicts=len(ix),first=ix[0] if len(ix) else ".",last=ix[-1] if len(ix) else ".",
                       left_bad=a if len(left) else ".",right_bad=b if len(right) else ".",
                       left_sites=(use&(bp>a)&(bp<lo)).sum(),right_sites=(use&(bp<b)&(bp>hi)).sum()))
    out("modern_limits",rows)


def phase(spans,bp,gt,raw,h,prev,runs):
    leaders = np.load(WORK/"top_raw.npz")
    profiles = dict(raw)
    j = np.searchsorted(bp,leaders["bp"])
    assert np.array_equal(bp[j],leaders["bp"])
    for name,z in zip(leaders["ids"],leaders["alleles"]):
        if name in profiles:
            assert np.array_equal(profiles[name][j],z),name
        profiles[name] = np.full(len(bp),3,"u1")
        profiles[name][j] = z
    cases = [("primary",LEFT,RIGHT,(),name) for name in leaders["ids"]]
    for lab in ("long","short"):
        a,b = REGIONS["erfurt"]
        cases.append((lab,max(a,spans[lab][1]),min(b,spans[lab][2]),(),ER))
    for k in ("M13692","M29392"):
        ids,lo,hi,anchor,_ = spans[k]
        for name in dict.fromkeys(PAIR+(anchor,)):
            cases.append((k,max(LEFT,lo),min(RIGHT,hi),ids,name))
    rows = []
    for lab,lo,hi,additional,person in cases:
        layout = "PDDS" if additional else "PDS"
        config = study40_replay_config(layout,mode="challenge",run_sensitivity=False)
        start,end = np.interp([lo,hi],h["hbp"],h["hcm"])
        ix = np.flatnonzero((prev["bp"]>=lo)&(prev["bp"]<=hi))
        loc = np.searchsorted(bp,prev["bp"][ix])
        assert np.array_equal(bp[loc],prev["bp"][ix])
        available = (profiles[person][loc]<3)
        for who in ORIGINAL+additional:
            available &= gt[who][loc]<3
        i,j = ix[available],loc[available]
        cm = np.interp(bp[j],h["hbp"],h["hcm"])
        freq = prev["counts"][i]
        for trial,pair in enumerate(runs,1):
            for s,focal in enumerate(ORIGINAL):
                others = additional or (ORIGINAL[1-s],)
                obs = [PhasedDiploid(pair[s][0][:,i].T)]
                obs += [UnphasedDiploid(gt[name][j]) for name in others]
                obs.append(SingleAllele(profiles[person][j]//2))
                data = dict(people=[focal,*others,str(person)],marker_stage="unspaced",
                            chrom=np.full(len(i),6),bp=bp[j],cm=cm,tv=prev["trans"][i],
                            ones=freq[:,0],zeros=freq[:,1],observations=obs)
                res = review_phase(data,layout,(6,float(start),float(end)),config=config)
                sp,st = res.sumprod_pooled,res.sumprod_tv
                c = res.coverage
                rows.append(dict(test=lab,lo=lo,hi=hi,cm=round(end-start,5),run=trial,
                     focal=focal,unphased=",".join(others),raw=person,joint=len(i),
                     tv=int(data["tv"].sum()),used=c.used_total,used_tv=c.used_tv,
                     eligible=int(c.eligible),event=res.event_label,flags=",".join(res.flags) or "-",
                     pooled=sp.map_class if sp else "-",tv_class=st.map_class if st else "-",
                     p_cont=round(sp.post["continuous"],6) if sp else "-",
                     tv_cont=round(st.post["continuous"],6) if st else "-"))
        print("Reviewed",lab,person,len(i),flush=True)
    out("phase_review",rows)


if __name__=="__main__":
    spans = windows()
    bp,tv,grid,gt,raw,h,prev,runs,g,chip = calls(spans,include_chip=True)
    disputed(spans,bp,gt,prev)
    specificity(bp,tv,grid,gt,chip,g)
    modern_limits(spans,bp,gt,chip)
    from confirmation import audit_modern
    audit_modern(g,chip,prev)
    phase(spans,bp,gt,raw,h,prev,runs)
