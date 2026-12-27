"""Describe modern homozygosity and direct historical agreement after the regional search."""
from common import np, sc, orig, previous, REGIONS, out, inp, PAIR, ER
from extensions import ORIGINAL


def audit_modern(g, chip, prev):
    # Independent readback against the parent public array cache, in parent A1 order.
    with np.load(orig.HIST) as d, np.load(orig.MODERN) as m:
        a1,a2 = d["a1"],d["a2"]
        index = m["BB_loc"]
        ids = (d["chrom"][index]==6)
        common,j,k = np.intersect1d(d["bp"][index[ids]],chip["bp"],return_indices=True)
        ix = index[ids][j]
        ab = np.array([chr(a1[q])+chr(a2[q]) for q in ix])
        assert all(x==y or x==y[::-1] for x,y in zip(ab,chip["ab"][k]))
        z = g[:,k].copy()
        flip = ab!=chip["ab"][k]
        z[:,flip] = orig.FLIP[z[:,flip]]
        assert np.array_equal(m["BB"][:,ids][:,j],z)
    hi = REGIONS["full"][1]
    inside = (chip["bp"]>=REGIONS["full"][0])&(chip["bp"]<=hi)
    seq = previous("sequence")
    labels = {int(r["bp"]):r for r in seq}
    twelve = np.array([int(r["bp"]) for r in seq if r["conditional_base"]=="."])
    six = np.array([int(r["bp"]) for r in seq if r["excludes_modern_phase"]!="."])
    assert (len(twelve),len(six))==(12,6)
    # This is a modern comparison series, never a replacement for the historical sequence.
    proxy = []
    original = {int(r["bp"]):r for r in previous("haplotype")}
    for j in np.flatnonzero(inside):
        p = int(chip["bp"][j])
        r = original[p]
        assert chip["ab"][j]==r["alt"]+r["ref"]
        allele = {0:r["ref"],2:r["alt"]}.get(g[47,j],".")
        status = "missing" if g[47,j]==3 else "either" if g[47,j]==1 else "fixed"
        def comparison(estimate):
            if estimate not in "ACGT" or allele==".":
                return "."
            return "agree" if allele==estimate else "differ"
        proxy.append(dict(chrom=6,bp=p,rsid=r["rsid"],grid=r["grid"],tv=r["tv"],status=status,
                          modern_B0047=allele,historical_pair=r["historical_pair"],
                          comparison=comparison(r["historical_pair"]),four=r["conditional_base"],
                          four_comparison=comparison(r["conditional_base"])))
    out("modern_proxy",proxy)
    names = set(inp("bray")[2]["ids"].split(",")) | {"B0258","B0324"}
    rows,detail = [],[]
    for tag,positions in (("open",twelve),("disputed",six)):
        j = np.searchsorted(chip["bp"],positions)
        assert np.array_equal(chip["bp"][j],positions)
        allele = np.array([2 if ab[0]==labels[p]["modern_phase"] else 0 for ab,p in zip(chip["ab"][j],positions)])
        assert all(ab[1-x//2]==labels[p]["modern_phase"] for ab,p,x in zip(chip["ab"][j],positions,allele))
        forced = (g[:,j]==allele).sum(1)
        excluded = (g[:,j]==2-allele).sum(1)
        rows.append(dict(test=tag,markers=len(j),sample_size=len(g),called=(g[:,j]<3).all(1).sum(),
                         force_all=(forced==len(j)).sum(),
                         allow_all=((excluded==0)&(g[:,j]<3).all(1)).sum(),ids=",".join(
                         f"B{i:04}" for i in np.flatnonzero(forced==len(j))) or "."))
        for who in sorted(names):
            i = int(who[1:])
            detail.append(dict(sample=who,test=tag,called=(g[i,j]<3).sum(),
                               force_estimated=forced[i],exclude_estimated=excluded[i],either=(g[i,j]==1).sum()))
    out("specific_bases",rows)
    out("alleles",detail)
    hist = np.full((2,len(chip["bp"])),3,"u1")
    _,ih,ic = np.intersect1d(prev["hbp"],chip["bp"],return_indices=True)
    hist[:,ic] = prev["hist"][:2,ih]
    base = sc.build_consensus_template(hist)[0]
    checks,wide = [],[]
    for lab in ("full","primary","trim250","erfurt"):
        lo,hi = REGIONS[lab]
        mask = (chip["bp"]>=lo)&(chip["bp"]<=hi)
        use = mask&np.isin(base,[0,2])
        het = (g[:,mask]==1).sum(1)
        available = (g[:,mask]<3).sum(1)
        adequate = available>=.9*mask.sum()
        wide.append(dict(window=lab,sites=mask.sum(),chromosome6_crosscheck=len(common),
                    panel=len(g),adequate=adequate.sum(),min_het=het[adequate].min(),
                    median_het=np.median(het[adequate]),max_het=het[adequate].max(),
                    zero_het=((het==0)&adequate).sum()))
        for name in sorted(names):
            i = int(name[1:])
            obs = use&(g[i]<3)
            bad = obs&(g[i]==2-base)
            checks.append(dict(window=lab,sample=name,array=available[i],heterozygous=het[i],
                    called=obs.sum(),bad=bad.sum(),tv=(obs&chip["trans"]).sum(),bad_tv=(bad&chip["trans"]).sum(),
                    first=chip["bp"][bad][0] if bad.any() else ".",last=chip["bp"][bad][-1] if bad.any() else "."))
    out("homozygosity",wide)
    out("direct",checks)
    # Preserve the 12 conditional resolutions and all bases required by the six people.
    ids = ORIGINAL+("B0047","B0168")
    lo = next(int(r["lo"]) for r in inp("spans") if r["test"]=="M13692")
    ix = np.flatnonzero(inside&(chip["bp"]>=lo))
    z = np.vstack([hist,g[[int(k[1:]) for k in ids]]])[:,ix]
    all6,joint,conflict = sc.build_consensus_template(z)
    assert joint.sum()==251 and not conflict.any()
    resolved = []
    for col in np.flatnonzero(joint):
        j = ix[col]
        ab,p = chip["ab"][j],int(chip["bp"][j])
        r = labels[p]
        a = ab[1-all6[col]//2] if all6[col]!=1 else "."
        assert r["conditional_base"] in (a,".")
        resolved.append(dict(bp=p,rsid=r["rsid"],grid=r["grid"],tv=r["tv"],original=r["conditional_base"],
                         with_pair=a,estimated=r["modern_phase"],**{k:[2*ab[1],ab[::-1],2*ab[0]][g[int(k[1:]),j]]
                         for k in ids[-2:]}))
    out("conditional",resolved)
