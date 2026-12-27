"""Fixed GRCh37 alleles and compact input ledger shared by the comparisons."""
from pathlib import Path
import sys
from fetch import HERE, ROOT, WORK, CACHE, RUNS, digest

PARENT = HERE.parent
PRIOR = PARENT/"chr6_reconstruction"
EDGE = PARENT/"chr6_disagreements"
CARRIERS = PARENT/"chr6_carriers"
DATE = PARENT/"chr6_dating"
OUT = HERE/"outputs"
OUT.mkdir(exist_ok=True)
WORK.mkdir(exist_ok=True)
sys.path.insert(0,str(CARRIERS))
from common import orig, sc, old, np, h5py, save, read, record, GND
sys.path.insert(0,str(DATE))
# The parent imported a different study.py from the public snowball workflow.
sys.modules.pop("study", None)
import study as dated
import screen as references

START, END = 100289626, 106369045
EDGE_END = 100403514
LOW, HIGH = START-1000000, END+1000000
R,T,E = "R3359.SG","ROQ4","I13865.AG"
SIX = read(EDGE/"outputs/six.tsv")
TAGS = read(EDGE/"outputs/tags.tsv")
DISPUTED = [int(r["bp"]) for r in SIX]
assert len(DISPUTED)==6 and len(TAGS)==54 and DISPUTED[-1]==EDGE_END
M, H = ("".join(r[k] for r in SIX) for k in ("modern","hist"))
assert M=="TGCGAG" and H=="CTTAGA"
STEP = 250000


def out(key,rows,fields=None):
    save(OUT/(key+".tsv"),rows,fields)


def inp(key):
    return read(OUT/(key+".tsv"))


def data():
    return dict(np.load(WORK/"aligned.npz"))


def build():
    """Adapt the existing Bray and public-panel alignments without estimating any bases."""
    d = dict(np.load(orig.HIST))
    h,_ = orig.historical(6,LOW,HIGH,d,orig.TESTS["T17"])
    g,chip = orig.modern(6,LOW,HIGH,d,h,orig.bray(d))
    keep = chip["valid"]
    bp,ab,tv,g = chip["bp"][keep],chip["ab"][keep],chip["trans"][keep],g[:,keep]
    proxy = np.where(np.isin(g[47],[0,2]),g[47]//2,3).astype("u1")
    idx = (bp>=START)&(bp<=END)
    earlier = read(CARRIERS/"outputs/modern_proxy.tsv")
    assert bp[idx].tolist()==[int(r["bp"]) for r in earlier]
    for i,r in zip(np.flatnonzero(idx),earlier,strict=True):
        if proxy[i]!=3:
            assert ab[i][1-proxy[i]] == r["modern_B0047"]
        else:
            assert r["status"]!="fixed"
    ix = np.searchsorted(bp,DISPUTED)
    assert bp[ix].tolist()==DISPUTED
    assert "".join(ab[i][1-proxy[i]] for i in ix)==M
    k = {int(p):s[::-1] for p,s in zip(bp,ab)}
    arrays = dict(bp=bp,ab=ab,tv=tv,g=g,proxy=proxy,original=chip["discovery"][keep],
                  focal=idx, rs=chip["rs"][keep])
    stats = []
    for panel,src in (("kg",dated.KG),("hg",dated.HG)):
        ids,eur,calls = references.panel(src,k)
        x = np.full((2*len(ids),len(bp)),3,"u1")
        for j,p in enumerate(bp):
            if int(p) in calls:
                x[:,j]=calls[int(p)]
        arrays[panel] = x
        arrays[panel+"_eur"] = np.repeat(eur,2)
        stats.append(dict(panel=panel,people=len(ids),all_sites=len(bp),
                          aligned=len(calls),regional_sites=idx.sum(),
                          regional_present=((x[:,idx]<2).any(0)).sum(),
                          aligned_six=(x[:,ix]<2).any(0).sum()))
    assert (arrays["kg"]<2).all() and arrays["kg_eur"].sum()==1006
    out("alignment",stats)
    print(stats)
    np.savez(WORK/"aligned.npz",**arrays)


def sources():
    frozen = {}
    # The committed carrier ledger includes later local phase and catalogue checks.
    final = WORK/"carrier_inputs.tsv"
    if not final.exists():
        final = CARRIERS/"outputs/inputs.tsv"
    for folder in (PRIOR,EDGE,DATE,CARRIERS):
        for r in read(final if folder==CARRIERS else folder/"outputs/inputs.tsv"):
            frozen[r["input"]] = r
    rows = []
    def check(p,name=None):
        item = frozen[name or p.name]
        assert digest(p)==item["sha256"],p.name
        rows.append({k:item[k] for k in ("input","source","bytes","sha256")})
    for p in (orig.HIST,orig.bed("fam"),orig.bed("bed"),orig.bed("bim"),
              dated.KG,dated.HG,old.KG_PANEL_FILE,dated.old.CHAIN_FILE,dated.old.HGDP_META,
              orig.gmap(6),old.BCFTOOLS,old.AADR_SNP,orig.JAR,orig.SOURCE/"retained.tsv",Path(sc.__file__)):
        check(p)
    check(old.H5_35_DIR/"ch6.h5","medieval_ch6.h5")
    check(old.S52_H5_DIR/"ch6.h5","levant_ch6.h5")
    for key in ("markers.snp","panel.npz"):
        check(CARRIERS/"work/target"/key,"bundle/"+key)
    cohort, = read(CARRIERS/"outputs/cohort.tsv")
    for key,p in (("roster",CARRIERS/"work/target/panel.tsv"),("east",CARRIERS/"work/east.txt"),
                  ("west",CARRIERS/"work/west.txt")):
        assert digest(p)==cohort[key+"_sha"]
        rows.append(record(p,key+"/"+p.name,"Public chr6_carriers collection, Study 64 and AADR v66.p1"))
    for folder,names in ((PRIOR,["phasing","inputs"]),(PARENT,["samples"]),
                         (CARRIERS,["modern_proxy","refit_runs","cohort","inputs"]),
                         (DATE,["inputs"]),(EDGE,["six","tags","support","inputs","checkpoints"])):
        manifest = {r["file"]:r["sha256"] for r in read(folder/"checksums.tsv")}
        for key in names:
            p = folder/"outputs"/(key+".tsv")
            src = final if folder==CARRIERS and key=="inputs" else p
            assert digest(src)==manifest[p.name],p
            rows.append(record(src,str(p.relative_to(ROOT)),"Public comparison at 99f99ed"))
    for p in (PRIOR/"panel.py",DATE/"screen.py",DATE/"study.py",PARENT/"prepare.py",
              PARENT/"holdout.py",PARENT/"diagnostics.py",CARRIERS/"common.py",
              orig.SHARED/"phase.py",HERE/"DESIGN.md"):
        rows.append(record(p,str(p.relative_to(ROOT)),"Public preparation and design at 82bd219"))
    assert len({r["input"] for r in rows})==len(rows)
    out("base_inputs",rows)
    r = [x for x in read(PARENT/"outputs/samples.tsv") if x["sample"] in (R,T,E)]
    assert len(r)==3 and all(x["build"]=="GRCh37" for x in r)
    out("samples",r)


if __name__=="__main__":
    sources()
    build()
