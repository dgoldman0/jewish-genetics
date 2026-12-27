"""Rebuild the archived survey marker order. Count necessary shared bases at each position."""
import subprocess
import sys
import ancIBD
from trio_data import *
import genetic_kinship.copies as copies
import genetic_kinship.phase_review as review


def inputs():
    ledger = read(BOUNDARY/"outputs/inputs.tsv")
    pins = {r["input"]:r for r in ledger}
    rows=[]
    def pinned(p,name=None):
        r=pins[name or p.name]
        assert digest(p)==r["sha256"] and p.stat().st_size==int(r["bytes"]),p
        rows.append(r)
    for f,label in zip(H5,("medieval_ch6.h5","levant_ch6.h5")):
        pinned(f,label)
    for p in (HIST,bcf(6),gmap(6),old.KG_PANEL_FILE,old.BCFTOOLS):
        pinned(p)
    for k in ("wgs","erfurt","syria"):
        for suffix in (".npz",".json"):
            pinned(CACHE/(k+suffix))
    for k in ("ERR16914979.fastq.gz","ERR9837046.sra","ERR9856820.sra"):
        rows.append(pins[k])
    for path in (PARENT/"chr6_reconstruction/panel.py",PARENT/"register.py",PARENT/"prepare.py",
                 PARENT/"chr6_dating/lengths.py",PARENT/"chr6_dating/outputs/windows.tsv",
                 BOUNDARY/"outputs/inputs.tsv",BOUNDARY/"outputs/samples.tsv",
                 CARRIERS/"outputs/spans.tsv",CARRIERS/"outputs/compatibility.tsv",
                 SURVEY/"outputs/stage1_cluster_carriers.tsv",SURVEY/"outputs/stage1_cluster_mj_extensions.tsv",
                 SURVEY/"stage1_levant_mj35_ancibd_screen.py",
                 *(PARENT/"chr6_disagreements"/"outputs"/(name+".tsv") for name in ("tags","six"))):
        rows.append(record(path,str(path.relative_to(ROOT)),"Public studies through 49fe355"))
    for path in (Path(copies.__file__),*(Path(copies.__file__).parent/p for p in ("inference.py","model.py","markers.py")),
                 *sorted(Path(review.__file__).parent.glob("*.py"))):
        rows.append(record(path,str(path.relative_to(GND)),TOOL))
    package=Path(ancIBD.__file__).parent
    for p in [*(package/(n+".py") for n in ("run","main","emission","loaddata","postprocessing","transition","hmm")),
              *sorted(package.glob("cfunc*.so"))]:
        rows.append(record(p,"ancIBD/"+p.name,"ancIBD survey environment"))
    out("sources",rows)
    samples=read(BOUNDARY/"outputs/samples.tsv")
    assert {r["sample"] for r in samples}==set(IDS) and all(r["build"]=="GRCh37" for r in samples)
    out("samples",samples)


def observed():
    an=dict(np.load(HIST))
    gt,gp=[],[]
    with h5py.File(H5[0]) as h,h5py.File(H5[1]) as e:
        for k in ("POS","REF","ALT","MAP"):
            assert np.array_equal(h["variants/"+k][:],e["variants/"+k][:]),k
        bp=h["variants/POS"][:].astype("i8")
        cm=h["variants/MAP"][:].astype(float)*100
        af=h["variants/AF_ALL"][:].astype(float).reshape(-1)
        ab=np.char.add(h["variants/REF"][:],h["variants/ALT"][:]).astype("U2")
        assert (np.diff(bp)>0).all() and (np.diff(cm)>=0).all() and len(af)==len(bp)
        a,b,flip=h5_map(h,an,6)
        grid=np.zeros(len(bp),bool)
        grid[b]=True
        raw=np.full((len(bp),3),3,"i1")
        for j,who in enumerate(IDS):
            f=e if who==R else h
            idx=f["samples"][:].astype(str).tolist().index(who)
            gt.append(f["calldata/GT"][:,idx])
            gp.append(f["calldata/GP"][:,idx])
            obs=an["g"][an["ids"].tolist().index(who),a]
            raw[b,j]=np.where(flip,FLIP[obs],obs)
    gt,gp=np.stack(gt,1),np.stack(gp,1)
    assert np.isfinite(gp).all() and np.isin(gt,[0,1]).all()
    assert not ((gp.max(2)>=.99)&(gt.sum(2)!=gp.argmax(2))).any()
    assert np.isin(raw,[0,2,3]).all()
    x=np.load(CACHE/"wgs.npz")
    pos=x["pos"]
    refalt=np.char.add(x["ref"].view("S1"),x["alt"].view("S1")).astype(str)
    counts=[]
    for name in ("wgs","erfurt","syria"):
        with np.load(CACHE/(name+".npz")) as y:
            for k in ("pos","ref","alt"):
                assert np.array_equal(x[k],y[k])
            counts.append(np.stack([y["t7"].T,y["t2"].T]))
    calls=np.stack(counts,2).astype("i4")
    _,i,j=np.intersect1d(bp,pos,return_indices=True)
    assert np.array_equal(ab[i],refalt[j])
    read_counts=np.full((2,len(bp),3,2),-1,"i4")
    read_counts[:,i]=calls[:,j]
    d=dict(bp=bp,cm=cm,ab=ab,af=af,hap=gt,gp=gp,raw=raw,tv=tv_mask(ab),grid=grid,reads=read_counts)
    np.savez(WORK/"observed.npz",**d)
    np.savez(WORK/"read_grid.npz",bp=pos,ab=refalt,calls=calls)
    summarize(d)


def summarize(d):
    bp,gt,prob=d["bp"],d["hap"].sum(2),d["gp"].max(2)
    rows,tables,issues=[],[],[]
    for cutoff in (.99,.999):
        known=prob>=cutoff
        both=known[:,0]&known[:,1]
        opposing=both&(np.abs(gt[:,0].astype(int)-gt[:,1])==2)
        open_site=both&(gt[:,0]==1)&(gt[:,1]==1)
        forced=both&~(opposing|open_site)
        allele=np.where(gt[:,0]==1,gt[:,1],gt[:,0])//2
        test=forced&known[:,2]
        conflict=test&(gt[:,2]==2*(1-allele.astype(int)))
        opposite=conflict&(gt[:,0]==1)
        for name,(lo,hi) in BOUNDS.items():
            for group,mask in (("all",bp>0),("grid",d["grid"]),("other",~d["grid"]),("tv",d["tv"])):
                m=inside(bp,name)&mask
                def count(x):
                    return (m&x).sum()
                tables.append(dict(region=name,lo=lo,hi=hi,cutoff=cutoff,markers=group,sites=m.sum(),
                    TE=count(both),TE_conflict=count(opposing),unresolved=count(open_site),
                    required=count(forced),joint=count(both&known[:,2]),tested_R=count(test),
                    R_conflict=count(conflict),opposite_in_T=count(opposite),
                    all_het_resolved_R=count(open_site&known[:,2]&(gt[:,2]!=1))))
        for i in np.flatnonzero(inside(bp,"long")):
            base=d["ab"][i][int(allele[i])] if forced[i] else "."
            joint=base
            if conflict[i] or opposite[i]:
                joint="!"
            elif open_site[i] and known[i,2] and gt[i,2]!=1:
                joint=d["ab"][i][int(gt[i,2]//2)]
            elif not known[i,2]:
                joint="."
            if cutoff==.99:
                row=dict(bp=bp[i],cm=rnd(d["cm"][i]),ref=d["ab"][i][0],alt=d["ab"][i][1],
                         tv=int(d["tv"][i]),grid=int(d["grid"][i]))
                for j,k in enumerate("TER"):
                    row[k+"_dose"]=gt[i,j]
                    row[k+"_gp"]=repr(float(prob[i,j]))
                rows.append(row)
            else:
                row=by_bp[bp[i]]
            suffix=str(round(1000*cutoff))
            row["TE_"+suffix]=base
            row["TER_"+suffix]=joint
            if conflict[i] and cutoff==.99:
                entry=dict(bp=bp[i],region=next(x for x in ("before","disputed","common","tip","after")
                    if BOUNDS[x][0]<=bp[i]<=BOUNDS[x][1]),tv=row["tv"],TE=base,
                    opposite_in_T=int(opposite[i]),at999=int(prob[i].min()>=.999),min_gp=rnd(prob[i].min()))
                for j,k in enumerate("TER"):
                    entry[k+"_dose"]=gt[i,j]
                    u=d["reads"][0,i,j]
                    entry[k+"_ref"]=u[0] if u[0]>=0 else "."
                    entry[k+"_alt"]=u[1] if u[1]>=0 else "."
                issues.append(entry)
        by_bp={r["bp"]:r for r in rows}
    out("sequence",rows)
    out("reconstruction",tables)
    out("conflicts",issues)
    print([r for r in tables if r["region"] in ("long","common") and r["markers"]=="all"])


def donors():
    d=load()
    rg=load("read_grid")
    sel=inside(d["bp"],(85000000,114000000))
    shared=(rg["calls"][1].sum(2)>0).all(1)
    sites=np.union1d(d["bp"][sel],rg["bp"][shared])
    path=WORK/"wanted.tsv"
    path.write_text("".join(f"6\t{p}\n" for p in sites))
    ids=subprocess.check_output([old.BCFTOOLS,"query","-l",bcf(6)],text=True).splitlines()
    pops={r["sample"]:r["pop"] for r in read(old.KG_PANEL_FILE)}
    eur=np.array([pops[s] in ("CEU","IBS","GBR","FIN","TSI") for s in ids])
    assert eur.sum()==503 and len(ids)==2504
    x=np.zeros((len(sites),2*int(eur.sum())),"i1")
    alt=np.zeros(len(sites),"i4")
    seen=np.zeros(len(sites),"i4")
    refalt=np.full(len(sites),"","U2")
    cmd=[old.BCFTOOLS,"query","-r","6:85000000-114000000","-T",path,"-f",
         r"%POS\t%REF\t%ALT[\t%GT]\n",bcf(6)]
    with subprocess.Popen(cmd,stdout=subprocess.PIPE) as proc:
        for line in proc.stdout:
            p,r,a,calls=line.rstrip().split(b"\t",3)
            j=int(np.searchsorted(sites,int(p)))
            assert int(p)==sites[j]
            z=np.frombuffer(calls+b"\t",dtype="u1").reshape(len(ids),4)
            assert (z[:,1]==124).all()
            g=z[:,[0,2]]-48
            assert (g<=1).all()
            alt[j]=int(g.sum())
            x[j]=g[eur].flatten()
            refalt[j]=(r+a).decode()
            seen[j]+=1
        assert proc.wait()==0
    for pos,ab in ((d["bp"][sel],d["ab"][sel]),(rg["bp"][shared],rg["ab"][shared])):
        ix=indices(sites,pos)
        assert (seen[ix]==1).all() and np.array_equal(refalt[ix],ab),((seen[ix]!=1).sum(),(ab!=refalt[ix]).sum())
    np.savez(WORK/"donors.npz",bp=sites,x=x,alt=alt,ab=refalt)
    print("Aligned panel",len(sites),"raw positions",shared.sum(),"imputed",sel.sum())


if __name__=="__main__":
    inputs()
    observed()
    donors()
