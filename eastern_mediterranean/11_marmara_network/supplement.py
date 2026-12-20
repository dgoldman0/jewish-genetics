"""Check the other 24 historical network genomes on their saved, narrower imputation grid."""
from types import SimpleNamespace as NS
import h5py
import numpy as np

from materials import source, save, check
from model import group, score_rows, fmt
from calibrate import draws, maxima, threshold


def coordinates(paths,d):
    sizes = []
    for c in range(1,23):
        with h5py.File(paths[f"grid_{c}"],"r") as v:
            sizes.append(len(v["variants/POS"]))
            if c==18:
                bp = v["variants/POS"][:]
                ref,alt = (v["variants/"+k][:].astype(str) for k in ("REF","ALT"))
    check(sum(sizes)==1101011 and (np.diff(bp)>0).all(),"Saved marker order")
    _,x,y = np.intersect1d(d.bp,bp,assume_unique=True,return_indices=True)
    check(len(x)>1000 and (d.ref[x]==ref[y]).all() and (d.alt[x]==alt[y]).all(),"Saved alleles")
    return x,y+sum(sizes[:17]),sum(sizes)


def evaluate(paths,g,d,h,dest):
    people = [r for r in source("network") if r["group"] in ("4b","4d")]
    check(len(people)==24,"Secondary sample count")
    x,y,size = coordinates(paths,d)
    audit,all_phase,calls = [],[],[]
    for r in people:
        name = r["person"]
        with np.load(paths["extra_"+name]) as z:
            gp = z["gp"]
            check(gp.shape==(size,3) and z["gt"].shape==(size,2),"Imputed dimensions")
            gp99 = (gp.max(1)>=.99).mean()
            check(abs(gp99-float(r["gp99"]))<=.00005001,(name,gp99,r["gp99"]))
            check((gp99>=.65)==(r["eligible"]=="1"),name)
            gt = z["gt"][y]
            dosage = gt.sum(1)
            check(gt.min()>=0 and gt.max()<=1 and np.isfinite(gp[y]).all(),"Diploid calls")
            high = gp[y,dosage]>=.99
            check(np.array_equal(high,gp[y].max(1)>=.99),"Phased call posterior")
        raw = d.raw[g.ids.index(r["direct"]),x]
        hom = (raw<2)&high&(dosage!=1)
        wrong = hom&(raw*2!=dosage)
        check(hom.sum()>0 and wrong.sum()<=.05*hom.sum(),("Orientation",name))
        genos = np.full(len(d.bp),3,"u1")
        genos[x[high]] = dosage[high]
        phase = np.full((2,len(d.bp)),3,"u1")
        phase[:,x] = gt.T
        calls.append(genos[d.use])
        all_phase.append(phase[:,d.use])
        audit.append(dict(person=name,direct=r["direct"],role=r["role"],group=r["group"],gp99=fmt(gp99),
                          eligible=r["eligible"],review=r["review"],clear=int(r["eligible"]=="1" and r["review"]=="none"),
                          aligned=len(x),usable=int(d.use[x].sum()),high_confidence=int((calls[-1]<3).sum()),
                          homozygotes=int(hom.sum()),disagreements=int(wrong.sum()),
                          tv_sites=int((hom&d.tv[x]).sum()),tv_disagreements=int((wrong&d.tv[x]).sum())))
    save(dest/"extra_qc.tsv",audit)
    hh = NS(**{**vars(h),"phase":np.array(all_phase)})
    t = group("imputed",[r["person"] for r in audit],np.array(calls),
              [int(r["eligible"]) for r in audit],[r["clear"] for r in audit],h.bp,h.cm,h.tv,
              [r["review"] if r["eligible"]=="1" else "low_gp99" for r in audit])
    check(t.keep.sum()==23,"Secondary eligible count")
    save(dest/"extra.tsv",({**r,"cohort":"extra"} for r in score_rows(t,hh)))
    peak = maxima(t,hh,draws(hh)[0])
    save(dest/"extra_maxima.tsv",(dict(trial=i,extra=fmt(v)) for i,v in enumerate(peak)))
    print("Secondary diploid cutoff",fmt(threshold(peak)),flush=True)
