"""Sensitivity to two observed transitions. Aggregate only, without exporting modern genotypes."""
import numpy as np
import pysam

from common import OUT, TESTS, panels, emit, reads
from analyze_reads import get, counts, score
from intervals import intervals
from roster import rows

SITES = {238361101:("G","A"),239729732:("C","T")}


def modern():
    eur,world = panels.load_kg_panel()
    with pysam.VariantFile(str(panels.KG_REF_DIR/"ALL.chr2.biallelic_snps.bcf")) as f:
        assert set(world)==set(f.header.samples)
        genotypes = []
        for pos,(ref,alt) in SITES.items():
            site, = [v for v in f.fetch("2",pos-1,pos) if v.pos==pos]
            assert site.alleles==(ref,alt)
            if not all(s.phased and None not in s["GT"] and len(s["GT"])==2 for s in site.samples.values()):
                raise ValueError("Unphased or missing genotype")
            genotypes.append({i:s["GT"] for i,s in site.samples.items()})
    out = []
    for ref,names in [("eur",eur),("all",world)]:
        a,b = [np.array([g[n] for n in names]) for g in genotypes]
        out.append(dict(ref=ref,people=len(names),copies=a.size,A_238361101=a.sum(),
                        T_239729732=b.sum(),both_same_copy=int((a*b).sum()),
                        both_same_person=int(((a.sum(axis=1)>0)&(b.sum(axis=1)>0)).sum())))
    emit("modern_tags",out)
    print(out)


def leverage():
    original = {}
    for f in ("read_tests","read_boundaries"):
        for s in rows(OUT/(f+".tsv")):
            original[s["window"],s["a"],s["b"],s.get("part","core"),s["trim"],s["ref"],s["markers"]] = s
    data = []
    for label in ("2q","2q_core"):
        for a,b in TESTS[label]:
            x,y = get(a,"2q"),get(b,"2q")
            bp = x["pos"]
            for part,(lo,hi,_,_) in intervals(label).items():
                include = ~x["in_panel"] & (bp>=lo) & (bp<=hi)
                omit = np.isin(bp,list(SITES))
                for trim in ("standard","strict"):
                    ra,rb = counts(x,a,trim),counts(y,b,trim)
                    for ref in ("eur","all"):
                        base = original[label,a,b,part,trim,ref,"all"]
                        # Only the deterministic likelihood is exported. No new simulated test.
                        new = score(ra,rb,x["af_"+ref],include & ~omit,1)
                        data.append(dict(window=label,a=a,b=b,part=part,trim=trim,ref=ref,
                                         n_removed=int(base["n_sites"])-new["n_sites"],
                                         original=base["llr"],without=new["llr"]))
    emit("site_sensitivity",data)
    print([x for x in data if x["n_removed"] and x["trim"]=="standard" and x["ref"]=="eur"])


if __name__=="__main__":
    leverage()
    modern()
