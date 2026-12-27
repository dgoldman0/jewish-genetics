"""Describe which read positions produced the aggregate rare-allele counts, after scoring."""
import numpy as np

from analyze_reads import get, counts
from common import TESTS, emit
from intervals import intervals


def main():
    data = []
    for label,pairs in TESTS.items():
        key = "1" if label.startswith("1") else label[:2]
        for a,b in pairs:
            x,y = get(a,key),get(b,key)
            bp = x["pos"]
            af = x["af_all"]
            maf = np.minimum(af,1-af)
            m = ~x["in_panel"] & (maf>=.01-1e-10) & (maf<=.05+1e-10)
            for trim in ("standard","strict"):
                ra,rb = counts(x,a,trim),counts(y,b,trim)
                which = (af<.5).astype(int)
                joint = m & np.where(which,ra[1]*rb[1]>0,ra[0]*rb[0]>0)
                for side,(lo,hi,_,_) in intervals(label).items():
                    for i in np.flatnonzero(joint & (bp>=lo) & (bp<=hi)):
                        j = which[i]
                        eur = x["af_eur"][i]
                        data.append(dict(window=label,part=side,a=a,b=b,trim=trim,bp=bp[i],
                                         ref=chr(x["ref"][i]),alt=chr(x["alt"][i]),tv=int(x["is_tv"][i]),
                                         minor=chr(x["alt" if j else "ref"][i]),
                                         worldwide=round(maf[i],7),eur_clipped=round(eur if j else 1-eur,7),
                                         a_minor=ra[j,i],a_total=ra[:,i].sum(),
                                         b_minor=rb[j,i],b_total=rb[:,i].sum()))
    emit("shared_sites",data)


if __name__=="__main__":
    main()
