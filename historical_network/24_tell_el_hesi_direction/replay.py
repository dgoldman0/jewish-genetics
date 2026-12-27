"""Isolate the change in the definition of off-panel sites from Study 23."""
import h5py
import numpy as np

from common import panels, WINDOWS, HESI, ERF, emit
from analyze_reads import get, counts, score


def main():
    with np.load(panels.MJ_PACKED_2M,allow_pickle=False) as z:
        bp = z["bp37"][z["chrom"]==1]
    with h5py.File(panels.H5_35_DIR/"ch1.h5") as h:
        original = np.union1d(bp,h["variants/POS"][:])
    x,y = get(HESI,"1"),get(ERF,"1")
    _,lo,hi = WINDOWS["1q"]
    pos = x["pos"]
    old = np.isin(pos,original)
    assert not (old & ~x["in_panel"]).any()
    data = []
    for panel,mask in (("study23",old),("study24",x["in_panel"])):
        for trim in ("standard","strict"):
            ra,rb = counts(x,HESI,trim),counts(y,ERF,trim)
            for markers in ("all","tv"):
                sites = (pos>=lo)&(pos<=hi)&~mask
                if markers=="tv":
                    sites &= x["is_tv"]
                for ref in ("eur","all"):
                    result = score(ra,rb,x["af_"+ref],sites,4096)
                    data.append(dict(mask=panel,trim=trim,markers=markers,ref=ref,**result))
    emit("mask_replay",data)
    print(data[0],data[8])


if __name__=="__main__":
    main()
