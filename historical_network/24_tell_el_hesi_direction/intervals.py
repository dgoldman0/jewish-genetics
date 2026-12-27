"""Keep the registered physical windows intact, extending 2 cM on the original map."""
from functools import lru_cache

import h5py
import numpy as np

from common import panels, WINDOWS

CONTROLS = {"positive": (4,25.,34.883), "opposite": (4,27.042,33.)}


@lru_cache(None)
def genetic_map(ch):
    with h5py.File(panels.H5_35_DIR / f"ch{ch}.h5") as h:
        bp = h["variants/POS"][:]
        cm = h["variants/MAP"][:].astype(float) * 100
    if not (np.all(np.diff(bp)>0) and np.all(np.diff(cm)>=0)):
        raise ValueError("Invalid map")
    return bp,cm


def intervals(label):
    if label in CONTROLS:
        ch,a,b = CONTROLS[label]
        bp,cm = genetic_map(ch)
        selected = bp[(cm>=a) & (cm<=b)]
        return {"core":(int(selected.min()), int(selected.max()), a, b)}
    ch,lo,hi = WINDOWS[label]
    bp,cm = genetic_map(ch)
    a,b = np.interp([lo,hi],bp,cm)
    if a-2 < cm[0] or b+2 > cm[-1]:
        raise ValueError("Flanks exceed the original genetic map")
    left = int(np.ceil(np.interp(a-2,cm,bp)))
    right = int(np.floor(np.interp(b+2,cm,bp)))
    return {"left":(left,lo-1,a-2,a), "core":(lo,hi,a,b), "right":(hi+1,right,b,b+2)}
