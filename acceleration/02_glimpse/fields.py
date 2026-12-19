"""Diagnose decoded record differences after the timed comparison. Check native numeric fields."""
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from cyvcf2 import VCF

from pilot import HVAR, OUT, REGIONS, WORK, decoded, read, require, run, write

FORMATS = ("GT", "DS", "GP")
INFOS = ("RAF", "AF", "INFO")


def inspect(tmp, i, method):
    dest = tmp/f"{i}_{method}.bcf"
    run(method, i, dest, WORK/f"fields_{i}_{method}.log")
    h = decoded(dest)
    expected = {r["decoded"] for r in read(OUT/"agreement.tsv")
                if int(r["region"]) == i and r["method"] == method}
    require(expected == {h}, "timed and follow-up records")
    v = VCF(str(dest))
    require(v.samples == [HVAR], "sample")
    data, tv = [], []
    for row in v:
        require(set(row.FORMAT) == set(FORMATS) and {k for k, _ in row.INFO} == set(INFOS), "BCF layout")
        tv.append(len(row.ALT) == 1 and row.REF+row.ALT[0] in {"AC", "CA", "GT", "TG", "AT", "TA", "CG", "GC"})
        data.append((*row.genotype.array()[0], row.format("DS")[0, 0], *row.format("GP")[0],
                     *(row.INFO[k] for k in INFOS)))
    v.close()
    values = np.asarray(data, dtype=np.float64)
    require(np.isfinite(values).all(), "nonfinite BCF value")
    return np.asarray(tv), values, h


def audit(tmp):
    result = []
    fields = dict(GT=slice(0, 3), DS=3, GP=slice(4, 7), RAF=7, AF=8, INFO=9)
    for i in REGIONS:
        tv, ref, expected = inspect(tmp, i, "installed")
        for name in (("direct", "gpu") if i == 0 else ("direct",)):
            mask, v, h = inspect(tmp, i, name)
            require(np.array_equal(tv, mask), "transversions")
            for markers, use in (("all", slice(None)), ("tv", tv)):
                d = np.abs(v[use]-ref[use])
                for field, key in fields.items():
                    a = d[:, key].reshape(len(d), -1)
                    result.append(dict(region=i, method=name, markers=markers, field=field, sites=len(a),
                                       changed=int((a != 0).any(1).sum()), max_abs=float(a.max()),
                                       decoded=h, installed=expected))
            write("fields", result, OUT)
            print(i, name, "records with any difference", int((ref != v).any(1).sum()))


if __name__ == "__main__":
    with TemporaryDirectory(dir=WORK) as folder:
        audit(Path(folder))
