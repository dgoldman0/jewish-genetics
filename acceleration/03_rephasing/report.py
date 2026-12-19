"""Combine region times within order before comparing the two orders."""
from statistics import mean

from offline import OUT, read, write, require

METHODS = ("control", "vector", "radeon", "twin")
IMPUTE = ("original", "shared")


def summary(out=OUT):
    rows = read(OUT/"times.tsv")
    results = []
    for mode in IMPUTE:
        for m in METHODS:
            stats = dict(imputation=mode, method=m)
            for metric in ("rephase", "wall", "setup", "flat", "matrix", "device"):
                pair = []
                for t in ("1", "2"):
                    selection = [x for x in rows if (x["imputation"], x["method"], x["trial"]) == (mode, m, t)]
                    require(sorted(r["region"] for r in selection) == ["0", "6"], "region pair")
                    pair.append(sum(float(x[metric+"_s"]) for x in selection))
                if metric in ("rephase", "wall"):
                    stats[metric+"_first_s"], stats[metric+"_reverse_s"] = [round(s, 8) for s in pair]
                stats[metric+"_s"] = round(mean(pair), 8)
            if m == "control":
                reference = stats
            for key in ("rephase", "wall"):
                stats[key+"_saved_pct"] = round(100*(1-stats[key+"_s"]/reference[key+"_s"]), 4)
            results.append(stats)
    write("summary", results, out)


if __name__ == "__main__":
    summary()
