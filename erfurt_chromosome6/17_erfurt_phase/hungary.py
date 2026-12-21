"""Direct comparison and conditional recovery on the Hungarian burial's observed markers."""
import numpy as np
from stage import require, save

DRAWS = 5000


def metrics(x, f, m, left, tv):
    mismatch = x != f
    return dict(n=len(f), tv_n=int(tv.sum()), distinct=int((f != m).sum()),
                tv_distinct=int(((f != m) & tv).sum()),
                father=mismatch.sum(-1), mother=(x != m).sum(-1),
                tv_father=mismatch[..., tv].sum(-1), tv_mother=(x[..., tv] != m[tv]).sum(-1),
                left_father=mismatch[..., left].sum(-1), left_mother=(x[..., left] != m[left]).sum(-1),
                right_father=mismatch[..., ~left].sum(-1), right_mother=(x[..., ~left] != m[~left]).sum(-1))


def hungary(d, dest):
    target, peers = d["raw"][0], d["raw"][1:]
    observed = (target < 3) & d["ok"] & d["prev"]
    covered = (peers < 3).sum(0) >= 10
    main = d["focus"] & observed
    retain = main & ~d["used"] & covered
    require(np.all((target[retain] == 0) | (target[retain] == 2)), "pseudo-haploid target")
    rows = []
    for mask, label in ((main, "all"), (main & ~d["used"], "off_arrays"), (retain, "matched"),
                        (~d["focus"] & observed, "flank"), (~d["focus"] & observed & ~d["used"], "flank_off")):
        spans = [("full", mask)]
        if not label.startswith("flank"):
            spans += [("left", mask & d["hleft"]), ("right", mask & ~d["hleft"])]
        for span, sel in spans:
            row = metrics(target[sel] // 2, d["f"][sel], d["m"][sel], d["hleft"][sel], d["tv"][sel])
            rows.append(dict(grid=label, span=span, **row))
    save(dest / "hungary.tsv", rows)
    rng = np.random.default_rng(181025)
    panel = peers[:, retain]
    f, m, left, tv = (d[k][retain] for k in ("f", "m", "hleft", "tv"))
    require(len(f) > 0 and (panel < 3).sum(0).min() >= 10, "peer support")
    p = (panel == 2).sum(0) / (panel < 3).sum(0)
    base = panel[rng.integers(len(panel), size=DRAWS)]
    fill = base == 3
    null = np.where(fill, rng.random(base.shape) < p, base == 2).astype("i1")
    replace = rng.random(null.shape) < .5
    flip = rng.random(null.shape) < .01
    def implant(v):
        return np.where(replace, v ^ flip, null)
    stats = {name: metrics(x, f, m, left, tv) for name, x in (
        ("background", null), ("paternal", implant(f)), ("maternal", implant(m)),
        ("observed", target[None, retain] // 2))}
    ref = np.sort(stats["background"]["father"])
    med = float(np.median(stats["background"]["tv_father"]))
    results = []
    for name, r in stats.items():
        good = (np.searchsorted(ref, r["father"], side="right") <= DRAWS * .05) & (r["tv_father"] < med)
        good &= (len(f) >= 100) & (tv.sum() >= 20) & (r["father"] < r["mother"])
        both = good & (r["left_father"] < r["left_mother"]) & (r["right_father"] < r["right_mother"])
        results.append(dict(model=name, n=len(f), tv_n=int(tv.sum()), peers=len(peers),
                            filled=int(fill.sum()), cells=fill.size, draws=len(good),
                            median_f=float(np.median(r["father"])), median_m=float(np.median(r["mother"])),
                            median_tv_f=float(np.median(r["tv_father"])),
                            median_tv_m=float(np.median(r["tv_mother"])),
                            no_more_than_target=int(np.sum(r["father"] <= stats["observed"]["father"][0])),
                            pooled_pass=int(good.sum()), both_halves=int(both.sum())))
    save(dest / "recovery.tsv", results)
