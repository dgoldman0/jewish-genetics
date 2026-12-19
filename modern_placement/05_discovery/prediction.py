"""Evaluate partners on chromosomes absent from their discovery scores."""
from collections import Counter, defaultdict
import numpy as np
from records import save

TYPES = ("start", "opposite")
FIELDS = ("seed", "chrom", "start", "opposite", "partner", "source_site", "partner_site",
          "target", "peers", "eligible", "n", "peer", "observed", "gain", "ntv",
          "peer_tv", "observed_tv", "gain_tv", "usable")


def exposures(reg, meta, full, masked, scored):
    by_start = defaultdict(Counter)
    support = {(r["start"], r["other"], r["panel"]): r["support"] for r in scored}
    for i, r in enumerate(meta):
        a, b = reg.pairs[i]
        cnt = by_start[a]
        cnt["pairs"] += 1
        cnt["tied"] += int(r["years"] == 0)
        cnt["additional"] += int(r["scope"] == "additional")
        for label, s in [("full", full), ("held", masked)]:
            if not s["ok"][i]:
                continue
            cnt[label+"_tested"] += 1
            cnt[label+"_additional"] += int(r["scope"] == "additional")
            cnt[label+"_positive"] += int(s["all_z"][i] >= 4.43)
            cnt[label+"_negative"] += int(s["all_z"][i] <= -4.43)
            cnt[label+"_annotated"] += r["annotated"]
            cnt[label+"_cross"] += int(r["geo"] == "cross")
            key = a, b, label
            if key in support:
                cnt[label+"_fit"] += 1
                cnt[label+"_"+support[key]] += 1
    cats = ["pairs", "tied", "additional"] + [
        m+"_"+v for m in ("full", "held") for v in
        ("tested", "additional", "cross", "annotated", "positive", "negative", "fit", "segment", "score")]
    rows = []
    for a in sorted(reg.starts):
        r = reg.people[a]
        row = dict(start=a, site=r["site"], date=r["full_date"], assay=r["assay"],
                   chromosomes=",".join(map(str, sorted(reg.chroms[a]))))
        row.update({k: by_start[a][k] for k in cats})
        rows.append(row)
    return rows


def targets(reg, scored):
    found = defaultdict(list)
    for r in scored:
        if r["panel"] == "held" and r["support"] == "segment" and r["flags"] == "none":
            a, b = r["start"], r["other"]
            found[a].append(b)
            if b in reg.starts and reg.gap(a, b) == 0:
                found[b].append(a)
    for r in reg.paths:
        for x, y in (("recent", "earlier"), ("earlier", "recent")):
            a, b = r[x], r[y]
            for k in sorted(found[a]):
                if k != b:
                    yield r, a, b, k


def stratum(r):
    return tuple(r[k] for k in ("country", "site", "period", "assay", "coverage"))


def contrast(x, y, peers, tv):
    n = (peers != 3).sum(0)
    use = (x != 3) & (y != 3) & (n >= 5)
    q = np.where(peers == 3, 0, peers).sum(0) / np.maximum(1, 2*n)
    x, y = x*.5, y*.5
    baseline = x + q - 2*x*q
    observed = x + y - 2*x*y
    row = {"eligible": int(((x < 1.5) & (y < 1.5)).sum())}
    for label, idx in [("", use), ("_tv", use & tv)]:
        row["ntv" if label else "n"] = int(idx.sum())
        for name, v in (("peer", baseline), ("observed", observed), ("gain", baseline-observed)):
            row[name+label] = round(float(v[idx].mean()), 10) if idx.any() else "NA"
    return row


def predict(reg, panel, scored):
    groups = defaultdict(set)
    for k, r in reg.people.items():
        groups[stratum(r)].add(k)
    rows = []
    for r, a, b, k in targets(reg, scored):
        c = int(r["chrom"])
        peers = sorted(groups[stratum(reg.people[k])] - {a, b, k})
        ix = np.flatnonzero(panel.ch == c)
        bp = panel.bp[ix]
        outside = np.ones(len(ix), bool)
        for lo, hi in reg.bounds[c]:
            outside &= (bp < lo) | (bp > hi)
        inside = (bp >= int(r["start_bp"])) & (bp <= int(r["end_bp"]))
        anchor = panel.g[reg.index[a], ix]
        for key, target, which, floor, tvfloor in (
                ("start", a, outside, 100, 20),
                ("opposite", b, inside & (anchor == 3), 20, 5)):
            pos = ix[which]
            x, y = panel.g[reg.index[target], pos], panel.g[reg.index[k], pos]
            refs = panel.g[np.ix_([reg.index[p] for p in peers], pos)]
            values = contrast(x, y, refs, panel.tv[pos])
            rows.append(dict(seed=r["seed"], chrom=c, start=a, opposite=b, partner=k,
                             source_site=reg.people[a]["site"], partner_site=reg.people[k]["site"],
                             target=key, peers=len(peers), **values,
                             usable=int(values["n"] >= floor and values["ntv"] >= tvfloor)))
    return rows


def summarize(rows):
    out = []
    for target in TYPES:
        eligible = [r for r in rows if r["target"] == target and int(r["usable"])]
        sites = sorted({r["partner_site"] for r in eligible})
        for omit in [None] + sites:
            selected = [r for r in eligible if r["partner_site"] != omit]
            by = defaultdict(list)
            for r in selected:
                by[r["seed"], r["start"], r["opposite"]].append(r)
            def estimate(k):
                if not by:
                    return "NA"
                means = [np.mean([float(r[k]) for r in group]) for group in by.values()]
                return round(float(np.mean(means)), 9)
            out.append(dict(target=target, omit_partner_site=omit or "none",
                            partners=len({r["partner"] for r in selected}), observations=len(selected),
                            directions=len(by), starts=len({k[1] for k in by}),
                            intervals=len({r["seed"] for r in selected}),
                            sites=len({r["partner_site"] for r in selected}),
                            peer=estimate("peer"), partner=estimate("observed"),
                            gain=estimate("gain"), gain_tv=estimate("gain_tv")))
    return out


def evaluate(reg, panel, meta, full, masked, scored, out):
    save(out, "exposure", exposures(reg, meta, full, masked, scored))
    names = sorted({k for r in scored for k in (r["start"], r["other"])} | reg.starts)
    save(out, "people", [reg.people[k] for k in names])
    paths = [r for r in scored if r["original"]]
    save(out, "original", paths)
    cols = ["start", "other", "panel", "support", "annotated", "scope", "geo", "km", "years",
            "flags", "all_z", "tv_z", "llr_all", "llr_tv", "ibd_cm_all", "ibd_cm_tv",
            "raw_in_out_ratio_all", "raw_in_out_ratio_tv"]
    save(out, "candidates", [{k: r[k] for k in cols} for r in scored if r["support"] != "none"], cols)
    rows = predict(reg, panel, scored)
    save(out, "prediction", rows, FIELDS)
    summary = summarize(rows)
    save(out, "transfer", summary)
    print([r for r in summary if r["omit_partner_site"] == "none"], flush=True)
