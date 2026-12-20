"""Select modern starts before examining any historical calls in this comparison."""
import argparse
from collections import Counter, defaultdict
from itertools import combinations
from pathlib import Path

import numpy as np

from prepare import HESI, HERE, OLD, OUT, WORK, check, read, save, sha
from run import inputs, marker_map
import modern as scan
import historical_screen as hist
from arrays import calls, freq, match

DEST = OUT/"diaspora"
EAST = {"Middle_East_J", "Caucasus_CA_Syria_Jew", "Turkey", "Bulgaria"}


def array(paths, tables):
    # Only coordinates, allele types and the map are read from the historical archive here.
    with np.load(paths["matrix"]) as z:
        ch, bp, tv, cm = [z[k] for k in ("chrom", "bp37", "is_tv", "cm")]
    bases = marker_map(paths["snp"], ch, bp, tv, cm, WORK/"grid.snp")
    all_rows = len(paths["fam"].read_text().splitlines())
    labels = tables["labels"]
    keep = np.setdiff1d(np.arange(all_rows), [int(r["row"]) for r in tables["people"]])
    check(len(keep) == len(labels) == 1449, "Reference grid")
    rows = []
    for r in tables["people"]:
        if r["panel"] == "Levant" or r["category"].startswith("Jewish_"):
            group = ("eastern" if r["panel"] in EAST else
                     "regional" if r["panel"] == "Levant" else "other_jewish")
            rows.append((group, r["panel"], r["fine"], int(r["row"])))
    for k, r in enumerate(labels):
        if r["population"] in ("Bedouin", "Palestinian"):
            rows.append(("regional", r["population"], r["population"], int(keep[k])))
    check(Counter(r[0] for r in rows) == {"eastern": 78, "other_jewish": 70, "regional": 157}
          and len(set(r[3] for r in rows)) == 305, "Comparison groups")
    loc, index, flip = match(paths["bim"], ch.astype("i8")*10**9 + bp, bases)
    p = freq(calls(paths["bed"], all_rows, index, flip, keep))
    use = ((p >= .1) & (p <= .9) &
           ~(((ch[loc] == 6) & (bp[loc] >= 25000000) & (bp[loc] <= 35000000)) |
             ((ch[loc] == 8) & (bp[loc] >= 7000000) & (bp[loc] <= 13000000))))
    loc = loc[use]
    g = calls(paths["bed"], all_rows, index[use], flip[use], np.array([r[3] for r in rows]))
    check(len(loc) == 125222 and tv[loc].sum() == 21895, "Changed marker set")
    return rows, loc, g, p[use], tv, cm


def select(paths, tables):
    check(not (DEST/"lock.tsv").exists(), "Use a fresh directory")
    rows, loc, g, p, tv, cm = array(paths, tables)
    lib = scan.kernel()
    n = len(rows)
    kin = np.zeros((n, n), "f4")
    bits = scan.pack(g, [0, 1, 2])
    lib.kin(n, n, 0, bits.shape[-1], bits, kin)
    rng = np.random.default_rng(1348)
    perm = np.tile(np.arange(n, dtype="i4"), (4, 1))
    for fine in sorted({r[2] for r in rows}):
        ix = [i for i, r in enumerate(rows) if r[2] == fine]
        perm[1:, ix] = [rng.permutation(ix) for _ in range(3)]
    summary = {}
    bundle = loc, g, scan.likelihood(p), tv[loc].astype("u1"), kin, perm, summary
    windows, found, audit = scan.collect(lib, "AA", bundle, False, rng)
    check(audit["adequate"] and len(windows) == 807, "Modern injection gate")
    group = lambda i, j: "+".join(sorted([rows[i][0], rows[j][0]]))
    code = lambda i: f"A{i:04}"
    save(DEST/"panel.tsv", [dict(id=code(i), group=r[0], panel=r[1], population=r[2])
                            for i, r in enumerate(rows)])
    eligible = Counter()
    excluded = Counter()
    for i, j in combinations(range(n), 2):
        (eligible if kin[i, j] < .0884 else excluded)[group(i, j)] += 1
    info = {r["window"]: r for r in read(HERE/OLD/"outputs/windows.tsv")}
    seen, starts = defaultdict(list), []
    for i, j, key, a, b, _ in sorted(found, key=lambda r: (-min(r[3], r[4]), r[2], r[0], r[1])):
        x = info[key]
        previous = seen[i, j, x["chrom"]]
        if any(abs(int(x["start_cm"])-k) < 12 for k in previous):
            continue
        previous.append(int(x["start_cm"]))
        starts.append(dict(seed=f"E{len(starts)+1:05}", grid="AA", window=key, group=group(i, j),
                           a=code(i), b=code(j), left_lr=a, right_lr=b, chrom=x["chrom"],
                           start_cm=x["start_cm"], end_cm=x["end_cm"], start_bp=x["start_bp"],
                           end_bp=x["end_bp"]))
    save(DEST/"selection.tsv", [dict(group=k, eligible=eligible[k], excluded=excluded[k],
                                     starts=sum(s["group"] == k for s in starts)) for k in sorted(eligible)])
    save(DEST/"starts.tsv", starts)
    save(DEST/"injection.tsv", [dict(**audit, **summary)])
    save(DEST/"inputs.tsv", read(HERE/"inputs.tsv")+read(HERE/"extra.tsv"))
    save(DEST/"lock.tsv", [dict(file=name+".tsv", sha256=sha(DEST/(name+".tsv")))
                           for name in ("inputs", "panel", "injection", "selection", "starts")])
    print(len(starts), "starts fixed", sha(DEST/"lock.tsv"))
    np.savez(WORK/"modern.npz", loc=loc, g=g, p=p, tv=tv, cm=cm)


def assess(v):
    ok, hit = hist.assess(v)
    return ok.all(1), hit.all(1)


def test(paths, tables, lock):
    check(sha(DEST/"lock.tsv") == lock, "Selection lock")
    for r in read(DEST/"lock.tsv"):
        check(sha(DEST/r["file"]) == r["sha256"], r["file"])
    starts = read(DEST/"starts.tsv")
    rows, loc, g, p, tv, cm = array(paths, tables)
    with np.load(WORK/"modern.npz") as z:
        for k, value in zip(("loc","g","p","tv","cm"), (loc,g,p,tv,cm), strict=True):
            check(np.array_equal(z[k], value), k)
    with np.load(paths["matrix"]) as z:
        check(list(z["genetic_id"]) == [r["genetic_id"] for r in tables["roster"]], "Matrix")
        packed = z["packed_mat"]
    prior = read(HERE/OLD/"outputs/quality.tsv")
    ref = np.array([int(r["idx"]) for r in prior if r["exclude"] == "none" and r["role"] == "BG_HISTORICAL"])
    recipients = [r for r in read(HERE/"people.tsv") if r["exclude"] == "none" and "_d." not in r["id"]]
    check(len(recipients) == 94, "Historical roster")
    idx = np.array([int(r["idx"]) for r in recipients])
    q = np.full(len(tv), np.nan)
    for k in range(0, len(loc), 1024):
        part = loc[k:k+1024]
        q[part] = freq(hist.raw(packed, ref, part))
    split = np.zeros(len(tv), bool)
    split[loc] = np.random.default_rng(1348).random(len(loc)) < .5
    rng = np.random.default_rng(1800)
    grids, windows = {"AA": (loc, g, p)}, hist.groups()
    groups = defaultdict(list)
    for i, r in enumerate(recipients):
        groups["Tell el-Hesi" if r["id"] in HESI else "other_east" if r["area"] == "east"
               else "medieval_jewish"].append(i)
    totals, hits = defaultdict(Counter), []
    for s in starts:
        pos, mid, a, f = hist.template(s, grids, windows, q)
        y = hist.fraction(hist.raw(packed, idx, pos))
        virtual = np.where((rng.random(y.shape) < .5) & np.isfinite(y), a, y)
        values = np.vstack([y, virtual])
        results = []
        for mask in (np.ones(len(pos), bool), split[pos], ~split[pos]):
            ix = pos[mask]
            v = hist.both(a[mask], values[:, mask], f[mask], q[ix], tv[ix], int(mask[:mid].sum()))
            results.append((v, *assess(v)))
        full, ok, passed = results[0]
        split_ok = results[1][1] & results[2][1]
        repeat = passed & results[1][2] & results[2][2]
        chosen = np.zeros(len(idx), bool)
        for i in np.flatnonzero(passed[:len(idx)]):
            item = hist.detail(s, recipients[i]["id"], full[i], a, y[i], q[pos], tv[pos], cm[pos], mid)
            chosen[i] = bool(item["priority"] and item["balanced"])
            hits.append(dict(group=s["group"], chrom=s["chrom"], split_adequate=int(split_ok[i]),
                             half_a=int(results[1][2][i]), half_b=int(results[2][2][i]),
                             replicated=int(chosen[i] and repeat[i]), **item))
        for name, members in groups.items():
            ix = np.array(members)
            mock = ix+len(idx)
            totals[s["group"], name].update(dict(trials=len(ix), eligible=int(ok[ix].sum()),
                hits=int(passed[ix].sum()), priority_balanced=int(chosen[ix].sum()),
                split_eligible=int(split_ok[ix].sum()), split_hits=int(repeat[ix].sum()),
                replicated=int((repeat[ix] & chosen[ix]).sum()), injected=int(passed[mock].sum()),
                injected_split=int(repeat[mock].sum())))
    save(DEST/"summary.tsv", [dict(group=k[0], recipients=k[1], **v) for k, v in sorted(totals.items())])
    save(DEST/"hits.tsv", hits, list(hits[0]) if hits else
         ["group","chrom","split_adequate","half_a","half_b","replicated",*hist.HEADER])
    print(len(hits), "initial matches,", sum(r["replicated"] for r in hits), "replicated")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache", type=Path, required=True)
    parser.add_argument("--test", help="SHA-256 of the selection lock. Omit to select modern starts.")
    args = parser.parse_args()
    WORK.mkdir(exist_ok=True)
    for r in read(HERE/"extra.tsv"):
        check(sha(HERE/r["file"]) == r["sha256"], r["file"])
    public, tables = inputs(args.cache)
    if args.test:
        test(public, tables, args.test)
    else:
        select(public, tables)
