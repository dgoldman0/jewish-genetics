"""Run the medieval study's unphased model on the same sites for every pair."""

import ast
import hashlib
import itertools
from collections import defaultdict

import h5py
import numpy as np
from numba import njit

from common import FOCAL, MED, MJ, OUT, PC, SW, WORK, read, record, windows, write

PINNED = {
    "stage3a_pedigree_and_tract_validation.py": "a4c77740d99b49043b482597ca43bd66ee8e1f584aafc15e2e1456a8cfea71e2",
    "stage3c_chr10_trio_haplotype_audit.py": "450d0a3853afe88d45478fcd2f14577f38ab66af4828e3418d525c9af9a7d362",
    "stage4g_sepharad_genomewide_ibd.py": "f70e542a7fb59e06d22a62b99595d6894ea928dbca96210539bb929fae7b9edd",
}


def functions(source, names):
    """Load just the upstream numerical functions, without module-level writes."""
    text = source.read_text()
    tree = ast.parse(text)
    tree.body = [
        node for node in tree.body if isinstance(node, ast.FunctionDef) and node.name in names
    ]
    body = "\n".join(ast.get_source_segment(text, node) for node in tree.body)
    if hashlib.sha256(body.encode()).hexdigest() != PINNED[source.name]:
        raise ValueError(f"Numerical source changed in {source.name}")
    scope = dict(np=np, itertools=itertools)
    exec(compile(tree, source.name, "exec"), scope)
    return [scope[k] for k in names]


def thin(cm, mask, delta=0.05):
    selected, last = [], -np.inf
    for i in np.flatnonzero(mask):
        if cm[i] - last >= delta:
            selected.append(i)
            last = cm[i]
    return np.array(selected, dtype=int)


@njit
def smooth(emission, cm):
    # Same transition kernel as stage3a, evaluated in scaled probability space.
    prior = np.array([0.75, 0.24, 0.01])
    n = len(cm)
    f = np.empty_like(emission)
    a = prior.copy()
    stay = np.exp(-3 * np.maximum(np.diff(cm) / 100.0, 1e-7))
    for i in range(n):
        norm = 0.0
        for j in range(3):
            if i:
                a[j] = a[j] * stay[i - 1] + (1 - stay[i - 1]) * prior[j]
            a[j] *= emission[i, j]
            norm += a[j]
        for j in range(3):
            a[j] /= norm
            f[i, j] = a[j]
    b = np.ones(3)
    for i in range(n - 1, -1, -1):
        norm = 0.0
        m = 0.0
        for j in range(3):
            f[i, j] *= b[j]
            norm += f[i, j]
            b[j] *= emission[i, j]
            m += prior[j] * b[j]
        for j in range(3):
            f[i, j] /= norm
            if i:
                b[j] = stay[i - 1] * b[j] / m + (1 - stay[i - 1])
    return f


def load(ch, people):
    with h5py.File(FOCAL / "ancibd_h5" / f"ch{ch}.h5") as a, h5py.File(MJ / f"ch{ch}.h5") as b:
        p, ai, bi = np.intersect1d(a["variants/POS"][:], b["variants/POS"][:], return_indices=True)
        assert len(p) > 10000 and len(np.unique(b["variants/POS"][:])) == len(b["variants/POS"])
        vs = {}
        for k in ("REF", "ALT"):
            vs[k.lower()] = b["variants/" + k][:][bi].astype("U")
            assert np.array_equal(vs[k.lower()], a["variants/" + k][:][ai].astype("U"))
        vs["af"] = b["variants/AF_ALL"][:][bi].astype(float)
        vs["cm"] = b["variants/MAP"][:][bi] * 100.0
        vs["bp"] = p
        vs["tv"] = np.isin(
            np.char.add(vs["ref"], vs["alt"]), ["AC", "CA", "GT", "TG", "AT", "TA", "GC", "CG"]
        )
        assert np.all(np.diff(vs["cm"]) >= 0)
        sa, sb = [list(f["samples"][:].astype("U")) for f in (a, b)]
        ma = sa.index(people[0]["imputed"])
        mb = [sb.index(r["imputed"]) for r in people[1:]]
        for k in ("GP", "GT"):
            key = "calldata/" + k
            vs[k.lower()] = np.concatenate(
                [a[key][:][ai, ma : ma + 1], b[key][:][bi][:, mb]], axis=1
            )
        assert np.all(np.isfinite(vs["gp"]))
        vs["af"] = np.where(
            np.isfinite(vs["af"]),
            vs["af"],
            (vs["gp"][:, 1:, 1] / 2 + vs["gp"][:, 1:, 2]).mean(axis=1),
        )
        return vs


def observed(people):
    """Decode just the 35 study rows, retaining allele order."""
    source = SW / "bundle_full_mj"
    with np.load(source / "panel.npz") as z:
        names = list(z["genetic_id"].astype("U"))
        idx = [names.index(r["observed"]) for r in people]
        packed = z["packed_mat"][idx]
    marker = np.loadtxt(source / "markers.snp", dtype="U16", usecols=(1, 3, 4, 5))
    assert len(marker) == 704968
    g = (
        ((packed[:, :, None] >> np.array([6, 4, 2, 0], np.uint8)) & 3)
        .reshape(35, -1)[:, : len(marker)]
        .T
    )
    assert not (g == 1).any()
    assert np.all((g < 3).sum(0) == [int(p["observed_sites"]) for p in people])
    return marker[:, 0].astype(int), marker[:, 1].astype(int), marker[:, 2:], g


def main():
    people = read(OUT / "people.tsv")
    names = [r["person"] for r in people]
    src = MED / "stage3a_pedigree_and_tract_validation.py"
    cotterman, forward = functions(src, ["cotterman_loglik", "forward_backward"])
    files = [record(src, "medieval/" + src.name)]
    pairs = list(itertools.combinations(range(len(names)), 2))
    totals = defaultdict(list)
    loci, meta, tracts = [], [], []
    oc, op, oa, obs = observed(people)
    for ch in range(1, 23):
        for source, label in [(FOCAL / "ancibd_h5", "followup"), (MJ, "medieval")]:
            files.append(record(source / f"ch{ch}.h5", f"{label}/ch{ch}.h5"))
        d = load(ch, people)
        pos, cm, af = d["bp"], d["cm"], d["af"]
        keep = thin(cm, (af >= 0.05) & (af <= 0.95))
        info = dict(ch=ch, aligned=len(pos), thinned=len(keep), start=pos[0], end=pos[-1])
        gps = d["gp"][keep].astype(float)
        for i, j in pairs:
            ll = cotterman(gps[:, i], gps[:, j], af[keep], eps=0.005)
            post = smooth(np.exp(ll), cm[keep])
            if (i, j) == (0, 1):
                exact = forward(ll, np.diff(cm[keep]) / 100.0, rate_out=3.0)
                info["max_error"] = float(abs(post - exact).max())
                assert info["max_error"] < 1e-10
            on = post[:, 1:].sum(1) >= 0.5
            for l, r in np.flatnonzero(np.diff(np.r_[False, on, False])).reshape(-1, 2):
                u, v = keep[l], keep[r - 1]
                span = cm[v] - cm[u]
                if span >= 8:
                    totals[i, j].append((ch, span))
                    tracts.append(
                        dict(
                            a=names[i],
                            b=names[j],
                            ch=ch,
                            start=pos[u],
                            end=pos[v],
                            cm=round(span, 4),
                            sites=r - l,
                        )
                    )
        meta.append(info)
        print(info, flush=True)
        ix = np.flatnonzero(oc == ch)
        shared, h, k = np.intersect1d(pos, op[ix], return_indices=True)
        s = ix[k]
        same = (oa[s, 0] == d["ref"][h]) & (oa[s, 1] == d["alt"][h])
        flip = (oa[s, 1] == d["ref"][h]) & (oa[s, 0] == d["alt"][h])
        ok = same | flip
        info["allele_mismatches_excluded"] = int((~ok).sum())
        info["aligned_observed"] = int(ok.sum())
        h, s, same = h[ok], s[ok], same[ok]
        raw = np.full((len(pos), len(people)), 3, np.uint8)
        raw[h] = np.where((obs[s] < 3) & same[:, None], 2 - obs[s], obs[s])
        d["raw"] = raw
        for key, who, (c, lo, hi) in windows():
            if c != ch:
                continue
            idx = (pos >= lo) & (pos <= hi)
            np.savez(WORK / (key + ".npz"), **{k: v[idx] for k, v in d.items()})
            loci.append(
                dict(
                    locus=key,
                    people=",".join(who),
                    ch=ch,
                    start=lo,
                    end=hi,
                    sites=idx.sum(),
                    tv=d["tv"][idx].sum(),
                    cm=round(np.ptp(cm[idx]), 4),
                )
            )
    summary = []
    for i, j in pairs:
        rows = totals[i, j]
        spans = [v for c, v in rows]
        summary.append(
            dict(
                a=names[i],
                b=names[j],
                pc=int((names[i], names[j]) in PC or (names[j], names[i]) in PC),
                n=len(rows),
                total=round(sum(spans), 3),
                longest=round(max(spans, default=0), 3),
                chromosomes=len(set(c for c, v in rows)),
                outside22=round(sum(v for c, v in rows if c != 22), 3),
            )
        )
    write(OUT / "diploid_pairs.tsv", summary)
    write(OUT / "diploid_segments.tsv", tracts)
    write(OUT / "windows.tsv", loci)
    write(OUT / "markers.tsv", meta)
    write(WORK / "diploid_inputs.tsv", files)


if __name__ == "__main__":
    main()
