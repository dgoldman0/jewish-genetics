"""Reproduce the public modern part of Study 08, including rows beyond its export limit."""
import argparse
import importlib.util
from pathlib import Path

import numpy as np

from common import PREVIOUS, SCRIPT, WINDOWS, digest, earlier, read, require, reserve_mask, write


def load_previous():
    path = PREVIOUS / "run_af_audit.py"
    require(digest(path) == SCRIPT, "Unexpected Study 08 implementation")
    spec = importlib.util.spec_from_file_location("public08", path)
    original = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(original)
    return original


def verify_inputs(aadr, cache):
    pinned = earlier()
    data = {}
    for name, r in pinned.items():
        if name in {"erfurt_norwich_50_aut.npz", "roquetes_11_called.npz"}:
            continue
        p = (cache if name.endswith(".npz") else aadr) / name
        require(p.stat().st_size == int(r["size_bytes"]) and digest(p) == r["sha256"], name)
        data[name.split(".")[-1] if not name.endswith(".npz") else name.split(".")[0]] = p
    require(len(data) == 7, "Unexpected set of public inputs")
    return data


def check_people(original, scores, scores_tv, names, groups):
    expected = read(original / "outputs/window_summary_modern.tsv")
    require(len(expected) == len(names) == 372, "Different modern cohort")
    for i, r in enumerate(expected):
        a, t = scores[i], scores_tv[i]
        row = dict(sample_id=names[i], cohort=groups[i],
                   n_ge10=str((a >= 10).sum()), n_ge15=str((a >= 15).sum()),
                   n_ge20=str((a >= 20).sum()), n_tv_ge5=str((t >= 5).sum()),
                   max_llr_all=f"{a.max():.3f}", max_llr_tv=f"{t.max():.3f}",
                   median_llr_all=f"{np.median(a):.3f}")
        require(row == r, f"Study 08 summary differs at row {i + 1}")


def recover(data, work):
    previous = load_previous()
    with np.load(data["tier1_full"], allow_pickle=False) as z:
        ix = z["ix"].astype(np.int64)
        chrom, bp = z["chrom"], z["bp37"]
        cm, tv = z["cm"].astype(np.float64), z["is_tv"].astype(bool)
        eur = np.clip(z["af_eur"].astype(np.float64), .005, .995)
    with np.load(data["tier2_matched"], allow_pickle=False) as z:
        idx, ld = z["t1_idx"].astype(np.int64), z["ld_mask"].astype(bool)
        gh = z["gh_geno"][:, ld]
    with np.load(data["sim_donors_1kg"], allow_pickle=False) as z:
        controls = z["geno"][:, idx[ld]]
        names = [f"GH_{i:03d}" for i in range(272)] + z["ids"].tolist()
        groups = ["GH_272"] * 272 + ["1KG_" + g for g in z["groups"]]
    require(len(ix) == 1145078 and len(idx) == 232939 and np.all(np.diff(ix) > 0)
            and np.all(np.diff(idx) > 0), "Unexpected ordered grids")
    sel = idx[ld]
    require(gh.shape == (272, 134042) and controls.shape == (100, 134042)
            and tv[sel].sum() == 23474, "Unexpected marker counts")
    n, reference, _ = previous.select_aadr_samples(data["anno"], data["ind"])
    require(len(set(reference)) == len(reference) == 565, "Study 08 frequency panel")
    with data["snp"].open() as f:
        n_markers = sum(1 for _ in f)
    eas, _ = previous.stream_tgeno_subset(data["zst"], n, n_markers, ix, reference, [])
    win, meta = previous.build_windows(chrom[sel], bp[sel], cm[sel], win_cm=6.)
    require(len(meta) == 588, "Study 08 windows")

    def score(geno, mask):
        return previous.compute_diploid_window_llr(geno, eur[sel], eas[sel], win, len(meta), mask)

    modern = np.vstack((gh, controls))
    scores = score(modern, None)
    scores_tv = score(modern, tv[sel])
    check_people(PREVIOUS, scores, scores_tv, names, groups)
    held = idx[~ld]
    selected = []
    for i, w in enumerate(meta):
        a, b = scores[:272, i], scores[272:, i]
        if (a >= 10).sum() < 2 and a.max() < 18:
            continue
        # Reserve only typed positions inside both the physical interval and its genetic bin.
        c, lo, hi = w["chrom"], w["bp_start"], w["bp_end"]
        bin_id = int(cm[sel[win == i][0]] // 6)
        inside = reserve_mask(chrom, bp, cm, held, c, lo, hi, bin_id)
        selected.append(dict(chrom=c, bp_start=lo, bp_end=hi,
                             cm_start=f"{w['cm_start']:.2f}", cm_end=f"{w['cm_end']:.2f}",
                             n_snps=w["n_snps"], gh_n_ge10=int((a >= 10).sum()),
                             gh_n_ge15=int((a >= 15).sum()), gh_max_llr=f"{a.max():.3f}",
                             gh_max_tv=f"{scores_tv[:272, i].max():.3f}",
                             eur1kg_n_ge10=int((b >= 10).sum()), eur1kg_max_llr=f"{b.max():.3f}",
                             window=i, bin_6cm=bin_id, reserve=int(inside.sum()),
                             reserve_tv=int(tv[held[inside]].sum())))
    selected.sort(key=lambda x: (-x["gh_n_ge15"], -x["gh_n_ge10"], -float(x["gh_max_llr"])))
    exported = read(PREVIOUS / "outputs/top_eas_loci_gh272.tsv")
    require(len(exported) == 60 and len(selected) == 78, "Changed Study 08 candidate count")
    for i, expected in enumerate(exported):
        for k in list(selected[i])[:12]:
            require(str(selected[i][k]) == expected[k], f"Study 08 rank {i + 1}, {k}")
    write(work / "windows.tsv", [dict(rank=i, **r) for i, r in enumerate(selected, 1)])
    require(digest(work / "windows.tsv") == WINDOWS, "Unexpected replay beyond rank 60")
    # The carrier mask stays with the study's working data. No calls are exported.
    np.savez_compressed(work / "selection.npz", carriers=scores[:272] >= 10, win=win,
                        study08_windows=np.array([r["window"] for r in selected]), reserve=ix[held])
    print("Matched all 372 summaries and 60 exported ranks. Recovered all 78 modern windows.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for option in ("aadr", "cache", "out"):
        parser.add_argument("--" + option, required=True, type=Path)
    args = parser.parse_args()
    require(__debug__, "The Study 08 decoder requires Python assertions")
    args.out.mkdir(parents=True, exist_ok=False)
    recover(verify_inputs(args.aadr, args.cache), args.out)
