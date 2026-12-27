"""Replay and perturb one frozen GLIMPSE2 chunk for the Tell Masaikh genome."""
from concurrent.futures import ThreadPoolExecutor
import subprocess

import pysam
from locus import (BIN, GL, WORK, OUT, BIO, SIX, SEQ, START, END, CORE, SEEDS, PANEL, M, H,
                   np, chunk, read, save, verify_prior)
from observations import MODES


def jobs():
    return [(mode, seed) for mode in MODES
            for seed in (SEEDS[:1] if mode in ("original", "strict2") else SEEDS)]


def run(job):
    mode, seed = job
    stem = WORK/f"{mode}_{seed}"
    out = stem.with_suffix(".bcf")
    cmd = [GL, "--bam-file", WORK/(mode+".bam"), "--ind-name", "R3359",
           "--reference", BIN, "--output", out, "--threads", "1", "--seed", str(seed)]
    if mode != "original":
        cmd.extend(["--mapq", "30", "--baseq", "30"])
    with stem.with_suffix(".log").open("w") as logfile:
        subprocess.run(cmd, stdout=logfile, stderr=subprocess.STDOUT, check=True)
    subprocess.run([BIO/"bcftools", "index", "-f", out], check=True)
    return out


def compare(d, job, path):
    mode, seed = job
    lo, hi = chunk()
    mask = (d["hbp"] >= max(CORE[0], lo)) & (d["hbp"] <= min(CORE[1], hi))
    ix = {int(p): i for i, p in enumerate(d["hbp"]) if mask[i]}
    old_gt = d["hist"][0, mask]
    gp = np.full((len(d["hbp"]), 3), np.nan)
    gt = np.full(len(d["hbp"]), 3, int)
    with pysam.VariantFile(path) as f:
        for v in f.fetch("6", CORE[0]-1, hi):
            if v.pos not in ix or len(v.alleles) != 2:
                continue
            k = ix[v.pos]
            a = "".join(v.alleles)
            if a not in (d["hab"][k], d["hab"][k][::-1]):
                continue
            assert not np.isfinite(gp[k]).any(), v.pos
            call = v.samples[0]
            x, y = sum(call["GT"]), call["GP"]
            if a == d["hab"][k]:
                x, y = 2-x, y[::-1]
            gp[k], gt[k] = y, x
    good = np.isfinite(gp).all(axis=1)
    hh = np.isin(d["hist"][0], [0, 2]) & mask
    assert good[hh].all()
    new_p = gp.max(1)
    assert not ((new_p >= .99) & (gp.argmax(1) != gt)).any()
    other = hh & ~np.isin(d["hbp"], SIX)
    remaining = np.isin(d["hbp"], [int(t["bp"]) for t in SEQ if t["decides"] == "historical"
                                     and int(t["bp"]) not in SIX]) & mask
    changed = (gt != d["hist"][0])
    kept = (new_p >= .99) & ~changed
    assert good[remaining].all()
    rows = []
    for p, h, m in zip(SIX, H, M):
        i = ix[p]
        pair = d["hab"][i][::-1]
        assert good[i] and pair[old_gt[i]//2] == h and (new_p[i] < .99 or gt[i] == gp[i].argmax())
        ph, q, pm = gp[i, [2*pair.index(h), 1, 2*pair.index(m)]]
        rows.append(dict(mode=mode, seed=seed, bp=p, hist=h, modern=m, dosage_modern=abs(int(gt[i])-int(old_gt[i])),
                         gp_hh=f"{ph:.7f}", gp_hm=f"{q:.7f}", gp_mm=f"{pm:.7f}",
                         gp_has_modern=f"{q+pm:.7f}", original_retained=int(kept[i])))
    qc = dict(mode=mode, seed=seed, focal=len(rows), retained=sum(r["original_retained"] for r in rows),
              with_modern=sum(r["dosage_modern"] > 0 for r in rows),
              control_homo=other.sum(), control_retained=(other & kept).sum(),
              control_changed=(other & changed).sum(), control_high_change=(other & changed & (new_p >= .99)).sum(),
              other_tests=remaining.sum(), other_tests_retained=(remaining & kept).sum(),
              other_tests_changed=(remaining & changed).sum())
    print(mode, seed, qc["retained"], qc["with_modern"], qc["control_retained"], "/", qc["control_homo"])
    return rows, qc, (d["hbp"][mask], gp[mask].astype("f4"), gt[mask].astype("i1"))


def main():
    verify_prior()
    data = dict(np.load(PANEL))
    results, control, arrays = [], [], {}
    with ThreadPoolExecutor(4) as pool:
        for job, path in zip(jobs(), pool.map(run, jobs())):
            rows, qc, (bp, gp, gt) = compare(data, job, path)
            results.extend(rows)
            control.append(qc)
            name = job[0]+"_"+str(job[1])
            arrays[name+"_gt"], arrays[name+"_gp"] = gt, gp
    np.savez_compressed(WORK/"imputed.npz", bp=bp, ref_alt=np.array([s[::-1] for s in
                        data["hab"][np.isin(data["hbp"], bp)]]), **arrays)
    save(OUT/"imputation.tsv", results)
    save(OUT/"imputation_checks.tsv", control)


if __name__ == "__main__":
    main()
