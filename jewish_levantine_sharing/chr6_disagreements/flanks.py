"""Fixed-marker checks of the flanks and the extent of identical diploid calls."""
import subprocess
from itertools import product

from locus import (CORE, SIX, START, END, OUT, PANEL, WORK, load_runs, np, old, h5py, bcf, read,
                   save, FOCAL, OTHER, verify_prior)
from observations import bases


def historical(d):
    """Extend the original polarity and probability checks onto the two 1 Mb flanks."""
    bp, ab = d["bp"], d["ab"]
    result = np.full_like(d["modern"], 3)
    for k, (folder, name) in enumerate([(old.S52_H5_DIR, FOCAL), (old.H5_35_DIR, OTHER)]):
        with h5py.File(folder/"ch6.h5") as h:
            pos = h["variants/POS"][:]
            person = h["samples"][:].astype(str).tolist().index(name)
            _, i, j = np.intersect1d(bp, pos, return_indices=True)
            assert (ab[i] == np.char.add(bases(h, "ALT")[j], bases(h, "REF")[j])).all()
            g = h["calldata/GT"][:, person][j]
            gp = h["calldata/GP"][:, person][j]
            good = (gp.max(1) >= .99) & np.isin(g, [0, 1]).all(1)
            assert (gp.argmax(1)[good] == g.sum(1)[good]).all()
            result[k, i[good]] = g[good].sum(1)
    _, i, j = np.intersect1d(bp, d["hbp"], return_indices=True)
    assert (result[:, i] == d["hist"][:2, j]).all()
    return result


def reference_copies(d, selected):
    pos = d["bp"][selected]
    path = WORK/"extension_sites.tsv"
    path.write_text("".join(f"6\t{p}\n" for p in pos))
    cmd = [old.BCFTOOLS, "query", "-R", path, "-f", "%POS\t%ALT\t%REF[\t%GT]\n", bcf(6)]
    matrix = np.zeros((len(d["bp"]), 5008), dtype="i1")
    found = []
    for line in subprocess.check_output(cmd).splitlines():
        p, a, r, calls = line.split(b"\t", 3)
        i = np.searchsorted(d["bp"], int(p))
        assert (a+r).decode() == d["ab"][i]
        data = np.frombuffer(calls+b"\t", "u1").reshape(2504, 4)
        assert (data[:, 1] == 124).all()
        matrix[i] = data[:, [0, 2]].reshape(-1)-48
        found.append(int(p))
    assert np.array_equal(found, pos) and np.isin(matrix, [0, 1]).all()
    return matrix


def main():
    verify_prior()
    d = dict(np.load(PANEL))
    runs = load_runs(6)
    h, bp, m = historical(d), d["bp"], d["modern"]
    typed = (m < 3).all(0)
    differs = typed & (m[0] != m[1])
    before = bp[differs & (bp < START)].max()
    after = bp[differs & (bp > END)].min()
    block = (bp > before) & (bp < after)
    assert not (differs & block).any()
    single = typed & ((m == 1).sum(0) == 1)
    left = np.flatnonzero(single & (bp < START))[::-1][:10]
    right = np.flatnonzero(single & (bp > END))[:10]
    assert len(left) == len(right) == 10
    six = np.flatnonzero(np.isin(bp, SIX))
    z = reference_copies(d, np.unique(np.r_[six, left, right, np.flatnonzero(typed & block)]))
    rows, flanks, detail = [], [], []
    for run, (x, y) in enumerate(runs, 1):
        choice, = [r for r in read(OUT/"copy_counts.tsv") if int(r["run"]) == run and
                   r["choice"] == "selected" and r["part"] == "prefix"]
        i, j = map(int, choice["copies"])
        shared, other_x, other_y = x[0, i], x[0, 1-i], y[0, 1-j]
        assert np.array_equal(shared[six], y[0, j][six])
        assert np.array_equal(other_x[six], other_y[six])
        for part, sel in [("identical", block), ("left_flank", bp < CORE[0]), ("right_flank", bp > CORE[1])]:
            use = sel & typed
            for u, v in product((0, 1), repeat=2):
                label = ("selected", "right_swap", "left_swap", "both_swap")[u*2+v]
                a, b = x[0, u ^ i], y[0, v ^ j]
                wrong = use & (a != b)
                good = use & ~wrong
                supported = (h < 3) & good
                bad = supported & (h != 1) & (h != 2*a)
                joint = use & (h < 3).all(0)
                if part == "identical" and label in ("selected", "both_swap"):
                    for q in np.flatnonzero(use):
                        detail.append(dict(run=run, choice=label, bp=bp[q], cm=round(float(d["cm"][q]), 6),
                                           inside=int(d["valid"][q]), double_het=int((m[:, q] == 1).all()),
                                           modern_bad=int(wrong[q]), r_test=int(supported[0, q]),
                                           r_bad=int(bad[0, q]), t_test=int(supported[1, q]), t_bad=int(bad[1, q])))
                flanks.append(dict(run=run, part=part, choice=label, first=bp[use].min(), last=bp[use].max(),
                                   prev_difference=before, next_difference=after, missing=(sel & ~typed).sum(),
                                   typed=use.sum(), double_het=(use & (m == 1).all(0)).sum(),
                                   modern_bad=wrong.sum(), r_sites=supported[0].sum(), r_bad=bad[0].sum(),
                                   t_sites=supported[1].sum(), t_bad=bad[1].sum(), joint=joint.sum(),
                                   joint_bad=(joint & (wrong | bad.any(0))).sum()))
        for name, pattern in (("modern", shared), ("historical", other_x)):
            matching = (z[six] == pattern[six, None]).all(0)
            all_calls = typed & block
            exact = matching & (z[all_calls] == pattern[all_calls, None]).all(0)
            for side, sites in (("left", left), ("right", right)):
                for k in (1, 3, 5, 10):
                    ids = sites[:k]
                    assert np.array_equal(shared[ids], y[0, j][ids])
                    r = dict(run=run, pattern=name, side=side, n=k, first=bp[ids].min(),
                             last=bp[ids].max(), copies=matching.sum(), whole_block=exact.sum())
                    for key, arr in (("selected", shared), ("other_418", other_x), ("other_462", other_y)):
                        agrees = (z[ids] == arr[ids, None]).all(0)
                        r[key] = (agrees & matching).sum()
                        r[key+"_whole"] = (agrees & exact).sum()
                    rows.append(r)
    save(OUT/"flanks.tsv", flanks)
    save(OUT/"extension.tsv", rows)
    save(OUT/"identical.tsv", detail)


if __name__ == "__main__":
    main()
