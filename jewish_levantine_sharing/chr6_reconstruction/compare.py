"""Test fixed modern copy choices, their controls and the historical raw calls."""
from itertools import product

import numpy as np

from panel import CASES, OUT, WORK, SEEDS, REPS, TESTS, read, save, digest
from score import modern as reconstruct
from genetic_kinship.phase_review import (
    PhasedDiploid, SingleAllele, UnphasedDiploid, review_phase, study40_replay_config,
)


def load_runs(ch):
    ledger = {(int(r["side"]), int(r["seed"])): r for r in read(OUT/"phasing.tsv")
              if int(r["chrom"]) == ch}
    runs = []
    for seeds in zip(*SEEDS):
        pair = []
        for side, seed in enumerate(seeds):
            path = WORK/f"run_{ch}_{side}_{seed}.npy"
            assert digest(path) == ledger[side, seed]["calls_sha256"]
            pair.append(np.load(path))
        runs.append(pair)
    return runs


def fixed(d, runs, ch, groups):
    """Count differences in each orientation. Never select by historical agreement."""
    called = d["valid"] & (d["modern"] < 3).all(0)
    train = called & d["discovery"]
    test = called & ~d["on2m"]
    tv = test & d["trans"]
    assert not (train & test).any() and tv.sum() > 0
    rows, choices, passed = [], [], []
    people = np.arange(REPS+1)
    for trial, (x, y) in enumerate(runs, 1):
        differences = np.stack([x[:, i] != y[:, j] for i, j in product((0, 1), repeat=2)], axis=1)
        scores = (differences & train).sum(2)
        best = scores.argmin(1)
        unique = (scores == scores.min(1)[:, None]).sum(1) == 1
        choices.append(unique)
        ok = unique.copy()
        for subset, mask in (("original", train), ("other", test), ("other_tv", tv)):
            n = int(mask.sum())
            counts = (differences & mask).sum(2)
            selected, swap_x, swap_y = (counts[people, best ^ flip] for flip in (0, 2, 1))
            if subset != "original":
                ok &= (selected < swap_x) & (selected < swap_y)
            if subset == "other":
                ok &= selected*20 <= n
            if groups == "shared":
                rows.append(dict(chrom=ch, run=trial, sites=subset, markers=n,
                                 unique=int(unique[0]), choice=format(best[0], "02b"),
                                 selected=selected[0], swap_left=swap_x[0], swap_right=swap_y[0],
                                 swap_both=counts[0, best[0] ^ 3]))
        passed.append(ok)
    return rows, np.all(choices, axis=0), np.all(passed, axis=0)


def predictions(ch, d, runs):
    # The project implementation uses the shared training mask for each
    # synthetic pair, whose missing sites exactly match the actual pair.
    model = reconstruct(d, runs)
    rows, unique, passed = fixed(d, runs, ch, "shared")
    rotated = [[x, np.concatenate([y[:1], np.roll(y[1:], 1, axis=0)])] for x, y in runs]
    _, _, null = fixed(d, rotated, ch, "rotated")
    truth = d["truth"][:, 0]
    inferred = model["inferred"] & unique[:, None]
    proposal = np.where(inferred, model["proposal"], -1)
    assert (model["ambiguous"] | ~inferred).all()
    assert not ((model["forced"] | model["conflict"]) & inferred).any()
    assert (model["proposal"][1:][model["forced"][1:]] == truth[model["forced"][1:]]).all()
    controls = []
    for label, subset in (("all", d["valid"]), ("original", d["discovery"]),
                          ("other", ~d["on2m"]), ("other_tv", ~d["on2m"] & d["trans"])):
        offered = inferred[1:] & subset
        controls.append(dict(chrom=ch, sites=label, shared_pairs=REPS, shared_pass=passed[1:].sum(),
                             rotated_pairs=REPS, rotated_pass=null[1:].sum(), actual_pass=int(passed[0]),
                             actual_double_het=(model["ambiguous"][0] & subset).sum(),
                             actual_proposed=(inferred[0] & subset).sum(),
                             simulated_double_het=(model["ambiguous"][1:] & subset).sum(),
                             simulated_proposed=offered.sum(),
                             simulated_correct=(offered & (truth == proposal[1:])).sum()))
    return rows, controls, proposal[0]


def phase_review(ch, d, runs):
    """Use only a single observed ancient allele, never an imputed copy, in each review."""
    code, left, right = CASES[ch]
    r = TESTS[code]
    names = [f"B{left:04}", f"B{right:04}"]
    _, ix, j = np.intersect1d(d["bp"], d["hbp"], return_indices=True)
    cm = d["hcm"]
    interval = (ch, float(cm[d["b"]].min()), float(cm[d["b"]].max()))
    config = study40_replay_config("PDS", mode="challenge", run_sensitivity=False)
    for k, person in enumerate([r["first"], r["second"]]):
        raw = d["raw"][k, j]
        use = (d["modern"][:, ix] < 3).all(0) & np.isin(raw, [0, 2])
        i = ix[use]
        freq = d["counts"][i]
        for trial, pair in enumerate(runs, 1):
            for s in (0, 1):
                data = dict(people=[names[s], names[1-s], person], marker_stage="unspaced",
                            chrom=np.full(len(i), ch), bp=d["bp"][i], cm=cm[j[use]], tv=d["trans"][i],
                            ones=freq[:, 0], zeros=freq[:, 1],
                            observations=[PhasedDiploid(pair[s][0][:, i].T),
                                          UnphasedDiploid(d["modern"][1-s, i]), SingleAllele(raw[use]//2)])
                res = review_phase(data, "PDS", interval, config=config)
                sp, st = res.sumprod_pooled, res.sumprod_tv
                yield dict(chrom=ch, run=trial, focal=names[s], raw=person, joint=len(i),
                           joint_tv=int(data["tv"].sum()), eligible=int(res.coverage.eligible),
                           event=res.event_label, flags=",".join(res.flags) or "-",
                           pooled=sp.map_class if sp else "-", tv=st.map_class if st else "-",
                           p_cont=round(sp.post["continuous"], 6) if sp else "-",
                           tv_cont=round(st.post["continuous"], 6) if st else "-")


if __name__ == "__main__":
    rows, controls, reviews = [], [], []
    for ch in CASES:
        d = dict(np.load(WORK/f"chr{ch}.npz"))
        runs = load_runs(ch)
        results, cal, pred = predictions(ch, d, runs)
        print(cal[0])
        rows.extend(results)
        controls.extend(cal)
        reviews.extend(phase_review(ch, d, runs))
    save(OUT/"orientations.tsv", rows)
    save(OUT/"controls.tsv", controls)
    save(OUT/"phase_review.tsv", reviews)
