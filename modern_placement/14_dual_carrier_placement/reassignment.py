"""Matched-reassignment comparison of single-hop placement and dual-carrier concordance."""
import argparse
from collections import defaultdict, deque
import csv
from decimal import Decimal
import hashlib
import json
from pathlib import Path
from random import Random
from statistics import mean

HERE = Path(__file__).resolve().parent
DEFAULT_BLOCKS = HERE.parents[1] / "historical_network/11_calibration/outputs/blocks.tsv"
PANEL_SHA256 = "1d1d1467c24e5b0c23fbb3c11ea58d5002daaccfb5bf2b55ecd263216daf9c5a"
BLOCKS_SHA256 = "37d8464b06edffd6f3a2ea2ca3d0898ac0c5ce84458aa1c2e2392ac41d4257bd"
DRAWS = 9999
SEED = 1348
LEVELS = [Decimal(x) for x in ("4", "6", "7", "8", "10", "12")]


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def span_intersect(s1, s2, min_cm: Decimal):
    """Intersect two [chrom, bp1, bp2, cm1, cm2] spans requiring physical overlap and >= min_cm."""
    if s1[0] != s2[0]:
        return None
    bp1, bp2 = max(s1[1], s2[1]), min(s1[2], s2[2])
    cm1, cm2 = max(s1[3], s2[3]), min(s1[4], s2[4])
    if bp2 <= bp1 or (cm2 - cm1) < min_cm:
        return None
    return (s1[0], bp1, bp2, cm1, cm2)


def load_panel(path: Path):
    people, modern, reserved = set(), set(), set()
    entries, links = [], []
    min_cm = Decimal("4")
    with path.open(encoding="utf8") as f:
        for line in f:
            r = json.loads(line)
            k = r["kind"]
            if k == "panel":
                min_cm = Decimal(str(r["min_cm"]))
            elif k == "person":
                people.add(r["id"])
                if r.get("reserved"):
                    reserved.add(r["id"])
            elif k == "participant":
                modern.add(r["id"])
            elif k == "entry":
                sp = r["span"]
                entries.append((r["seed"], r["a"], r["b"], r["origin"],
                                (int(sp[0]), int(sp[1]), int(sp[2]), Decimal(str(sp[3])), Decimal(str(sp[4])))))
            elif k == "link":
                sp = r["span"]
                links.append((r["a"], r["b"], r["ref"],
                              (int(sp[0]), int(sp[1]), int(sp[2]), Decimal(str(sp[3])), Decimal(str(sp[4])))))
    return people, modern, reserved, entries, links, min_cm


def load_blocks(path: Path):
    blocks = []
    with path.open(encoding="utf8", newline="") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            blocks.append(sorted(row["people"].split(",")))
    return blocks


def write_tsv(path: Path, fieldnames, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fieldnames, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def compute(panel_path: Path, blocks_path: Path):
    if sha256_file(panel_path) != PANEL_SHA256:
        raise ValueError(f"Unexpected panel digest for {panel_path}")
    if sha256_file(blocks_path) != BLOCKS_SHA256:
        raise ValueError(f"Unexpected blocks digest for {blocks_path}")

    _, modern, reserved, entries, links, min_cm = load_panel(panel_path)
    blocks = load_blocks(blocks_path)
    block_of = {p: (i, len(g)) for i, g in enumerate(blocks) for p in g}

    active_entries = [e for e in entries if e[3] not in reserved and (e[4][4] - e[4][3]) >= min_cm]
    active_links = [lk for lk in links if lk[0] not in reserved and lk[1] not in reserved]

    pair_spans = defaultdict(list)
    for a, b, ref, sp in active_links:
        pair_spans[tuple(sorted((a, b)))].append((sp, ref))

    by_seed = defaultdict(list)
    for e in active_entries:
        by_seed[e[0]].append(e)

    # 1. Enumerate all observed direct same-locus dual-carrier trios
    trios_rows = []
    for seed, elist in sorted(by_seed.items()):
        by_orig = {e[3]: e for e in elist}
        olist = sorted(by_orig.values(), key=lambda x: x[3])
        for i in range(len(olist)):
            for j in range(i + 1, len(olist)):
                e1, e2 = olist[i], olist[j]
                pk = tuple(sorted((e1[3], e2[3])))
                if pk not in pair_spans:
                    continue
                s12 = span_intersect(e1[4], e2[4], min_cm)
                if s12 is None:
                    continue
                for lsp, ref in pair_spans[pk]:
                    ov = span_intersect(s12, lsp, min_cm)
                    if ov is not None:
                        b1, sz1 = block_of[e1[3]]
                        b2, sz2 = block_of[e2[3]]
                        trios_rows.append(dict(
                            seed=seed,
                            modern_a=e1[1],
                            modern_b=e1[2],
                            medieval_a=e1[3],
                            medieval_b=e2[3],
                            block_a=b1,
                            block_a_size=sz1,
                            block_b=b2,
                            block_b_size=sz2,
                            both_movable=int(sz1 >= 2 and sz2 >= 2),
                            chrom=ov[0],
                            bp_start=ov[1],
                            bp_end=ov[2],
                            cm_start=f"{ov[3]:.4f}",
                            cm_end=f"{ov[4]:.4f}",
                            overlap_cm=f"{ov[4] - ov[3]:.4f}",
                            link_cm=f"{lsp[4] - lsp[3]:.4f}",
                            locus_bin=f"chr{ov[0]}:{int(ov[3] // 10) * 10}",
                            ref=ref,
                        ))

    # 2. Dual-carrier concordance + specificity control + LOO holdouts
    def dual_carrier_scenario(name, exclude, movable_only, threshold_cm, require_overlap):
        sub_blocks = [[p for p in g if p not in exclude] for g in blocks]
        sub_blocks = [g for g in sub_blocks if g]
        multi = []
        for seed, elist in by_seed.items():
            origins = {
                e[3]: e for e in elist
                if e[3] not in exclude and (not movable_only or block_of[e[3]][1] >= 2)
            }
            if len(origins) >= 2:
                multi.append((seed, list(origins.values())))

        def score(mapping):
            pair_hits = 0
            loci = set()
            parts = set()
            for seed, elist in multi:
                for i in range(len(elist)):
                    for j in range(i + 1, len(elist)):
                        e1, e2 = elist[i], elist[j]
                        a1, a2 = mapping[e1[3]], mapping[e2[3]]
                        if a1 == a2:
                            continue
                        pk = tuple(sorted((a1, a2)))
                        lks = pair_spans.get(pk)
                        if not lks:
                            continue
                        if not require_overlap:
                            pair_hits += 1
                            loci.add((e1[4][0], int(e1[4][3] // 10)))
                            parts.add(e1[1]); parts.add(e1[2])
                            continue
                        s12 = span_intersect(e1[4], e2[4], threshold_cm)
                        if s12 is None:
                            continue
                        for lsp, _ in lks:
                            ov = span_intersect(s12, lsp, threshold_cm)
                            if ov is not None:
                                pair_hits += 1
                                loci.add((ov[0], int(ov[3] // 10)))
                                parts.add(e1[1]); parts.add(e1[2])
                                break
            return pair_hits, len(loci), len(parts)

        ident = {p: p for g in sub_blocks for p in g}
        obs = score(ident)
        rng = Random(SEED)
        null_trios, null_loci, null_parts = [], [], []
        for _ in range(DRAWS):
            m = {}
            for g in sub_blocks:
                sh = list(g)
                rng.shuffle(sh)
                for o, a in zip(g, sh):
                    m[o] = a
            t, l, p = score(m)
            null_trios.append(t)
            null_loci.append(l)
            null_parts.append(p)

        def tail(arr, val):
            ge = sum(x >= val for x in arr)
            return ge, (1 + ge) / (1 + DRAWS)

        ge_t, p_t = tail(null_trios, obs[0])
        ge_l, p_l = tail(null_loci, obs[1])
        ge_p, p_p = tail(null_parts, obs[2])
        return dict(
            scenario=name,
            excluded=",".join(sorted(exclude)) if exclude else "none",
            movable_only=int(movable_only),
            min_cm=str(threshold_cm) if require_overlap else "any_chrom",
            obs_trios=obs[0],
            null_trios_mean=f"{mean(null_trios):.4f}",
            null_trios_max=max(null_trios),
            trios_ge=ge_t,
            trios_p=f"{p_t:.4f}",
            obs_loci=obs[1],
            null_loci_mean=f"{mean(null_loci):.4f}",
            null_loci_max=max(null_loci),
            loci_ge=ge_l,
            loci_p=f"{p_l:.4f}",
            obs_participants=obs[2],
            null_participants_mean=f"{mean(null_parts):.4f}",
            null_participants_max=max(null_parts),
            participants_ge=ge_p,
            participants_p=f"{p_p:.4f}",
            draws=DRAWS,
            seed=SEED,
        )

    sensitivity_rows = [
        dual_carrier_scenario("any_chrom_control", set(), False, Decimal("4"), False),
        dual_carrier_scenario("full_4cm", set(), False, Decimal("4"), True),
        dual_carrier_scenario("full_8cm", set(), False, Decimal("8"), True),
        dual_carrier_scenario("movable_4cm", set(), True, Decimal("4"), True),
        dual_carrier_scenario("movable_8cm", set(), True, Decimal("8"), True),
        dual_carrier_scenario("holdout_I14903_all", {"I14903.AG"}, False, Decimal("4"), True),
        dual_carrier_scenario("holdout_I14903_movable", {"I14903.AG"}, True, Decimal("4"), True),
        dual_carrier_scenario("holdout_I14741_movable", {"I14741.AG.TW"}, True, Decimal("4"), True),
        dual_carrier_scenario("holdout_I13863_movable", {"I13863.AG.TW"}, True, Decimal("4"), True),
        dual_carrier_scenario("holdout_I14850_movable", {"I14850.AG"}, True, Decimal("4"), True),
        dual_carrier_scenario("holdout_I14903_I14741_all", {"I14903.AG", "I14741.AG.TW"}, False, Decimal("4"), True),
    ]

    # 3. Undirected single-hop placement (full and holdout I14903)
    bit = {p: 1 << i for i, p in enumerate(sorted(modern))}
    undirected_rows = []
    for label, exclude in [("full", set()), ("holdout_I14903", {"I14903.AG"})]:
        sub_blocks = [[p for p in g if p not in exclude] for g in blocks]
        sub_blocks = [g for g in sub_blocks if g]
        adj = defaultdict(list)
        for a, b, _, sp in active_links:
            if a in exclude or b in exclude:
                continue
            adj[a].append((b, sp))
            adj[b].append((a, sp))
        ebo = defaultdict(list)
        for e in active_entries:
            if e[3] not in exclude:
                ebo[e[3]].append(e)

        masks = {m: {} for m in LEVELS}
        obs_best = defaultdict(lambda: Decimal(0))
        for g in sub_blocks:
            for o in g:
                for a in g:
                    hits = {m: 0 for m in LEVELS}
                    for _, ma, mb, _, esp in ebo[o]:
                        todo = deque([(a, esp, (a,))])
                        seen = set()
                        while todo:
                            cur, sp, path = todo.popleft()
                            key = (cur, sp)
                            if key in seen:
                                continue
                            seen.add(key)
                            if len(path) > 1:
                                ln = sp[4] - sp[3]
                                if o == a:
                                    if ln > obs_best[ma]:
                                        obs_best[ma] = ln
                                    if ln > obs_best[mb]:
                                        obs_best[mb] = ln
                                for m in LEVELS:
                                    if ln < m:
                                        break
                                    hits[m] |= bit[ma] | bit[mb]
                            for nxt, lsp in adj[cur]:
                                if nxt in path:
                                    continue
                                common = span_intersect(sp, lsp, min_cm)
                                if common is not None:
                                    todo.append((nxt, common, (*path, nxt)))
                    for m in LEVELS:
                        masks[m][o, a] = hits[m]

        rng = Random(SEED)
        nulls = {m: [] for m in LEVELS}
        for _ in range(DRAWS):
            pairs = []
            for g in sub_blocks:
                sh = list(g)
                rng.shuffle(sh)
                pairs.extend(zip(g, sh))
            for m in LEVELS:
                val = 0
                for k in pairs:
                    val |= masks[m][k]
                nulls[m].append(val.bit_count())

        for m in LEVELS:
            obs = sum(v >= m for v in obs_best.values())
            arr = sorted(nulls[m])
            ge = sum(x >= obs for x in arr)
            undirected_rows.append(dict(
                scenario=label,
                excluded=",".join(sorted(exclude)) if exclude else "none",
                minimum_cm=str(m),
                participants=obs,
                draws=DRAWS,
                expected=f"{mean(arr):.4f}",
                p025=arr[(DRAWS - 1) // 40],
                p975=arr[(39 * DRAWS - 1) // 40],
                as_large=ge,
                upper_tail=f"{(1 + ge) / (1 + DRAWS):.4f}",
            ))

    return trios_rows, sensitivity_rows, undirected_rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--panel", type=Path, required=True, help="Canonical primary jewish panel.jsonl")
    parser.add_argument("--blocks", type=Path, default=DEFAULT_BLOCKS, help="Study 11 blocks.tsv")
    parser.add_argument("--out", type=Path, default=HERE / "outputs", help="Output directory")
    args = parser.parse_args()

    trios, sensitivity, undirected = compute(args.panel, args.blocks)
    write_tsv(args.out / "trios.tsv", list(trios[0]), trios)
    write_tsv(args.out / "sensitivity.tsv", list(sensitivity[0]), sensitivity)
    write_tsv(args.out / "undirected.tsv", list(undirected[0]), undirected)
    print(f"Wrote {len(trios)} trios, {len(sensitivity)} sensitivity scenarios, {len(undirected)} undirected rows to {args.out}")


if __name__ == "__main__":
    main()
