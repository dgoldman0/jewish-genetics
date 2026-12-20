"""Repeat the 39 Cedit tests with the capture record of the same person."""
import argparse
import json
import subprocess
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

import scan
from scan import short
from cohort import ARMS, references, roster
from prepare import PRIOR, WEST, OUT, WORK, bindings, check, rows, save, sha

SG, AG, BG = "I4529.SG", "I4529.AG", "I2525.AG"


def extract(old, snp, archive, index, matrix, p, alleles):
    files = {snp.name: snp, "AADR_v66.p1_2M.geno.zst": archive, "AADR_v66.p1_2M_compat.ind": index,
             "medieval_jewish_and_hist_2m.npz": matrix}
    pins = {r["file"]:r for r in rows(PRIOR/"inputs.tsv") if r["repository"] == "public"}
    for k, file in files.items():
        check(sha(file) == pins[k]["sha256"], k)
    with np.load(matrix) as z:
        freq = z["af_eur"]
    with (old/"work/pilot.snp").open() as small, snp.open() as full:
        def markers():
            for line in small:
                _, c, _, pos, a, b = line.split()
                yield c, pos, a+b
        pilot = markers()
        current = next(pilot)
        grid, bases, bp = [], [], []
        for i, line in enumerate(full):
            _, c, _, pos, a, b = line.split()
            if (c, pos, a+b) == current:
                grid.append(i)
                bases.append(a+b)
                bp.append(int(pos))
                current = next(pilot, None)
    check(current is None and len(grid) == len(freq) == len(p.chrom) == 1145078, "Map")
    n_sites = i+1
    bp, bases, grid = np.array(bp), np.array(bases), np.array(grid)
    bans = (((p.chrom == 6) & (bp >= 25000000) & (bp <= 35000000)) |
            ((p.chrom == 8) & (bp >= 7000000) & (bp <= 13000000)))
    common = (freq >= .4) & (freq <= .6) & p.tv
    classes = []
    for letter, pairs in (("C", ("AC", "CA")), ("G", ("GT", "TG"))):
        at = np.flatnonzero(common & np.isin(bases, pairs))
        classes.append((at, np.where(np.char.startswith(bases[at], letter), 2, 0)))
    with index.open() as f:
        order = [s.split()[0] for s in f]
    check(len(set(order)) == len(order) == 23098, "Archive sample count")
    people = {r["id"]:r for r in rows(PRIOR/"people.tsv") if r["id"] in (SG, AG, BG)}
    check(all(people[SG][k] == people[AG][k] for k in ("master_id","site","full_date","build")), "Same Cedit person")
    offset, shift = grid//4, (6-2*(grid%4)).astype("u1")
    quality = []
    with subprocess.Popen(["zstdcat", str(archive)], stdout=subprocess.PIPE, bufsize=1 << 22) as proc:
        header = proc.stdout.read(48).split(b"\x00")[0].split()
        check(header[0] == b"TGENO" and list(map(int, header[1:3])) == [len(order), n_sites], header)
        width = (n_sites+3)//4
        for name in order:
            raw = proc.stdout.read(width)
            check(len(raw) == width, "Archive row length")
            if name not in people:
                continue
            r = people[name]
            g = (np.frombuffer(raw, "u1")[offset] >> shift) & 3
            check(not (g == 1).any(), name)
            calls = np.where((g == 3) | bans, 2, g//2).astype("u1")
            counts = [(int((g[at] < 3).sum()), int((g[at] == expected).sum())) for at, expected in classes]
            gc = round(sum(k/n for n, k in counts)/2, 6)
            qc = dict(id=name, ac=counts[0][0], gt=counts[1][0], gc=gc)
            check(.45 <= gc < .55 and r["release"] == "Pass" and r["build"] == "GRCh37", name)
            if name == AG:
                check(r["warning"] == ".." and 0 < float(r["damage"]) < 1 and json.loads(r["mt"])[0] >= .9
                      and max(json.loads(r[k])[1] for k in ("x","hapcon")) <= .05, "Capture quality")
                alleles[name] = calls
            else:
                check(np.array_equal(calls, alleles[name]) and all(str(v) == r[k] for k,v in qc.items()), name)
            quality.append(dict(**qc, **{k:r[k] for k in ("build","assay","release","damage","mt","x","hapcon")}))
        check(not proc.stdout.read(1) and proc.wait() == 0 and len(quality) == 3, "Archive completion")
    save(OUT/"cedit_quality.tsv", quality)


def run(args):
    bindings()
    pairs, _, _, family, _ = roster(PRIOR, WEST)
    p, alleles, _ = short.dataset(args.historical)
    extract(args.historical, args.snp, args.archive, args.index, args.matrix, p, alleles)
    family[AG] = family[SG]
    pools = {k:scan.counts(group, alleles, family) for k,group in references(WEST).items()}
    targets = {(BG, name): (3, 172.5, 183.) for name in (SG, AG)}
    tasks = [(a, name, arm) for a,b in pairs if b == SG for name in (SG, AG) for arm in ARMS]
    check(len(tasks) == 312, "Paired assays")
    with TemporaryDirectory(dir=WORK) as d:
        scan.CONTEXT = (short.engine(d), p, short.grid(p), alleles, family, pools, targets)
        for rev, dest in ((False, OUT), (True, WORK/"reverse")):
            order = tasks[::-1] if rev else tasks
            data = [scan.score((*task, rev)) for task in order]
            if rev:
                data.reverse()
            save(dest/"cedit.tsv", (r for r, _ in data))
            save(dest/"cedit_windows.tsv", (w for _, w in data if w))
    check([r for r in rows(OUT/"cedit.tsv") if r["id2"] == SG] ==
          [r for r in rows(OUT/"short.tsv") if r["id2"] == SG], "Original shotgun calls")
    replay = [dict(file=name, forward=sha(OUT/name), reverse=sha(WORK/"reverse"/name))
              for name in ("cedit.tsv", "cedit_windows.tsv")]
    check(all(r["forward"] == r["reverse"] for r in replay), "Assay replay")
    save(OUT/"cedit_replay.tsv", replay)
    print("Reproduced 39 shotgun comparisons and tested their capture counterparts.")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    for arg in ("historical", "snp", "archive", "index", "matrix"):
        ap.add_argument(arg, type=Path)
    run(ap.parse_args())
