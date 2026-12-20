"""Read public files on the workstation. Execute the unchanged historical driver."""
import argparse
from collections import Counter
from itertools import combinations
from pathlib import Path
import shutil
import subprocess
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
BASE, WORK, OUT = HERE/"base", HERE/"work", HERE/"outputs"
sys.path.insert(0, str(BASE))
import run as old
from prepare import read, save, sha, check, OLD
from tabulate import FITS, panel, CODES

IND = "v66.p1_2M_compatibility.aadr.patch.PUB.ind"


def inputs(cache, archive):
    pins = {r["key"]: r for r in read(BASE/OLD/"outputs/inputs.tsv")}
    paths = {k: cache/pins[k]["source"] for k in ("snp", "matrix")}
    public = {p.name: p for p in paths.values()}
    public.update({"AADR_v66.p1_2M.geno.zst": archive,
                   "AADR_v66.p1_2M_compat.ind": archive.with_name(IND)})
    for r in read(HERE/"inputs.tsv"):
        if r["repository"] == "public":
            if r["file"] == Path(pins["anno"]["source"]).name:
                continue  # verified by collect.py where the census was prepared
            file = public[r["file"]]
        else:
            file = BASE/r["file"]
        check(file.stat().st_size == int(r["size_bytes"]) and sha(file) == r["sha256"], r["file"])
    for name in ("run.py", "prepare.py"):
        check(sha(BASE/name) == sha(BASE/"eastern_mediterranean/01_ottoman_palestine"/name), name)
    return paths, {k: read(BASE/pins[k]["source"]) for k in ("roster", "map")}


def extract(archive, grid, n_sites, rows, roster, matrix):
    with archive.with_name(IND).open() as f:
        ids = [line.split()[0] for line in f]
    check(len(ids) == len(set(ids)) == 23098, "Archive row order")
    index = {k: i for i, k in enumerate(ids)}
    wanted = {}
    new = []
    for r in rows:
        if r["assay"] == "TW_WGS":
            continue
        i = index[r["id"]]
        if r["selection"] == "register":
            check(int(roster[int(r["idx"])]["aadr_row_idx"]) == i, r["id"])
        elif r["selection"] == "added":
            r["idx"] = str(len(matrix) + len(new))
            new.append(r)
        else:
            continue
        wanted[i] = r
    extra = np.empty((len(new), matrix.shape[1]), dtype="u1")
    offset, shift = grid//4, (6-2*(grid%4)).astype("u1")
    with subprocess.Popen(["zstdcat", str(archive)], stdout=subprocess.PIPE,
                          bufsize=1 << 22) as proc:
        header = proc.stdout.read(48).split(b"\x00")[0].split()
        check(header[0] == b"TGENO" and list(map(int, header[1:3])) == [len(ids), n_sites], header)
        width = (n_sites+3)//4
        for i in range(len(ids)):
            data = proc.stdout.read(width)
            check(len(data) == width, ("Truncated archive", i))
            if i not in wanted:
                continue
            r = wanted.pop(i)
            g = (np.frombuffer(data, dtype="u1")[offset] >> shift) & 3
            g = np.pad(g, (0, -len(g) % 4), constant_values=3)
            line = (g[0::4] << 6) | (g[1::4] << 4) | (g[2::4] << 2) | g[3::4]
            idx = int(r["idx"])
            if idx < len(matrix):
                check(np.array_equal(line, matrix[idx]), ("Genotype discrepancy", r["id"]))
            else:
                extra[idx-len(matrix)] = line
        check(not wanted and not proc.stdout.read(1) and proc.wait() == 0, "Archive completion")
    return np.vstack([matrix, extra])


def limits(text):
    if text.startswith("[") and text.endswith("]"):
        try:
            lo, hi = map(float, text[1:-1].split(","))
            return lo, hi
        except ValueError:
            return None


def quality(rows, packed, tv, bases, freq):
    previous = {q["id"]: q for q in read(BASE/OLD/"outputs/quality.tsv")}
    targets = []
    mid = (freq >= .4) & (freq <= .6) & tv
    for letter, pairs in [("C", ("AC", "CA")), ("G", ("GT", "TG"))]:
        at = np.flatnonzero(mid & np.isin(bases, pairs))
        targets.append((at//4, (6-2*(at%4)).astype("u1"), np.where(np.char.startswith(bases[at], letter), 2, 0)))
    for r in rows:
        r.update(area="west" if r["region"] == "West" else "east",
                 ac="NA", gt="NA", gc="NA", review="NA", exclude=r["selection"])
        if r["selection"] not in {"register", "added"}:
            continue
        line = packed[int(r["idx"])]
        rates = []
        for name, (offset, shift, expected) in zip(("ac", "gt"), targets):
            geno = (line[offset] >> shift) & 3
            r[name] = int((geno < 3).sum())
            rates.append((geno == expected).sum()/r[name] if r[name] else 0.)
        gc = float(np.mean(rates))
        r["gc"] = round(gc, 6)
        exclude, review = [], []
        if r["release"].lower() != "pass":
            exclude.append("release")
        if not min(r["ac"], r["gt"]) or not .45 <= gc < .55:
            exclude.append("GC")
        mt, x, h = (limits(r[k]) for k in ("mt", "x", "hapcon"))
        if mt and mt[0] < .9:
            exclude.append("mt")
        if any(bound and bound[1] > .05 for bound in (x, h)):
            exclude.append("X")
        if not mt:
            review.append("mt_unknown")
        if r["sex"] == "M" and not (x or h):
            review.append("X_unknown")
        if r["damage"] in ("..", "n/a", "NA", ""):
            review.append("damage_unknown")
        if r["warning"] not in ("NA", "..", ""):
            review.append("warning")
        r.update(exclude=",".join(exclude) or "none", review=",".join(review) or "none")
        if r["selection"] == "register":
            q = previous[r["id"]]
            for key in ("ac", "gt", "gc", "exclude", "review"):
                check(str(r[key]) == q[key], (r["id"], key, r[key], q[key]))


def compact(fit, valid):
    # One character per combination in panel order. Preserve the exact scores of all triggers.
    dest = OUT/fit
    dest.mkdir(exist_ok=True)
    screen = read(old.OUT/"screen.tsv")
    selected, codes = [], {r["id"]: [] for r in valid}
    for (a, b), r in zip(combinations(valid, 2), screen, strict=True):
        check((a["id"], b["id"]) == (r["a"], r["b"]), "Pair order")
        if r["status"] == "scored":
            flag = float(r["z"]) >= 4.43 and float(r["z_tv"]) >= 2 and float(r["ratio"]) <= .95
            check(flag == bool(int(r["selected"])), "Trigger")
        if int(r["selected"]):
            selected.append(r)
        codes[r["a"]].append(CODES[r["status"]])
    save(dest/"status.tsv", [dict(id=k, later="".join(v) or "-") for k, v in codes.items()])
    save(dest/"selected.tsv", selected, list(screen[0]))
    for name in ("markers.tsv", "replay.tsv"):
        shutil.copyfile(old.OUT/name, dest/name)
    for path in (old.OUT/"stability").glob("*.tsv"):
        if path.name != "tracks.tsv":
            shutil.copyfile(path, dest/path.name)
    return dict(fit=fit, people=len(valid), pairs=len(screen), selected=len(selected),
                scored=sum(r["status"] == "scored" for r in screen), screen_sha256=sha(old.OUT/"screen.tsv"))


def main(cache, archive):
    WORK.mkdir(exist_ok=True)
    OUT.mkdir(exist_ok=True)
    paths, tables = inputs(cache, archive)
    rows = read(HERE/"census.tsv")
    ch, bp, tv, cm, packed = old.unpacked_map(paths, tables)
    print("Verified input hashes and marker map", flush=True)
    snp = WORK/"pilot.snp"
    bases = old.marker_map(paths["snp"], ch, bp, tv, cm, snp)
    # Reconcile the reduced map against full ordinal positions in the TGENO stream.
    grid = []
    with paths["snp"].open() as f:
        for i, line in enumerate(f):
            _, c, _, pos, a, b = line.split()
            j = len(grid)
            if j < len(bp) and c == str(ch[j]) and int(pos) == bp[j] and a+b == bases[j]:
                grid.append(i)
    check(len(grid) == len(bp), "Full marker order")
    packed = extract(archive, np.asarray(grid), i+1, rows, tables["roster"], packed)
    with np.load(paths["matrix"]) as z:
        quality(rows, packed, tv, bases, z["af_eur"])
    print("Reconciled all previous records", Counter(r["exclude"] for r in rows), flush=True)
    save(OUT/"people.tsv", rows)
    shutil.copyfile(HERE/"inputs.tsv", OUT/"inputs.tsv")
    fits = []
    for fit in FITS:
        valid = panel(rows, fit)
        check(len(valid) == len({r["master_id"] for r in valid}), "Duplicate master")
        print(fit, len(valid), "people", flush=True)
        old.WORK, old.OUT = WORK/fit, WORK/fit/"raw"
        old.OUT.mkdir(exist_ok=True, parents=True)
        old.historical(valid, packed, snp)
        fits.append(compact(fit, valid))
        save(OUT/"fits.tsv", fits)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache", type=Path, required=True)
    parser.add_argument("--archive", type=Path, required=True)
    args = parser.parse_args()
    main(args.cache, args.archive)
