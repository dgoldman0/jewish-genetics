"""Construct the marker map and count one Croatian public alignment at a time."""
import sys
from types import SimpleNamespace
from tempfile import TemporaryDirectory

import numpy as np
from fetch import ROOT, OUT, WORK, IDS, Path, read, save, check, sha

STAGE = WORK/"stage"
PRIOR = STAGE/"prior"
sys.path.insert(0, str(STAGE/"lib"))
import epi_alignments as align
import panels
import saipan_stats as stats


def verify(path, pin):
    check(path.stat().st_size == int(pin["size_bytes"]) and sha(path) == pin["sha256"], path)


def materials(old, full):
    pins = {r["file"]: r for r in read(OUT/"inputs.tsv")}
    verify(full, pins[full.name])
    snp = old/"work/pilot.snp"
    for kind in ("late", "wide"):
        for fname in ("panel.tsv", "panel.npz", "pilot.snp"):
            verify(snp if fname == "pilot.snp" else old/"work"/kind/fname, pins[kind+"/"+fname])
    for file in (STAGE/"lib").glob("*.*"):
        verify(file, pins["03_adaptive_kinship/"+file.name])
    return snp


def table(path):
    def parse():
        with path.open() as stream:
            for line in stream:
                _, c, m, x, a, b = line.split()
                if c.isdigit() and 1 <= int(c) <= 22 and a in "ACGT" and b in "ACGT" and a != b:
                    yield int(c), int(x), float(m)*100, ord(a), ord(b)
    return np.fromiter(parse(), dtype=[("chrom","i4"), ("bp","i4"), ("cm","f8"), ("first","u1"), ("second","u1")])


def tokens(p):
    return p.chrom.astype(np.int64)*10**9+p.bp


def snp_map(old, full):
    snp = materials(old, full)
    ref, archive = table(snp).view(np.recarray), table(full).view(np.recarray)
    grid = tokens(ref)
    check(len(ref) == 1145078 and np.all(np.diff(grid) > 0), "GRCh37 grid")
    # Keep each discovery position once. Retain unique additional biallelic SNPs for conflict checks.
    keys, loc, cnt = np.unique(tokens(archive), return_index=True, return_counts=True)
    other = archive[loc[(cnt == 1) & ~np.isin(keys, grid)]]
    for c in range(1, 23):
        on, more = ref.chrom == c, other.chrom == c
        other.cm[more] = np.interp(other.bp[more], ref.bp[on], ref.cm[on])
    merged = np.concatenate([ref, other]).view(np.recarray)
    merged = merged[np.argsort(tokens(merged))]
    code = tokens(merged)
    take = np.searchsorted(code, grid)
    check(np.array_equal(code[take], grid), "Archive alignment")
    late = old/"work/late"
    lp = panels.load_panel(late/"panel.tsv", late/"panel.npz", snp)
    original = np.isin(code, tokens(lp))
    check(original.sum() == 659652, "Reproduce 130-person marker mask")
    tv = ~np.isin(merged.first+merged.second, [ord("A")+ord("G"), ord("C")+ord("T")])
    # A+G and C+T uniquely specify transitions among pairs of distinct bases.
    check(tv[original].sum() == 110182, "Transversion definition")
    np.savez(WORK/"map.npz", **{k: merged[k] for k in merged.dtype.names}, tv=tv, take=take, original=original)
    print("Markers", len(merged), len(other), "additional", flush=True)


def mapping():
    with np.load(WORK/"map.npz") as z:
        return SimpleNamespace(**{k: np.ascontiguousarray(z[k]) for k in z.files})


def archive_calls(old, kind="wide"):
    with np.load(old/"work"/kind/"panel.npz") as z:
        names = list(z["genetic_id"].astype(str))
        mat = z["packed_mat"]
    lut = ((np.arange(256)[:, None] >> np.array([6, 4, 2, 0])) & 3).astype("u1")
    def one(name):
        geno = lut[mat[names.index(name)]].ravel()[:1145078]
        check(not (geno == 1).any(), ("Expected single allele", name))
        return np.where(geno == 3, 2, geno//2).astype("u1")
    return names, one


def groups(bam, person):
    align.check_build(bam)
    rg = bam.header.to_dict()["RG"]
    expected = "S"+person[1:]+".Y1.E1.L1"
    check(all(r["LB"] == expected and "twist" in r["ID"].lower() for r in rg), (person, rg))
    return {r["ID"]: 0 for r in rg}


def count(person, old):
    pins = read(OUT/(person+"_files.tsv"))
    files = [WORK/Path(r["url"]).name for r in pins]
    for f, pin in zip(files, pins):
        verify(f, pin)
    p = mapping()
    with TemporaryDirectory(dir=WORK) as d:
        record = align.stream(person, files[0], align.compile_counter(d), p,
                              read_groups=groups, extra_windows=((4, 67000000), (4, 87000000)))
    counts = record.counts[:, 0]
    check(np.array_equal(counts, record.counts.sum(axis=1)), "Single library")
    x = stats.profile(record.counts, np.zeros(len(p.bp), bool))
    called = archive_calls(old)[1](person+".TW")
    confident = (called < 2) & x.unanimous[p.take]
    n = int(confident.sum())
    errors = int(((x.g[p.take] != 2*called) & confident).sum())
    check(n > 1000 and errors/n < .02, ("Allele check", person, n, errors))
    path = WORK/(person+".npy")
    np.save(path, counts)
    check(np.array_equal(np.load(path), counts), "Read count cache")
    save(OUT/(person+"_checks.tsv"), record.checks)
    save(OUT/(person+"_qc.tsv"), [dict(person=person, library="S"+person[1:]+".Y1.E1.L1",
         groups=len(record.groups), primary=record.stats[0], passing=record.stats[1], grid=len(p.take),
         additional=len(p.bp)-len(p.take), covered=int((x.depth>0).sum()), confident=int((x.g>=0).sum()),
         high=int(x.high.sum()), concordance_sites=n, disagreements=errors, counts_sha256=sha(path))])
    print(person, n, errors, "concordance denominator and disagreements", flush=True)
    # Discard only the completed, verified temporary downloads after recount and cache validation.
    for f in files:
        f.unlink()


def load_sample(person, p):
    path = WORK/(person+".npy")
    check(sha(path) == read(OUT/(person+"_qc.tsv"))[0]["counts_sha256"], "Counts digest")
    return stats.profile(np.load(path)[:, None, :], np.zeros(len(p.bp), bool))


if __name__ == "__main__":
    if sys.argv[1] == "map":
        snp_map(Path(sys.argv[2]), Path(sys.argv[3]))
    else:
        check(sys.argv[1] in IDS[:2], "Unknown specimen")
        count(sys.argv[1], Path(sys.argv[2]))
