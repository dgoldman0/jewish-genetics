"""Bind public inputs and preserve compact derived calls before removing temporary reads."""
from pathlib import Path
import shutil
import sys

from locus import (GND, BIO, GL, SOURCE, SRC, SAM, RAW, OUT, WORK, ARCHIVE, SRA, BIN, S52, HAP,
                   ORIG, PANEL, CHUNKS, old, bcf, verify_prior, digest, record, read, save, check_sra, np)
from panel import bed, SOURCE as STAGED
from observations import MODES
from perturb import jobs


def inventory():
    verify_prior()
    previous = {r["input"]: r["sha256"] for r in read(ORIG/"outputs/inputs.tsv")}
    items = []

    def add(p, source, name=None):
        r = record(p, name or p.name, source)
        if r["input"] in previous:
            assert previous[r["input"]] == r["sha256"], r["input"]
        items.append(r)

    check_sra(SRA)
    add(SRA, SRC+" SRA Normalized")
    for p in (SOURCE, S52/"checkpoints/R3359.bam_qc.json", S52/"checkpoints/R3359.imp_qc.json",
              S52/"checkpoints/R3359.npz", S52/"pileups/R3359.npz"):
        add(p, SRC+" public Levant study 52", p.parent.name+"/"+p.name)
    origin = "chr6_reconstruction at 8c14d8f"
    add(ORIG/"checksums.tsv", origin)
    add(ORIG/"outputs/inputs.tsv", origin, "prior_inputs.tsv")
    add(PANEL, origin)
    for name in ("panel.py", "compare.py"):
        add(ORIG/name, origin)
    for r in read(ORIG/"outputs/phasing.tsv"):
        if r["chrom"] == "6":
            p = ORIG/"work"/f'run_6_{r["side"]}_{r["seed"]}.npy'
            add(p, origin+" Beagle 5.5 GSE23636")
            assert items[-1]["sha256"] == r["calls_sha256"]
    for ext in ("bed", "bim", "fam"):
        add(bed(ext), "Bray GSE23636")
    add(STAGED/"retained.tsv", "Bray GSE23636 retained order")
    add(old.S52_H5_DIR/"ch6.h5", SRC+" Levant panel", "levant_ch6.h5")
    add(old.H5_35_DIR/"ch6.h5", "PRJEB107193 Tàrrega and medieval panel", "medieval_ch6.h5")
    for p in (HAP, bcf(6), old.KG_PANEL_FILE, CHUNKS, BIN):
        add(p, "1000 Genomes Phase 3 GRCh37")
    for p in (SAM, BIO/"samtools", old.BCFTOOLS, GL, GL.with_name("GLIMPSE2_phase_native")):
        add(p, "Sequencing and imputation executable")
    for p in sorted((GND/"genetic_kinship/phase_review").glob("*.py")):
        add(p, "genetic-network-discovery 34c6adaa9d1aaac046e16e9f671979efd50e7a71", "phase_review/"+p.name)
    assert len(items) == len({r["input"] for r in items})
    save(OUT/"inputs.tsv", items)
    samples = [r for r in read(ORIG/"outputs/samples.tsv") if r["sample"] in ("R3359.SG", "ROQ4")]
    assert len(samples) == 2 and all(r["build"] == "GRCh37" for r in samples)
    save(OUT/"samples.tsv", samples)


def preserve():
    archive = ARCHIVE/"ERR9856820_chr6"
    archive.mkdir(parents=True, exist_ok=True)
    records = []
    for name, scope in (("counts.npz", "GRCh37 chr6 99755641-102637937, strict trim2 and trim7 REF ALT other"),
                        ("imputed.npz", "GRCh37 chr6 100289626-102637937, alternate dosage and GP for eleven jobs")):
        source = WORK/name
        dest = archive/name
        if not dest.exists():
            shutil.copyfile(source, dest)
        assert digest(dest) == digest(source)
        with np.load(dest) as z:
            n = len(z["bp"])
            assert n > 0 and np.all(np.diff(z["bp"]) > 0)
            assert all(len(z[key]) == n for key in z.files)
        records.append(dict(**record(dest, name, SRC), markers=n, scope=scope))
    save(OUT/"checkpoints.tsv", records)
    for name in ("checkpoints.tsv", "inputs.tsv", "six.tsv", "imputation.tsv", "support.tsv",
                 "tag_reads.tsv", "imputation_checks.tsv", "balance.tsv"):
        dest = archive/name
        if not dest.exists():
            shutil.copyfile(OUT/name, dest)
        assert digest(dest) == digest(OUT/name)
    print("Archived and checked", [(r["input"], r["markers"]) for r in records])
    return archive


def release(archive):
    assert all(digest(archive/r["input"]) == r["sha256"] for r in read(OUT/"checkpoints.tsv"))
    check_sra(SRA)
    # Only the downloaded copy and derived slice files from this run.
    remove = [SRA, RAW, *(WORK/(name+".bam") for name in MODES)]
    remove.extend(WORK/f"{mode}_{seed}.bcf" for mode, seed in jobs())
    remove.extend(Path(str(p)+(".bai" if p.suffix == ".bam" else ".csi"))
                  for p in list(remove) if p.suffix in (".bam", ".bcf"))
    assert all(p.parent == WORK and p.is_file() and not p.is_symlink() for p in remove)
    for p in remove:
        p.unlink()
    print("Released", len(remove), "verified study-local temporary files")


if __name__ == "__main__":
    inventory()
    stash = preserve()
    if "--release" in sys.argv:
        release(stash)
