"""Cache only the relevant public slice and ancestral annotations, then check provenance."""
from pathlib import Path
import os
import subprocess
import sys
import scipy
from study import (HERE, ROOT, WORK, OUT, PRIOR, SURVEY, EDGE, GND, FIRST, LAST,
                   KG, MAP, HG, AA, PANEL, coordinates, read, save, write, digest, old, np)


def download():
    # Cache a deterministic, indexed extract. Never reuse a partial transfer.
    if not HG.exists():
        part = WORK/"partial.bcf"
        subprocess.run([old.BCFTOOLS, "view", "--no-version", "-r", coordinates(),
                        "-m2", "-M2", "-v", "snps", "-Ob", "-o", part, old.HGDP_URL],
                       cwd=WORK, check=True, timeout=300)
        names = subprocess.check_output([old.BCFTOOLS, "query", "-l", part], text=True)
        assert len(names.splitlines()) == 929
        os.replace(part, HG)
    subprocess.run([old.BCFTOOLS, "index", "-f", HG], check=True)
    if not AA.exists():
        aa = old.fetch_1000g_aa(6, FIRST, LAST, WORK/"aa")
        assert min(aa) <= FIRST+10000 and max(aa) >= LAST-10000
        rows = [dict(bp=p, rsid=r, ref=a, alt=b, ancestral=c)
                for p, (r, a, b, c) in sorted(aa.items())]
        write(WORK/"partial.tsv", rows)
        os.replace(WORK/"partial.tsv", AA)


def inventory():
    inputs = []
    prior = {r["input"]: r for r in read(PRIOR/"outputs/inputs.tsv")}
    survey = {r["filename"]: r for r in read(SURVEY/"outputs/inputs.tsv")}

    def add(path, source=None, name=None):
        key = name or path.name
        sha = digest(path)
        if source is None:
            old_row = prior.get(key, survey.get(key))
            assert old_row and old_row["sha256"] == sha, (key, sha)
            source = old_row["source"]
        inputs.append(dict(input=key, source=source, bytes=path.stat().st_size, sha256=sha))

    for p in (KG, MAP, old.KG_PANEL_FILE, old.HGDP_META, old.CHAIN_FILE, old.BCFTOOLS,
              old.GEVA_BIN, *map(Path, old.GEVA_PROBS), GND/"scan_consensus.py"):
        add(p)
    add(old.H5_35_DIR/"ch6.h5", name="medieval_ch6.h5")
    add(old.S52_H5_DIR/"ch6.h5", name="levant_ch6.h5")
    add(KG.with_suffix(".bcf.csi"), "1000 Genomes Phase 3 GRCh37 index")
    add(PANEL, "Reconstruction at 1f100b0. GSE23636 PRJEB53564 PRJEB107193 PRJEB53475")
    for folder, items in [(PRIOR, ("haplotype", "sequence", "samples", "inputs")),
                          (EDGE, ("six",))]:
        known = {r["file"]: r["sha256"] for r in read(folder/"checksums.tsv")}
        for key in items:
            p = folder/"outputs"/(key+".tsv")
            assert digest(p) == known[p.name]
            add(p, "Preceding comparison at 1f100b0", str(p.relative_to(ROOT)))
    for name in ("stage1_cluster_carriers", "stage1_multicarrier_clusters",
                 "stage1_levant_mj35_segments", "stage2_geva_controls", "inputs",
                 "stage2_gamma_recombination_bounds", "stage2_hgdp_core_mutations"):
        p = SURVEY/"outputs"/(name+".tsv")
        add(p, "Levant survey at 1f100b0", str(p.relative_to(ROOT)))
    for path in sorted(SURVEY.glob("stage*.py")):
        add(path, "Levant survey at 1f100b0", str(path.relative_to(ROOT)))
    add(HG, old.HGDP_URL+" "+coordinates()+" biallelic SNPs via bcftools --no-version")
    add(HG.with_suffix(".bcf.csi"), "bcftools index of HGDP regional extract")
    add(WORK/(old.HGDP_URL.split("/")[-1]+".tbi"), old.HGDP_URL+".tbi")
    add(AA, old.KG_S3_URL.format(6)+f" {FIRST}-{LAST} AA using survey parser")
    add(WORK/"aa/chr6.tbi", old.KG_S3_URL.format(6)+".tbi")
    add(HERE/"DESIGN.md", "Design at 29e5a2c and coverage clarification at 48653dd")
    assert len(set(r["input"] for r in inputs)) == len(inputs)
    save("inputs", inputs)
    save("versions", [dict(python=sys.version.split()[0], numpy=np.__version__,
          scipy=scipy.__version__, msprime=old.msprime.__version__, pysam=old.pysam.__version__,
          h5py=old.h5py.__version__, bcftools=subprocess.check_output(
              [old.BCFTOOLS, "--version"], text=True).splitlines()[0])])


if __name__ == "__main__":
    WORK.mkdir(exist_ok=True)
    OUT.mkdir(exist_ok=True)
    print("Fetching", coordinates(), flush=True)
    download()
    inventory()
    print("Inputs verified.")
