"""Collect input digests on the analysis host, then add upstream study records locally."""
import json
import sys
from pathlib import Path

from sources import RUNS, ROOT, HERE, CACHE, sha
from roster import S22, PEOPLE, MANIFEST, SOURCE, save, rows

PREVIOUS = HERE.parent/"23_sidon_and_levant_trios"
OUT = HERE/"outputs"
TOOLKIT = ROOT.parent/"genetic-network-discovery/genetic_kinship"
SCRIPTS = ("sources.py","common.py","prepare.py","analyze_reads.py","compare_copies.py",
           "intervals.py","diagnostics.py","replay.py","tag_audit.py","tag_check.py")


def file_record(source,path):
    return dict(source=source,file=path.name,size=path.stat().st_size,sha256=sha(path),
                md5="-",url="-")


def local_files():
    items = [("public roster",PEOPLE),("Levantine runs",SOURCE),("western manifest",MANIFEST),
             ("verified western runs",MANIFEST.parent/"outputs/inputs.tsv"),
             ("original 3-way overlap",HERE.parent/"14_norwich_network/outputs/norwich_loci_triples.tsv")]
    items.extend(("study 22",S22/name) for name in ("stage1_sample_qc.tsv","stage1_levant_mj35_segments.tsv"))
    for name in ("inputs.tsv","stage3_si45_qc.json","stage3d_si45_highcov_rates.tsv",
                 "stage3d_si45_chr9_phase_review.tsv","stage3b_si45_stratum_rates.tsv",
                 "stage1a_trio_samecopy_summary.tsv","stage1b_offpanel_pair_tests.tsv"):
        items.append(("study 23",PREVIOUS/"outputs"/name))
    items.extend(("design",HERE/name) for name in ("DESIGN.md","DIAGNOSTICS.md","TAG_CHECK.md"))
    items.append(("roster",HERE/"roster.py"))
    return items


def shared_files():
    yield "study 23 code",PREVIOUS/"stage1a_trios_and_sidon_2m.py"
    yield "study 23 code",PREVIOUS/"stage1b_offpanel_read_checks.py"
    for name in ("copies.py","markers.py","model.py","inference.py"):
        yield "Genetic Kinship",TOOLKIT/name
    for name in SCRIPTS:
        yield "analysis code",HERE/name
    yield "comparison roster",OUT/"samples.tsv"


def remote():
    from common import panels, SID_DIR, FASTA, ROOT, BIN
    paths = [("AADR v66.p1 doi:10.7910/DVN/FFIDCW",panels.AADR_SNP),
             ("public medieval and Sidon",panels.MJ_PACKED_2M),("PRJEB55223",panels.NORW_CLEAN_2M),
             ("Levantine panel and controls",panels.RAW_ANC10_NPZ),
             ("1000 Genomes Phase 3",panels.KG_PANEL_FILE),
             ("medieval roster",panels.H5_35_DIR/"ch22.h5"),("hs37d5",FASTA)]
    for ch in (1,2,4):
        paths.append(("1000 Genomes GRCh37",panels.KG_REF_DIR/f"ALL.chr{ch}.biallelic_snps.bcf"))
        for label,folder in (("medieval imputed",panels.H5_35_DIR),("Levant imputed",panels.S52_H5_DIR),
                             ("ERP114192 ERR3210452 imputed",SID_DIR)):
            paths.append((label,folder/f"ch{ch}.h5"))
    paths.extend(("executable",BIN/p) for p in ("bwa","samtools","bcftools","aria2c"))
    paths.append(("executable",ROOT/"tools/mamba_sra/bin/sam-dump"))
    data = [file_record(s,p) for s,p in paths+list(shared_files())]
    for who in RUNS:
        path = CACHE/(who+".npz")
        sidecar = path.with_suffix(".json")
        m = json.loads(sidecar.read_text())
        if m["counts"]["sha256"]!=sha(path) or m["build"]!="GRCh37":
            raise ValueError(who)
        for name,digest in m["recipe"].items():
            if not any(x["file"]==name and x["sha256"]==digest for x in data):
                raise ValueError(name)
        for x in m["sources"]:
            if not any(y["file"]==x["file"] and y["sha256"]==x["sha256"] for y in data):
                raise ValueError(x["file"])
        data.extend([m["origin"],file_record("read counts",path),file_record("count metadata",sidecar)])
    save("inputs",data)
    print("Verified",len(data),"remote resources")


def local():
    data = [r for r in rows(OUT/"inputs.tsv") if r["source"] not in {s for s,p in local_files()}]
    for source,path in shared_files():
        if not any(r["source"]==source and r["file"]==path.name and r["sha256"]==sha(path) for r in data):
            raise ValueError(f"Analysis sources differ for {path.name}")
    for source,path in local_files():
        data.append(file_record(source,path))
    save("inputs",data)
    print("Verified",len(data),"total resources")


if __name__=="__main__":
    if sys.argv[1:]==["remote"]:
        remote()
    elif sys.argv[1:]==["local"]:
        local()
    else:
        sys.exit("Use remote followed by local after table retrieval.")
