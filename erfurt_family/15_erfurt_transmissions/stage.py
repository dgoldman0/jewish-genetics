"""Prepare the public input inventory once, using Git objects from the frozen study."""
import csv
import hashlib
import io
from pathlib import Path
import subprocess

BASE = "3ce51889d7cb7e6e53e47ddfd1eb8049c299c646"
HERE = Path(__file__).resolve().parent
W = HERE/"work"
STUDY = "tarrega_erfurt_kinship/03_diploid_imputation_ancibd"
ARC = "tarrega_erfurt_kinship/06_historical_archival_cross_check"
REFS = {
    "source_h5": "medieval_jewish_diaspora/04_sepharad_segments/outputs/inputs.tsv",
    "source_calls": "modern_placement/14_dual_carrier_placement/outputs/inputs.tsv",
    "map": "medieval_tsarfat/03_demographic_separation/outputs/map_inputs.tsv",
    "identity": "modern_placement/13_family_evidence/outputs/people.tsv",
    "network": "modern_placement/13_family_evidence/outputs/measurements.tsv",
    "families": "modern_placement/13_family_evidence/outputs/relationships.tsv",
    "quality": "modern_placement/04_backward/outputs/quality.tsv",
    "replay": "modern_placement/06_replay/outputs/people.tsv",
    "partition": "modern_placement/06_replay/outputs/partition.tsv",
    "check": "modern_placement/06_replay/outputs/check.tsv",
    "audit": "modern_placement/06_replay/outputs/audit.tsv",
    "partition_code": "modern_placement/06_replay/direct.py",
    "archaeology": ARC+"/outputs/erfurt_bioarchaeology_isotopes.tsv",
    "publication": ARC+"/outputs/inputs.tsv",
    "runs": STUDY+"/ena_manifest.tsv",
    "bam": STUDY+"/outputs/bam_qc_damage.tsv",
    "imputation": STUDY+"/outputs/imputation_qc.tsv",
    "intervals": STUDY+"/outputs/ancibd_segments.tsv",
}
HEADER = ("key","source","accession","size_bytes","sha256")


def frozen(name):
    return subprocess.check_output(["git", "show", BASE+":"+REFS[name]], cwd=HERE)


def text_rows(data):
    return list(csv.DictReader(io.StringIO(data.decode("utf8")),delimiter="\t"))


def inventory(refs):
    for name,data in refs.items():
        yield name,REFS[name],BASE,len(data),hashlib.sha256(data).hexdigest()
    for r in text_rows(refs["source_calls"]):
        if r["key"] == "matrix":
            yield r["key"], r["file"], r["accession"], r["size_bytes"], r["sha256"]
    h5 = {r["source"]:r for r in text_rows(refs["source_h5"])}
    snp = h5["v66.p1_2M_compatibility.aadr.patch.PUB.snp"]
    yield "snp", snp["source"], snp["accession"]+" doi:10.7910/DVN/FFIDCW", snp["size_bytes"], snp["sha256"]
    for c in range(1,23):
        r = h5[f"ch{c}.h5"]
        yield f"h5_{c}", STUDY+"/work/ancibd_h5/"+r["source"],r["accession"],r["size_bytes"],r["sha256"]
    yield ("reserved","modern_placement/06_replay/work/reserved.npz",
           "Study 6 direct.py, public GRCh37 observations, AADR v66.p1 doi:10.7910/DVN/FFIDCW",
           9733267,"181b5cb571160ee7558aa659add608f6b2e70dec7e24d3ac1fb0341b91cc3ead")

    er = h5["erfurt_norwich_50_aut.npz"]
    yield "split",er["source"],er["accession"],er["size_bytes"],er["sha256"]
    pub, = [r for r in text_rows(refs["publication"]) if r["input_id"]=="waldman_2022_data_s2"]
    yield "supplement",pub["file_label"],pub["public_source_or_repo_path"],pub["size_bytes"],pub["sha256"]
    yield ("annotation","v66.p1_1240K.aadr.PUB.anno","AADR v66.p1 doi:10.7910/DVN/FFIDCW",
           13443726,"4a8e15d0b8d5a8bd6c929ccab7ff83a17091dc91b5e0d8015d9896dd9a5f7f7a")


if __name__=="__main__":
    refs = {name:frozen(name) for name in REFS}
    d=W/"refs"
    d.mkdir(parents=True)
    for name,b in refs.items():
        (d/name).write_bytes(b)
    inv=HERE/"outputs/inputs.tsv"
    inv.parent.mkdir(exist_ok=True)
    f=io.StringIO()
    out=csv.writer(f,delimiter="\t",lineterminator="\n")
    out.writerow(HEADER)
    out.writerows(inventory(refs))
    blob=f.getvalue().encode()
    if inv.exists() and inv.read_bytes()!=blob:
        raise ValueError("inventory changed")
    if not inv.exists():
        inv.write_bytes(blob)
    print("Sources staged from",BASE,hashlib.sha256(blob).hexdigest())
