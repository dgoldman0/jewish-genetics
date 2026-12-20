"""Pin public inputs for the interval tests and stage the published methods."""
import argparse
import hashlib
import shutil
import subprocess
from fetch import ROOT, OUT, WORK, Path, IDS, check, read, save, sha

METHOD = "a17edcfdd4a64b33bf849d6ce3001c61ebfd8793"
DESIGN = "f295e60d1ac8ee11d4e7775828177e4eae60c5e6"
EXTENSION = "566c4689d1eb3020d2c051e36adcfaba497779f3"
BASE = "30719ba97ff1da99119529b3a01c7186e84b951b"
OLD = "eastern_mediterranean/02_historical_search/outputs/"
MODULES = """adaptive.py benchmark.py consensus.py hierarchy.py location.py panels.py periods.py
regional.py regional_segments.py stability.py stability_rules.py background_peers.py
epi_alignments.py epi_case.py epi_counts.cpp epi_download.py epi_reads.py pedigree.cpp
pedigree.py pedigree_model.py pedigree_scan.py pedigree_checks.py saipan.py saipan_download.py
saipan_selection.py saipan_stats.py saipan_regions.py""".split()


def stage(repo, folder, manifest):
    files = []
    def get(rev, path, dest):
        other = rev == METHOD
        data = subprocess.check_output(["git", "-C", str(repo if other else ROOT), "show", rev+":"+path])
        if dest:
            target = folder/dest
            target.parent.mkdir(exist_ok=True, parents=True)
            target.write_bytes(data)
        files.append(dict(source="adna-cross-site-kinship" if other else "jewish-genetics",
                          revision=rev, file=path, size_bytes=len(data), sha256=hashlib.sha256(data).hexdigest()))
        return data
    check(get(DESIGN, "eastern_mediterranean/03_interval_validation/DESIGN.md", None) ==
          (ROOT/"DESIGN.md").read_bytes(), "Design")
    check(get(EXTENSION, "eastern_mediterranean/03_interval_validation/SYRIA_CONTROLS.md", None) ==
          (ROOT/"SYRIA_CONTROLS.md").read_bytes(), "Control design")
    for name in MODULES:
        get(METHOD, "03_adaptive_kinship/"+name, "lib/"+name)
    for name in ("people", "inputs", "sveta_ana", "recurrence", "review", "late/inputs", "wide/inputs",
                 "late/direct/pairs", "wide/pairs", "nile/pairs"):
        path = name+".tsv"
        check(get(BASE, OLD+path, "prior/"+path) ==
              (ROOT.parent/"02_historical_search/outputs"/path).read_bytes(), path)
    for key in ("wide", "late"):
        for r in read(folder/"prior"/key/"inputs.tsv"):
            files.append(dict(source="public historical panel", revision=BASE, file=key+"/"+r["input_id"],
                              size_bytes=r["size_bytes"], sha256=r["sha256"]))
    for r in read(folder/"prior/inputs.tsv"):
        if r["file"].endswith(".snp") or r["repository"] == "PubMed Central":
            files.append(dict(source=r["accession"], revision=r["revision"], file=r["file"],
                              size_bytes=r["size_bytes"], sha256=r["sha256"]))
    for person in IDS[:2]:
        if (OUT/(person+"_files.tsv")).exists():
            for r in read(OUT/(person+"_files.tsv")):
                files.append(dict(source=r["project"], revision=r["run"], file=Path(r["url"]).name,
                                  size_bytes=r["size_bytes"], sha256=r["sha256"]))
    for filename in ("archive.tsv", "ranges.tsv", "syria_sources.tsv", "before_ranges.tsv", "after_ranges.tsv",
                     "before_sources.tsv", "after_sources.tsv"):
        path = OUT/filename
        if path.exists():
            files.append(dict(source="ENA PRJEB38008 and PRJEB66422", revision="manifest", file=filename,
                              size_bytes=path.stat().st_size, sha256=sha(path)))
    save(manifest, files)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--method", type=Path, required=True)
    args = parser.parse_args()
    stage(args.method, WORK/"stage", OUT/"inputs.tsv")
