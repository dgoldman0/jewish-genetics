"""Audit the deposited compact tables. Pass --method to restage the exact peer implementation."""
import argparse
from itertools import combinations, combinations_with_replacement
from math import isclose
from tempfile import TemporaryDirectory

from fetch import IDS, ROOT, OUT, Path, check, read, sha
from prepare import BASE, METHOD, OLD, DESIGN, EXTENSION, stage
from regions import WINDOWS, prefix

PRIOR = ROOT.parent/"02_historical_search/outputs"


def table(name):
    return read(OUT/(name+".tsv"))


def verify_inputs(method):
    inputs = table("inputs")
    check(inputs[0]["revision"] == DESIGN and inputs[0]["sha256"] == sha(ROOT/"DESIGN.md"), "Design")
    check(inputs[1]["revision"] == EXTENSION and
          inputs[1]["sha256"] == sha(ROOT/"SYRIA_CONTROLS.md"), "Syrian control design")
    for r in inputs[2:]:
        if r["source"] == "jewish-genetics":
            check(r["revision"] == BASE and r["file"].startswith(OLD) and
                  sha(ROOT.parents[1]/r["file"]) == r["sha256"], "Historical panel metadata")
        elif r["source"] == "adna-cross-site-kinship":
            check(r["revision"] == METHOD, "Method revision")
        elif r["revision"] == "manifest":
            check(sha(OUT/r["file"]) == r["sha256"], "File provenance")
    if method:
        with TemporaryDirectory() as tmp:
            root = Path(tmp)
            stage(method, root, root/"inputs.tsv")
            check(read(root/"inputs.tsv") == inputs, "Restaged inputs")
    archive = table("archive")
    check(len(archive) == 6 and {r["person"] for r in archive} == set(IDS), "ENA files")
    for name in IDS[:2]:
        files = table(name+"_files")
        check([{k:v for k,v in r.items() if k != "sha256"} for r in files] ==
              [r for r in archive if r["person"] == name], "Archive binding")
        check(all(any(p["sha256"] == r["sha256"] and p["revision"] == r["run"] for p in inputs)
                  for r in files), "Completed alignment checks")
        qc, = table(name+"_qc")
        checks = table(name+"_checks")
        check(int(qc["grid"]) == 1145078 and int(qc["additional"]) == 98453 and
              int(qc["disagreements"])/int(qc["concordance_sites"]) < .02 and
              len(checks) == 6 and sum(int(r["sites"]) for r in checks) == 680, name)
    check(sum(int(r["size_bytes"]) for r in archive if r["person"] in IDS[:2]) == 2566754260,
          "Croatian transfer")


def replay():
    files = set("scans tracts banks transmission fits confusion controls conflicts syria syria_bins syria_exterior syria_diversity".split())
    for area in WINDOWS:
        tag = prefix(area)
        files.add(tag+"sources" if tag else "syria_sources")
        for name in IDS[2:]:
            files.update(tag+name+"_"+kind for kind in ("region","qc","checks"))
    hashes = table("replay")
    check(len(hashes) == len(files) and {r["file"] for r in hashes} == {k+".tsv" for k in files},
          "Replay set")
    for r in hashes:
        check(sha(OUT/r["file"]) == r["first_sha256"], r["file"])


def comparisons():
    refs = table("references")
    local = {r["id"] for r in refs if r["cemetery"] == "1"}
    primary = {r["id"] for r in refs if r["croatian"] == "1"}
    for arm in ("croatian", "balkan"):
        rows = [r for r in refs if r[arm] == "1"]
        check(len(rows) == len({r["family"] for r in rows}) == 45 and
              not {r["family"] for r in rows} & {r["family"] for r in refs if r["id"] in local}, arm)
    single = table("single")
    check(len(single) == 1005 and {(r["a"],r["b"]) for r in single if r["group"] != "reference"} ==
          set(combinations(sorted(local),2)) and
          {frozenset((r["a"], r["b"])) for r in single if r["group"] == "reference"} ==
          {frozenset(pair) for pair in combinations(primary, 2)}, "Archive comparison pairs")
    known = {frozenset((r["a"],r["b"])): r["read_class"] for r in read(PRIOR/"sveta_ana.tsv")}
    for r in single:
        check(r["group"] == known.get(frozenset((r["a"],r["b"])), "reference"), "READ")
    conflicts = table("conflicts")
    data = {(r["region"],r["markers"],r["depth"]):r for r in conflicts}
    check(len(data) == len(conflicts) == 315, "Conflict strata")
    for key, r in data.items():
        check(0 <= float(r["seen"]) <= int(r["conflicts"]) <= int(r["both_homozygous"]) <= int(r["sites"])
              and int(r["matched"]) <= int(r["sites"]) and
              0 <= float(r["expected"]) <= int(r["matched"]), "Conflict counts")
        sets = []
        if key[0] == "full":
            sets += [[(i,*key[1:]) for i in ("left","core","right")],
                     [(f"bin{i:02}",*key[1:]) for i in range(1,12)]]
        if key[1] == "all":
            sets += [[(key[0],i,key[2]) for i in ("discovery","withheld","additional")],
                     [(key[0],i,key[2]) for i in ("discovery","unused")]]
        for keys in sets:
            for k in ("sites","matched","conflicts","seen","expected"):
                check(isclose(sum(float(data[i][k]) for i in keys), float(r[k]), abs_tol=1e-5), (key,k))


def reconstruction():
    tracts = table("tracts")
    scans = {r["arm"]: r for r in table("scans")}
    check(set(scans) == {"reads","tv","single","sparse","balkan","two_copy","cost8","cost12"}, "Scans")
    for arm, r in scans.items():
        pieces = [x for x in tracts if x["arm"] == arm]
        lengths = [float(x["length"]) for x in pieces]
        check(len(pieces) == int(r["segments"]) and sum(lengths) == float(r["total8"]) and
              sum(x for x in lengths if x >= 12) == float(r["total12"]) and
              sum(x >= 12 for x in lengths) == int(r["n12"]) and
              max(lengths, default=0) == float(r["longest"]), arm)
        for x in pieces:
            check(float(x["end"])-float(x["start"]) == float(x["length"]) >= 8 and
                  int(x["conflicts"]) <= int(x["sites"]) and int(x["tv_sites"]) <= int(x["sites"]), arm)
        for name, a, b in (("core_cm",80.22,92.22), ("baseline_cm",70.72,125.84)):
            n = sum(max(0, min(b, float(x["end"]))-max(a, float(x["start"]))) for x in pieces if x["chrom"]=="4")
            check(isclose(n,float(r[name]),abs_tol=1e-6), (arm, name))
    pair, = [r for r in table("single") if {r["a"],r["b"]} == {"I35010.TW","I35095.TW"}]
    check(all(float(scans["single"][k]) == float(pair[k]) for k in ("markers","total8","n12","longest")),
          "Single-allele replay")
    models = {"background"} | {f"{kind}_{i}" for kind in ("direct","full","half")
                               for i in range(2 if kind=="half" else 1, 8)}
    models |= {f"double_{a}_{b}" for a,b in combinations_with_replacement(range(4,8),2)}
    transmissions = table("transmission")
    check(len(transmissions)==31 and {r["model"] for r in transmissions} == models, "Inheritance models")
    for r in transmissions:
        for name in ("one","two"):
            check(int(r["replicates"]) == 8192 and
                  abs(float(r["expected_"+name])-float(r["observed_"+name])) <=
                  6*float(r["se_"+name])+1e-7, "Transmission rate")
    fits = table("fits")
    arms = ("reads","no_extra","lower_error","tv","cost8","cost12","single")
    check(len(fits) == 217 and {(r["arm"],r["model"]) for r in fits} ==
          {(a,m) for m in models for a in arms}, "Sensitivity fits")
    for r in fits:
        p = (1+int(r["farther"]))/(1+int(r["calibration"]))
        check(int(r["calibration"]) == 4096 and round(p,7) == float(r["tail"]) and
              int(p >= .05) == int(r["compatible"]), "Model fit")
        src = scans.get(r["arm"],scans["reads"])
        check(all(float(r[k]) == float(src[k]) for k in ("total8","total12","n12","longest")), "Fit target")
    confusion = table("confusion")
    controls = table("controls")
    check(len(confusion)==961 and {(r["generated"],r["tested"]) for r in confusion} ==
          {(x,y) for x in models for y in models} and
          all(0 <= int(r["compatible"]) <= 512 == int(r["held_out"]) for r in confusion),
          "Model overlap")
    mother, = [r for r in table("single") if r["group"] == "First Degree"]
    check(len(controls)==31 and {r["model"] for r in controls} == models and len(table("banks")) == 12
          and all((r["id1"], r["id2"]) == (mother["a"], mother["b"]) and
                  int(r["compatible"]) == int(float(r["tail"]) >= .05) for r in controls),
          "Calibration tables")


def regional_files(area):
    tag = prefix(area)
    ranges = table(tag+"ranges")
    sources = table(tag+"sources" if tag else "syria_sources")
    begin, end, checks = WINDOWS[area][2:]
    check(len(ranges) == len(sources) == 2, "Regional files")
    archive = {r["person"]: r for r in table("archive")}
    for k, r, s in zip(IDS[2:],ranges,sources,strict=True):
        qc, = table(tag+k+"_qc")
        original, = (q for q in table("ranges") if q["person"] == k)
        check(r["person"] == s["person"] == qc["person"] == k and int(r["first_bp"]) < begin and
              int(r["boundary_bp"]) >= int(qc["last_bp"]) > end and qc["records"]==s["records"] and
              r["header_sha256"] == original["header_sha256"] and r["run"] == archive[k]["run"] and
              0 < int(r["start"]) < int(r["stop"]) < int(archive[k]["size_bytes"])-262144 and
              int(s["checked_bytes"]) >= int(r["length"]) and
              int(r["length"]) == int(r["stop"])-int(r["start"])+262144 and
              int(qc["same_sites"]) >= 100 and .85 < int(qc["match"])/int(qc["same_sites"]) <= 1 and
              table(tag+k+"_region")==[s], (k, area))
        recount = table(tag+k+"_checks")
        check([(int(q["start_bp"])-1,int(q["end_bp"])) for q in recount] ==
              [(i,i+50000) for i in checks], "Regional recount")


def syria():
    for area in WINDOWS:
        regional_files(area)
    bins, totals = table("syria_bins"), table("syria")
    check(len(bins) == 48 and len(totals) == 16, "Syrian bins")
    for r in totals:
        group = [x for x in bins if x["depth"]==r["depth"] and x["markers"]==r["markers"] and
                 (x["region"]==r["region"] or r["region"]=="flanks" and x["region"]!="core")]
        check(len(group) == (8 if r["region"]=="flanks" else 4), "Flanking bins")
        for k in ("sites","between","within","between_tv","within_tv"):
            check(isclose(sum(float(x[k]) for x in group),float(r[k]),abs_tol=1e-6), k)
        for suffix in ("","_tv"):
            within = float(r["within"+suffix])
            ratio = r["ratio"+suffix]
            check((within == 0 and ratio=="NA") or
                  within > 0 and abs(float(r["between"+suffix])/within - float(ratio)) < 1e-6, "Mismatch")


def exterior():
    original = {(r["region"],r["depth"]): r for r in table("syria") if r["markers"] == "outside"}
    diversity = {r["region"]: r for r in table("syria_diversity")}
    values = {(r["region"], r["depth"]): r for r in table("syria_exterior")}
    windows = {"before": ("before1","before2"), "": ("left","core","right"), "after": ("after1","after2")}
    outer = windows["before"]+windows["after"]
    check(len(values) == len(table("syria_exterior")) == 16 and
          len(diversity) == len(table("syria_diversity")) == 8, "Window counts")
    for area, names in windows.items():
        lo, hi, begin, end, _ = WINDOWS[area]
        for i, name in enumerate(names):
            row = diversity[name]
            check(isclose(float(row["start_cm"]), lo+12*i) and isclose(float(row["end_cm"]),lo+12*(i+1))
                  and int(row["start_bp"]) == begin and int(row["end_bp"]) > begin, name)
            begin = 1+int(row["end_bp"])
        check(begin==end+1 and isclose(hi,lo+12*len(names)), area)
    for region, ref in diversity.items():
        check(0 <= int(ref["mixed"]) <= int(ref["sites"]) and
              abs(1e6*int(ref["mixed"])/int(ref["sites"])-float(ref["mixed_per_million"])) < 1e-5,
              "Within-person variation")
        check(int(values[region,"high"]["sites"]) <= min(int(ref["sites"]),int(values[region,"all"]["sites"])),
              "Depth subsets")
        for d in ("all","high"):
            row = values[region,d]
            check(all(row[k]==ref[k] for k in ("start_cm","end_cm","start_bp","end_bp")), "Overlapping windows")
            for k in ("sites","between","within","between_tv","within_tv"):
                if (region,d) in original:
                    check(abs(float(row[k])-float(original[region,d][k])) < 1e-6, "Shared original window")
                if region == "exterior":
                    check(abs(float(row[k])-sum(float(values[n,d][k]) for n in outer)) < 1e-6, k)
            for s in ("","_tv"):
                check(abs(float(row["between"+s])/float(row["within"+s])-float(row["ratio"+s])) < 1e-6, s)
            for k in ("between","within"):
                check(abs(1e6*float(row[k+"_tv"])/int(row["sites"])-float(row[k+"_per_million_tv"])) < 1e-5, k)
    for k in ("sites", "mixed"):
        check(int(diversity["exterior"][k]) == sum(int(diversity[n][k]) for n in outer), "Exterior pool")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--method", type=Path)
    args = parser.parse_args()
    verify_inputs(args.method)
    replay()
    comparisons()
    reconstruction()
    syria()
    exterior()
    print("Verified sources, conflict summaries, 1,005 archive comparisons, 31 models and seven Syrian windows.")
