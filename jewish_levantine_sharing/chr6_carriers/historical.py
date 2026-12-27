"""Prepare the survey samples and run the unmodified consensus scanner on the public collection."""
from pathlib import Path
import json
import subprocess
import sys
from common import (np, h5py, old, orig, sc, BUNDLE, HERE, WORK, OUT, PARENT, ROOT, PREV,
                    PAIR, CONTROL, CHECKS, REGIONS, SOURCE, read, save,
                    digest, record, out, previous, GND)

TARGET = WORK/"target"
DIP = WORK/"diploid"
REF = {"east": {"middle_east", "roman_anatolia", "mediterranean", "medieval_mediterranean"},
       "west": {"roman_italy", "roman_iberia", "roman_balkans", "aegean_anatolia_ba", "punic_greek_med"}}


def inventory():
    previous_hashes = {r["input"]: r["sha256"] for r in previous("inputs")}
    pins = {r["input"]: r["sha256"] for r in read(PARENT/"chr6_dating/outputs/inputs.tsv")}
    files = []
    def add(p, src, label=None, frozen=False):
        name = label or p.name
        row = record(p, name, src)
        if frozen:
            assert row["sha256"] == previous_hashes.get(name, pins.get(name)), name
        files.append(row)

    for key in ("markers.snp", "panel.tsv", "panel.npz", "panel.jsonl", "cohort_manifest.tsv"):
        add(BUNDLE/key, SOURCE, "bundle/"+key)
    assert files[0]["sha256"] == previous_hashes[old.AADR_SNP.name]
    for p in (orig.HIST, orig.MODERN, PREV/"work/chr6.npz"):
        add(p, "Public marker caches GSE23636 PRJEB107193 PRJEB53564 PRJEB53475", frozen=True)
    for ch in (4, 6):
        add(old.S52_H5_DIR/f"ch{ch}.h5", "PRJEB53564 and public Levant panel", f"levant_ch{ch}.h5", True)
        add(old.H5_35_DIR/f"ch{ch}.h5", "PRJEB107193 PRJEB55223 PRJEB53475", f"medieval_ch{ch}.h5", True)
    for ext in ("bed","bim","fam"):
        add(orig.bed(ext), "GSE23636", frozen=True)
    add(orig.bcf(6), orig.KG, frozen=True)
    add(orig.gmap(6), orig.KG+" genetic map", frozen=True)
    add(old.BCFTOOLS, "bcftools", frozen=True)
    add(old.AADR_SNP, SOURCE, frozen=True)
    for name in ("scan_consensus.py", "prescreen_global.py"):
        add(GND/"tools/experimental"/name, orig.TOOL, frozen=name=="scan_consensus.py")
    for folder, names in [(PREV, ("sequence", "haplotype", "phasing", "orientations", "inputs")),
                          (PARENT, ("entries", "samples", "modern", "intervals"))]:
        known = {r["file"]: r["sha256"] for r in read(folder/"checksums.tsv")}
        for x in names:
            path = folder/"outputs"/(x+".tsv")
            assert digest(path)==known[path.name], path.name
            add(path, "Public studies at 280d24e", str(path.relative_to(ROOT)))
    for p in (PREV/"panel.py", PREV/"compare.py", PARENT/"prepare.py", PARENT/"diagnostics.py",
              PARENT/"holdout.py", PARENT/"register.py", PARENT/"work/source/retained.tsv",
              orig.SHARED/"config.py", HERE/"DESIGN.md"):
        add(p, "Prior public preparation and design at f093249", str(p.relative_to(ROOT)))
    for path in (PARENT/"work/source/03_blind/arrays.py",PARENT/"work/source/02_snowball/data.py",
                 PARENT/"work/source/stage1a_trios_and_sidon_2m.py",orig.SHARED/"score.py"):
        add(path,"Earlier public array and phase preparation", frozen=True)
    import genetic_kinship.phase_review as review
    for p in sorted(Path(review.__file__).parent.glob("*.py")):
        add(p,orig.TOOL,"phase_review/"+p.name,True)
    for row in previous("phasing"):
        if row["chrom"]=="6":
            p = PREV/"work"/("run_6_"+row["side"]+"_"+row["seed"]+".npy")
            add(p,"Original Beagle 5.5 run for GSE23636")
            assert files[-1]["sha256"]==row["calls_sha256"]
    add(orig.JAR,"Beagle 5.5 doi:10.1016/j.ajhg.2021.08.005",frozen=True)
    add(orig.SHARED/"phase.py","Public Beagle wrapper",frozen=True)
    add(HERE/"FOLLOWUP.md","Selected secondary checks at 54b579a")
    assert digest(PARENT/"diagnostics.py")=="c6190bbe503d5f152c443a8a19ad050e4f21c91bbcc123c30ca6124137a64764"
    out("inputs",files+read(OUT/"catalog_inputs.tsv"))


def roster():
    TARGET.mkdir(exist_ok=True)
    for name in ("markers.snp","panel.npz"):
        p = TARGET/name
        if not p.exists():
            p.symlink_to(BUNDLE/name)
        assert p.resolve() == BUNDLE/name
    people = {r["id"]:r for r in map(json.loads,(BUNDLE/"panel.jsonl").read_text().splitlines())
              if r["kind"]=="person"}
    rows = read(BUNDLE/"panel.tsv")
    assert len(people)==len(rows)==len({r["master_id"] for r in rows})==13706
    assert PAIR[0] in people and PAIR[1] not in people and all(g in people for g in CHECKS)
    masters = {r["master_id"] for r in rows}
    assert (masters & {"ROQ4","R3359"})=={"R3359"} and people[PAIR[0]]["master_id"]=="R3359"
    refs={"east":[],"west":[]}
    for r in rows:
        g = r["genetic_id"]
        m = people[g]
        assert r["role"]=="PRIMARY" and m["master_id"]==r["master_id"]
        r.update(mean_ce=m["mean_ce"], reported=m["date"], assay=m["assay"], review=m["review"],
                 assessment=m.get("archive_assessment","."), networks=",".join(m["source_networks"]))
        if (g in PAIR+CHECKS+CONTROL or r["cohort_role"]!="isolated" or
            r["tv_only_guard"]=="1" or m["reserved"]):
            continue
        for name in REF:
            if set(m["source_networks"]) & REF[name]:
                refs[name].append(g)
                break
    save(TARGET/"panel.tsv",rows)
    assert not set(refs["east"]) & set(refs["west"])
    for k,v in refs.items():
        assert len(v)>100
        (WORK/(k+".txt")).write_text("".join(g+"\n" for g in v))
        print("Reference",k,len(v))
    (WORK/"controls.txt").write_text("\n".join(CHECKS)+"\n")
    out("cohort",[dict(people=len(rows), earlier_means=sum(float(r["mean_ce"])<741 for r in rows),
                       east=len(refs["east"]),west=len(refs["west"]),
                       roster_sha=digest(TARGET/"panel.tsv"),east_sha=digest(WORK/"east.txt"),
                       west_sha=digest(WORK/"west.txt"))])


def anchors():
    DIP.mkdir(exist_ok=True)
    for ch in (4,6):
        with (h5py.File(old.S52_H5_DIR/f"ch{ch}.h5","r") as a,
              h5py.File(old.H5_35_DIR/f"ch{ch}.h5","r") as b,
              h5py.File(DIP/f"ch{ch}.h5","w") as dst):
            for key in ("POS","REF","ALT","MAP"):
                k = "variants/"+key
                assert np.array_equal(a[k][:],b[k][:])
                dst[k] = a[k][:]
            gt = []
            for g in PAIR+CONTROL:
                f = a if g==PAIR[0] else b
                j = f["samples"][:].astype(str).tolist().index(g)
                gt.append(f["calldata/GP"][:,j])
            dst["samples"] = np.asarray(PAIR+CONTROL,dtype="S")
            dst["calldata/GP"] = np.stack(gt,axis=1)
    out("windows",[dict(locus_id=lab,chrom=4 if lab=="control4" else 6,
              start_bp=lo,end_bp=hi,members=",".join(CONTROL if lab=="control4" else PAIR),
              locus_date=1190 if lab=="control4" else 741)
              for lab,(lo,hi) in REGIONS.items()])


def run(name, bundle=TARGET, freq=None, controls=True, dip=DIP, primary_only=False):
    args = [sys.executable,"-B","-u",str(GND/"tools/experimental/scan_consensus.py"),
            "--bundle",str(bundle),"--diploid-h5-dir",str(dip),"--af-ids",str(WORK/((freq or name)+".txt")),
            "--date-col","mean_ce","--target-het-policy","reject","--out",str(WORK/name),
            "--top-specificity","30","--specificity-all-loci"]
    if controls:
        args += ["--control-ids",str(WORK/"controls.txt")]
        if primary_only:
            save(WORK/"primary.tsv",[read(OUT/"windows.tsv")[0]])
        args += ["--loci",str(WORK/"primary.tsv" if primary_only else OUT/"windows.tsv")]
    else:
        args += ["--locus","primary:6:100403515-106369045bp:R3359.SG,ROQ4"]
    subprocess.run(args,check=True)


if __name__=="__main__":
    inventory()
    roster()
    anchors()
    for group in REF:
        run(group)
