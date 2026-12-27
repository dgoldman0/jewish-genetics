"""Rebuild the compact release inputs and check the frozen fixed-locus controls."""
from decimal import Decimal
from pathlib import Path
from tempfile import TemporaryDirectory
from build import (OUT, HERE, ROOT, table, study, require, build,
                   FIELDS, SPLITS, review)


def verify_counts():
    replay, = table(OUT/"replay.tsv")
    require([int(replay[k]) for k in ("segments","fields","votes","passing","pairs")] ==
            [320,5120,640,122,69] and replay["matrix"] == next(
                r["sha256"] for r in study("06","inputs") if r["key"]=="matrix"), "control")
    expected={(r["ref"],r["assay"],r["span"],r["partition"]):r for r in table(OUT/"erfurt.tsv")}
    require(len(expected)==18,"incomplete recheck")
    old={r["ref"]:r for r in study("11","observations") if r["replaced"]=="original"}
    targets={("06/490","registered"):("I13863.AG.TW","I14736.AG",7,137095766,150477464),
             ("06/18","registered"):("I14847.SG","I14897.AG.TW",1,240850793,249210707),
             ("06/18","supplement"):("I14847.AG","I14897.AG.TW",1,240850793,249210707)}
    for (ref,assay),query in targets.items():
        for p in SPLITS:
            before,after,left=[expected[ref,assay,x,p] for x in ("previous","extended","added_left")]
            require(all(r["first"]==query[0] and r["second"]==query[1] and int(r["chrom"])==query[2]
                        and review.decide({k:Decimal(r[k]) for k in FIELDS})==r["result"]
                        for r in (before,after,left)),ref)
            require((int(after["start_bp"]),int(after["end_bp"]))==query[3:] and
                    left["start_bp"]==after["start_bp"] and int(left["end_bp"])+1==int(before["start_bp"]),ref)
            if assay=="registered":
                require(all(Decimal(before[k])==Decimal(old[ref][p+"_"+k]) for k in FIELDS)
                        and before["result"]==old[ref][p],ref)
            require(after["result"]==("pass" if assay=="supplement" or p=="check" else "fail"),ref)
    samples={r["id"]:r for r in table(OUT/"identity_samples.tsv")}
    for x in ("I12978.AG","IAG001.AG"):
        require("AT-590B" in samples[x]["skeleton"] and "GrM-12984" in samples[x]["date"] and
                samples[x]["status"]=="Pass", "burial metadata")
    require(samples["I12978.AG"]["mt"] != samples["IAG001.AG"]["mt"] and
            samples["I14847.AG"]["libraries"]==samples["I14847.SG"]["libraries"],"assay identity")
    for r in table(OUT/"identity.tsv"):
        ok=r["group"].startswith("grave")
        require((int(r["chromosomes_lower"])==22)==ok and (r["below_both_70pct"]=="1")==ok,r["group"])
    print("Verified archived controls, 18 interval tests and five identity triples on both marker sets.")


def verify():
    verify_counts()
    with TemporaryDirectory() as td:
        temp=Path(td)
        build(temp)
        for path in temp.glob("*.tsv"):
            require(path.read_bytes()==(OUT/path.name).read_bytes(),path.name)
        require({p.stem for p in OUT.glob("*.tsv")}-{p.stem for p in temp.glob("*.tsv")}==
                {"replay","reference","erfurt","identity_counts","identity_samples"},"unexpected worker outputs")
    listings=table(HERE.parent/"sources.tsv")
    registered=[r for r in listings if r["path"].startswith("network_registry/review/")]
    require({r["file"]:r["path"] for r in registered}==
            {"context/jewish/review/"+f.name:str(f.relative_to(ROOT)) for f in OUT.glob("*.tsv")},
            "registry bindings")
    require(all(r["role"]=="context" and r["name"]=="jewish" for r in registered),"context only")
    print(f"Rebuilt review decisions and checked all {len(registered)} public review files.")


if __name__=="__main__":
    verify()
