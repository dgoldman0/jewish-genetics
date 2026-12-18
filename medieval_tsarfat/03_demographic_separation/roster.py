"""Check public sample, assay and map provenance before scoring the registered samples."""
from argparse import ArgumentParser
from pathlib import Path
import sys
import numpy as np
from records import (AADR, AG, ALT, ARCHIVE, CORE, ERF, FILES, IBD, ROH, ROOT,
                     TS, WEST, read, record, write)

sys.path.insert(0, str(ARCHIVE))
from analyze_archival_cross_check import read_xlsx_sheets


def prepare(anno, tarrega, erfurt, previous):
    manifest = [record(p.relative_to(ROOT), a, p.read_bytes()) for p, a in FILES.items()]
    older = {r["source"]: r["sha256"] for r in read(ERF/"outputs/inputs.tsv")}
    original = {r["input_id"]: r["sha256"] for r in read(ARCHIVE/"outputs/inputs.tsv")}
    def check(name, source, data, digest):
        entry = record(name, source, data)
        assert entry["sha256"] == digest, name
        manifest.append(entry)

    check("1240K annotation", AADR, anno.read_bytes(), older["1240K_anno"])
    check("Erfurt Data S2", "10.1016/j.cell.2022.11.002", erfurt.read_bytes(), original["waldman_2022_data_s2"])
    # Validate the extracted worksheet against its published zip member.
    import zipfile
    from tempfile import TemporaryDirectory
    check("Tàrrega supplement", "10.3390/genes17030358", tarrega.read_bytes(), original["pallares_2026_s1_zip"])
    with zipfile.ZipFile(tarrega) as z, TemporaryDirectory() as tmp:
        member, = (k for k in z.namelist() if k.endswith(".xlsx") and not k.startswith("__MACOSX"))
        path = Path(tmp)/"tables.xlsx"
        path.write_bytes(z.read(member))
        table = read_xlsx_sheets(path)["Table S1 - Samples"]
    t = {r[0].replace(" ", ""): r for r in table[3:] if r and r[0].startswith("ROQ")}
    e = {r[0]: r for r in read_xlsx_sheets(erfurt)["2"][2:] if r and r[0].startswith("I")}
    graves = {r["sample_id"]: r for r in read(ARCHIVE/"outputs/erfurt_bioarchaeology_isotopes.tsv")}
    with anno.open() as f:
        ann = {a[0]: [x.strip('"') for x in a] for line in f
               if (a := line.rstrip("\n").split("\t"))[0] in CORE+(ALT, AG)}
    old = read(ERF/"outputs/roster.tsv")
    assert sorted(r["genetic_id"] for r in old if r["group"] == "Ashkenaz_ErfME") == list(CORE)
    with np.load(previous) as f:
        g = f["g"]
        check("Earlier 115 public rows", AADR, g.tobytes(), older["115 public rows in roster order, uint8/3 missing"])
        hashes = {r["genetic_id"]: record("row", AADR, v.tobytes())["sha256"] for r, v in zip(old, g)}
        del g
    for r in read(TS/"inputs.tsv"):
        if r["input_id"] in ("AADR_v66p1_erfurt_norwich_50_aut_npz", "PRJEB107193_tarrega_11_called_npz",
                             "AADR_v66p1_2M_snp_manifest"):
            manifest.append(dict(source=r["input_id"], accession=r["public_source_accession"],
                                 bytes=r["size_bytes"], sha256=r["sha256"]))
    seq = {r["sample_id"]: r for r in read(IBD/"bam_qc_damage.tsv")}
    coverage = {r["genetic_id"]: r for r in read(ROH/"haproh_summary.tsv")}
    out = []
    for k in WEST+CORE+(ALT, AG):
        person = k.split(".")[0]
        s = seq[k]
        assert s["cohort"] == ("Tarrega_1348" if k in WEST else "Erfurt_ME")
        row = dict(id=k, person=person, group="western" if k in WEST else "core" if k in CORE else "alternative",
                   sex=s["sex_call"], sites=int(coverage[k]["n_snps_2m"]),
                   sites_1240k=int(coverage[k]["n_snps_1240k"]), audit_ct_pct=s["ct_5p_pos1_pct"])
        if k in WEST:
            r = t[k]
            def number(i):
                return float(r[i].strip().replace(",", "."))
            assert r[2] == "164" and r[4] == r[10] == r[16] == "YES" and r[17][0] == row["sex"]
            assert min(number(5), number(11), float(row["audit_ct_pct"])) >= 5 and number(14) > .95
            row.update(grave=r[2], date="July 1348 CE", assay="capture + shotgun", source_pass=r[16],
                       source_damage=round(number(11)/100, 5), source_mt_match=f"[{number(13)},{number(14)}]",
                       source_x="NA", release_mt_match="NA", release_damage="NA", warning="NA",
                       earlier_row_sha256="NA")
        else:
            a, pub, grave = ann[k], e[person], graves[person]
            assert a[2] == pub[0] and a[30] == grave["sex"] == row["sex"]
            assert grave["subgroup"] == "Erfurt-ME" and "Erfurt" in a[15]
            assert a[21] == ("1240k" if k.endswith(".AG") else "1240k,Twist1.4M")
            assert pub[12] == a[47] == "Pass" and float(pub[7]) > 0 and float(a[40]) > 0
            assert float(s["ct_5p_pos2_pct"]) <= 1.2
            date = a[12].split(" (")[0]
            assert date == (grave["c14_calibrated"].split(" (")[0] or "1250-1400 CE")
            row.update(grave=grave["grave"], date=date, assay=a[21], source_pass=pub[12],
                       source_damage=float(pub[7]), source_mt_match=pub[6], source_x=pub[9],
                       release_mt_match=a[39], release_damage=a[40], warning=a[48],
                       earlier_row_sha256=hashes.get(k, "NA"))
        out.append(row)
    write("roster", out)
    write("inputs", manifest)
    print("Verified the published quality records and dates for 17 people and 18 profiles.")


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("--anno", type=Path, required=True)
    p.add_argument("--tarrega", type=Path, default=ARCHIVE/"work/pallares2026_s1.bin")
    p.add_argument("--erfurt", type=Path, default=ARCHIVE/"work/waldman2022_mmc2.xlsx")
    p.add_argument("--previous", type=Path, default=ERF/"work/public.npz")
    prepare(**vars(p.parse_args()))
