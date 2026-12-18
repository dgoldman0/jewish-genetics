"""Recheck the seven Tàrrega burials in the published supplement and the archived assay records."""
import sys
import zipfile
from tempfile import TemporaryDirectory
from argparse import ArgumentParser
from common import ARCH, ALL, KIN, OUT, Path, ROOT, SITE, SRC, read, record, write, rows

sys.path.insert(0,str(ARCH))
from analyze_archival_cross_check import read_xlsx_sheets


def audit(supplement, geo):
    manifest = [record(path, path.relative_to(ROOT), source) for path,source in SRC.items()]
    table = record(supplement,"Tàrrega supplement","doi:10.3390/genes17030358")
    assert table["sha256"]==next(r["sha256"] for r in read(ARCH/"outputs/inputs.tsv")
                                  if r["input_id"]=="pallares_2026_s1_zip")
    manifest.append(table)
    with zipfile.ZipFile(supplement) as z, TemporaryDirectory() as tmp:
        member, = [x for x in z.namelist() if x.endswith(".xlsx") and not x.startswith("__MACOSX")]
        path=Path(tmp)/"source.xlsx"
        path.write_bytes(z.read(member))
        sheet=read_xlsx_sheets(path)["Table S1 - Samples"]
    people={r[0].replace(" ",""):r for r in sheet[3:] if r and r[0].startswith("ROQ")}
    audit={r["sample_id"]:r for r in read(KIN/"03_diploid_imputation_ancibd/outputs/bam_qc_damage.tsv")}
    results=[]
    for b in read(SITE/"burials.tsv"):
        k=b["person"]
        a,s=people[k],audit[k]
        assert a[2]==b["grave"] and b["year_ce"]=="1348"
        assert a[4]==a[10]==a[16]=="YES" and a[17][0]==s["sex_call"]
        assert float(b["first_base_ct_pct"])==float(s["ct_5p_pos1_pct"])
        def value(j):
            return float(a[j].strip().replace(",","."))
        assert min(value(5),value(11))>=5 and value(12)>.95
        results.append(dict(person=k,group=b["group"],grave=b["grave"],date="July 1348 CE",
                            build="GRCh37",source_pass=a[16],capture_ct_pct=value(11),
                            shotgun_ct_pct=value(5),read_ct_pct=b["first_base_ct_pct"],
                            mt_match=value(12),mt_low=value(13),mt_high=value(14),sites=b["sites"]))
    assert set(ALL)=={r["person"] for r in results}
    write("burials",results)
    manifest.append(record(geo,"GSE21478 sample metadata","GEO GSE21478, sample annotations"))
    labels=[dict(sample=r["sample_id"],accession=r["geo_accession"],region=r["region"])
            for r in read(geo) if r["population"]=="Sephardic Jews"]
    assert len(labels)==19 and sum(r["sample"].endswith("bul") for r in labels)==8
    write("labels",labels)
    if (OUT/"search_inputs.tsv").exists():
        manifest+=rows("search_inputs")
    if (OUT/"regional_inputs.tsv").exists():
        manifest+=rows("regional_inputs")
    write("inputs",manifest)
    print("Rechecked seven burials and 19 Sephardic sample labels.")


if __name__=="__main__":
    p=ArgumentParser(description=__doc__)
    p.add_argument("--supplement",type=Path,default=ARCH/"work/pallares2026_s1.bin")
    p.add_argument("--geo",type=Path,required=True)
    audit(**vars(p.parse_args()))
