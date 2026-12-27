"""Run the packaged regional search on each public panel with its own evidence."""
import csv
import hashlib
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
OUT = HERE/"outputs"
CAT = ROOT.parent/"genetic-networks/current"
SURVEY = ROOT/"historical_network/22_levant_medieval_jewish_geva/outputs"
GND = ROOT.parent/"genetic-network-discovery"
sys.path.insert(0,str(GND))
from genetic_network import loci

REGION = 6, 100403515, 106369045
PANELS = {"merged": ("merged.jsonl","context/merged/pedigrees.jsonl"),
          "jewish-exploratory": ("alternatives/jewish-exploratory.jsonl","context/jewish/exploratory.jsonl"),
          "levant_modern": ("alternatives/levant_modern.jsonl","context/levant_modern/pedigrees.jsonl")}


def save(name, rows):
    with (OUT/(name+".tsv")).open("w") as f:
        w = csv.DictWriter(f, list(rows[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def provenance(path):
    return dict(input=str(path.relative_to(ROOT.parent)), source="Public network inventory",
                bytes=path.stat().st_size, sha256=hashlib.sha256(path.read_bytes()).hexdigest())


def screens(panel, inputs):
    result = []
    for table, left, right, prefix in [("carriers", "levant_anchor", "carrier_id", "ancibd_"),
                                        ("mj_extensions", "mj1", "mj2", "")]:
        path = SURVEY/f"stage1_cluster_{table}.tsv"
        inputs.append(provenance(path))
        with path.open() as f:
            for r in csv.DictReader(f,delimiter="\t"):
                if r["cluster_id"]=="CL06_R3359_100Mb":
                    first,last,c,d = (r[prefix+k] for k in ("start_bp","end_bp","start_cm","end_cm"))
                    a,b = r[left],r[right]
                    result.append(dict(release=panel.digest, build="GRCh37", source="survey22_ch6_ancibd",
                                       a=a,b=b,span=[6,int(first),int(last),c,d],ref=r["cluster_id"]+"/"+a+"_"+b))
    assert len(result)==3
    return result


def main():
    OUT.mkdir(exist_ok=True)
    inputs, overview, spans = [provenance(Path(loci.__file__))], [], []
    for name,(net,evidence) in PANELS.items():
        inputs.extend([provenance(CAT/net), provenance(CAT/evidence)])
        panel = loci.Panel.read(CAT/net)
        records = loci._read(CAT/evidence)
        extra = screens(panel,inputs) if name=="merged" else []
        refs = []
        for independent in (False,True):
            result = loci.report(panel,records=records,screens=extra,region=REGION,independent=independent)
            pairs = [r for r in result["loci"][0] if r["size"]==2]
            refs.append({(r["source"],ref[2]) for r in pairs for ref in json.loads(r["references"])})
            overview.append(dict(panel=name, **result["summary"][0][0],
                                 pair_screens=sum(r["basis"]!="measured" for r in pairs)))
        assert refs[1] <= refs[0]
        for r in result["intervals"][0]:
            if r["chrom"]==6 and r["start_bp"]<=REGION[2] and r["end_bp"]>=REGION[1]:
                key = r["source"],r["ref"]
                spans.append(dict(panel=name,**r,eligible=int(key in refs[0]),
                                  independent=int(key in refs[1])))
    save("catalog_inputs",inputs)
    save("network",overview)
    save("intervals",spans)


if __name__=="__main__":
    main()
