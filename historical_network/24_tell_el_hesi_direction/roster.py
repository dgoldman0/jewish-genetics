"""Rebuild eligibility and count distinct, previously called chromosomes per person."""
import csv
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
S22 = HERE.parent / "22_levant_medieval_jewish_geva" / "outputs"
PEOPLE = ROOT / "eastern_mediterranean/02_historical_search/outputs/people.tsv"
MANIFEST = ROOT / "tarrega_erfurt_kinship/03_diploid_imputation_ancibd/ena_manifest.tsv"
SOURCE = ROOT.parent / "adna-cross-site-kinship/52_levant_palestinian_mesoscale/outputs/stage2_provenance.tsv"
EAST = ["R12229.SG", "R3473.SG", "R3359.SG", "syr013.SG", "R3361.SG", "SI-45.SG",
        "I11094.AG", "I11095.AG"]
REMAP = {f"{x}.AG":f"{x}.SG" for x in ("I14738", "I14740", "I14847")}


def rows(path):
    with path.open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


def save(name, data):
    path = HERE / "outputs" / (name+".tsv")
    path.parent.mkdir(exist_ok=True)
    with path.open("w", newline="") as f:
        writer = csv.DictWriter(f, list(data[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(data)


def main():
    qc = {x["sample_id"]:x for x in rows(S22 / "stage1_sample_qc.tsv")}
    west = [who for who,q in qc.items() if q["group"].split("_")[0] in ("Erfurt","Tarrega","Norwich")
            and q["high_cov_ge70"] == "1" and q["is_replicate"] == "0"]
    assert len(west) == 27 and set(west).isdisjoint(EAST)
    people = {s["id"]:s for s in rows(PEOPLE)}
    public = {s["genetic_id"]:s["study_accession"]+"/"+s["run_accession"] for s in rows(SOURCE)}
    for s in rows(MANIFEST):
        if s["sample_id"] in west:
            name = s["sample_id"]
            run = s["study_accession"]+"/"+s["run_accession"]
            public[name] = public[name]+","+run if name in public else run
    public.update({"SI-45.SG":"ERP114192/ERR3210452"})
    fields = "site full_date assay build release damage mt x hapcon warning review exclude family accession publication".split()
    table = []
    for who in west + EAST:
        raw = REMAP.get(who, who)
        meta = people[raw]
        role = ("western" if who in west else "sister" if who == "I11094.AG" else
                "focal" if who == "I11095.AG" else "Sidon" if who == "SI-45.SG" else "eastern")
        run = "PRJEB55223" if who.startswith("SB") else public[who]
        table.append(dict(sample=who, roster_id=raw, role=role, public_series_or_run=run,
                          gp99=qc[who]["aut_gp99_frac"] if who in qc else "NA",
                          **{k:meta[k] for k in fields}))
    save("samples",table)
    segments = [s for s in rows(S22 / "stage1_levant_mj35_segments.tsv")
                if s["levant_id"] == "I11095.AG" and s["mj_id"] in west
                and s["both_high_cov"] == s["euchromatic_clean"] == "1"
                and s["mj_is_replicate"] == "0" and float(s["length_cm"]) >= 4]
    counts = []
    for threshold in (150,220):
        for who in west:
            hit = [s for s in segments if s["mj_id"] == who and float(s["snps_per_cm"]) >= threshold]
            chrom = sorted({int(s["chrom"]) for s in hit})
            counts.append(dict(western=who, markers_per_cm=threshold, segments=len(hit), n_chrom=len(chrom),
                               chromosomes=",".join(map(str,chrom)) or "none"))
        print(threshold,sum(int(x["n_chrom"]>=2) for x in counts if x["markers_per_cm"]==threshold),len(west))
    save("recurrence",counts)


if __name__ == "__main__":
    main()
