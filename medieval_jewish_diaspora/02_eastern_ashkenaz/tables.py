"""Compact records shared by the Erfurt analysis and the offline verifier."""
import csv
from hashlib import sha256
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
OUT = HERE / "outputs"
D = ROOT / "medieval_tsarfat/02_diaspora_ibd_and_european_source"
K = ROOT / "tarrega_erfurt_kinship"
Q = K / "04_medieval_jewish_strata/outputs"
A = K / "06_historical_archival_cross_check"
DATES = K / "05_norwich_network_dates_diaspora/outputs/dates_v4010_results.tsv"
EU, ME, PL = "Knaan_ErfEU", "Ashkenaz_ErfME", "Poland_EarlySlav_SG"
PAIRS = ("I14738", "I14740", "I14847")
REFS = ("Mbuti", "Karitiana", "Papuan", "Yoruba")
SIZES = {EU: 11, ME: 12, PL: 30, "Han": 12, "Mbuti": 11, "Karitiana": 12, "Papuan": 12, "Yoruba": 12}
AADR = "AADR v66.p1 2M, GRCh37"
FILES = {D / "outputs/aadr_europe_source_roster.tsv": AADR, D / "outputs/inputs.tsv": AADR,
         A / "outputs/inputs.tsv": "10.1016/j.cell.2022.11.002 Data S1 and S2 checksums",
         Q / "aadr_source_roster.tsv": AADR, Q / "qpadm_models.tsv": AADR + " | ADMIXTOOLS 8.0.2",
         A / "outputs/erfurt_bioarchaeology_isotopes.tsv": "10.1016/j.cell.2022.11.002 Data S2",
         DATES: AADR + " | DATES v4010"}


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


def write(name, rows):
    with (OUT / (name + ".tsv")).open("w") as f:
        w = csv.DictWriter(f, list(rows[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def record(name, accession, data):
    return dict(source=name, accession=accession, size_bytes=len(data), sha256=sha256(data).hexdigest())


def audit_models():
    """Pair complete source sets across marker modes. Keep rotating designs distinct."""
    targets = ("Erfurt_EU", "Erfurt_ME_core", "Erfurt_EU_AG_3", "Erfurt_EU_SG_3")
    grid = {}
    for r in read(Q / "qpadm_models.tsv"):
        if r["target"] not in targets:
            continue
        src = r["sources"].split(",")
        rotating = r["model_name"].startswith("CORE_rot")
        han = "Han" in src
        right = "deep16+unused" if rotating else "deep15" if han else "deep16"
        assert int(r["n_right"]) == (21 - len(src) if rotating else 16 - int(han))
        key = (r["target"], r["model_name"], r["sources"], r["allsnps"], right, r["n_right"], han)
        sub = grid.setdefault(key, {})
        assert r["snp_mode"] not in sub
        sub[r["snp_mode"]] = r
    rows = []
    for key, pair in grid.items():
        row = dict(zip(("target", "model", "sources", "allsnps", "references", "n_right", "uses_han"), key))
        both = True
        for mode in ("all", "tv"):
            r = pair[mode]
            for field in ("job_id", "p_value", "feasible", "weights", "ses"):
                row[mode + "_" + field] = r[field] or "NA"
            ok = r["feasible"] == "True" and float(r["p_value"]) >= .05
            row[mode + "_passes"] = ok
            both &= ok
        row["both_pass"] = both
        rows.append(row)
    write("model_pairs", rows)
    counts = []
    for t in targets:
        for han in (False, True):
            part = [r for r in rows if r["target"] == t and r["uses_han"] == han]
            counts.append(dict(target=t, uses_han=han, designs=len(part),
                               **{k: sum(r[k] for r in part) for k in ("all_passes","tv_passes","both_pass")}))
    write("model_counts", counts)
    write("conditional_dates", [{k: r[k] for k in ("run_id","source1","source2","mean_gen","se_gen",
          "est_year_ce","ci95_lo_ce","ci95_hi_ce")} for r in read(DATES) if r["run_id"].startswith("ErfEU_Han")])
