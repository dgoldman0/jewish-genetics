"""Freeze the dated search roster, comparison pools and study inputs."""
from pathlib import Path
from math import isfinite, log2
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from study_paths import current, original, registered_metadata

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
OUT = HERE / "outputs"
METHOD = ROOT / "historical_network/05_discovery"
sys.path.insert(0, str(METHOD))
from records import Registry, inputs, read, save, require, pair, digest, restricted

ORIGINS = {"D": ("I26709.AG",), "V": ("VEN015.AG",), "M": ("I14820.AG", "I14844.AG")}
STARTS = tuple(a for xs in ORIGINS.values() for a in xs)
HVAR = ("I33886.TW", "I33888.TW", "I33810.TW")
CHECKS = [(HVAR[0], b) for b in HVAR[1:]]
EXTRA = {
    "identity": "diaspora_survey/outputs/raw_identity.tsv",
    "dates": "diaspora_survey/outputs/dates.tsv",
    "survey": "diaspora_survey/outputs/people.tsv",
    "burials": "eastern_mediterranean/12_dobric_marmara/outputs/people.tsv",
    "venosa": "eastern_mediterranean/13_dobric_links/outputs/context.tsv",
    "profiles": "eastern_mediterranean/11_marmara_network/outputs/network.tsv",
    "edges": "historical_network/10_network_update/network/admitted.tsv",
    **{"base_"+k: "historical_network/06_replay/outputs/"+k+".tsv" for k in ("people","check","audit")},
    "design": str((HERE/"DESIGN.md").relative_to(ROOT)),
    "sensitivity": str((HERE/"SENSITIVITY.md").relative_to(ROOT)),
    "common": str((HERE/"COMMON.md").relative_to(ROOT)),
    "recurring": "diaspora_survey/outputs/recurring.tsv",
    "original_locus": "eastern_mediterranean/13_dobric_links/outputs/outward.tsv",
    "ancestry": "medieval_jewish_kinship/outputs/stage4a_ancestry_profile.tsv",
    "discovery_inputs": str((METHOD/"outputs/inputs.tsv").relative_to(ROOT)),
    **{f: str((METHOD/(f+".py")).relative_to(ROOT)) for f in ("records","measure","discovery")},
}


def extra(name):
    return read(ROOT/EXTRA[name])


def saved(name, folder=OUT):
    return read(folder/(name+".tsv"))


def registry(starts=STARTS):
    tables, _ = inputs(dated=True)
    return Registry(tables, {a: {18} for a in starts})


def holds(reg):
    duplicates = {r["a"] if r["a"].startswith("OLV") else r["b"] for r in extra("identity")}
    dates = {r["master_id"] for r in extra("dates") if r["timing"] == "unresolved"}
    return {i: "repeat" if r["master_id"] in duplicates else
            "date" if r["master_id"] in dates else
            "damage" if restricted(i) else "none" for i, r in reg.record.items()}


def pools(reg, out):
    status = holds(reg)
    p = reg.people
    selected = {}
    rows = []
    for branch, origins in ORIGINS.items():
        ranking = []
        for b, t in p.items():
            if b in STARTS or status[b] != "none" or t["assay"] != "1240k":
                continue
            delta = []
            for a in origins:
                q = p[a]
                km = reg.geography(a,b)[1]
                years = abs(reg.gap(a,b))
                ratio = int(t["snps1240k"])/int(q["snps1240k"])
                if (q["country"] != t["country"] or not isfinite(km) or km > 700
                        or years > 300 or ratio < .45):
                    break
                delta.append((years/200)**2+(km/350)**2+(log2(ratio)/.5)**2)
            if len(delta) == len(origins):
                ranking.append((sum(delta)/len(delta), b))
        pool = list(origins)
        for d, b in sorted(ranking):
            if any(pair(b, a) in reg.known for a in set(STARTS) | set(pool)):
                continue
            pool.append(b)
            if len(pool) == len(origins)+10:
                break
        require(len(pool) == len(origins)+10, branch)
        selected[branch] = pool
        distance = {i:d for d,i in ranking}
        for i in pool:
            q = p[i]
            rows.append(dict(branch=branch, origin=int(i in origins), id=i,
                             distance2=round(distance.get(i, 0.),6),
                             km_max=round(max(reg.geography(a,i)[1] for a in origins),2),
                             **{k:q[k] for k in ("country","site","mean_ce","full_date","assay",
                                                "snps1240k","source","review")}))
    save(out,"pools",rows)
    return selected


def prepare(out):
    out.mkdir(exist_ok=True,parents=True)
    manifest = [row for row in read(METHOD/"outputs/inputs.tsv") if row["key"] != "focal_paths"]
    for k, filename in EXTRA.items():
        size, sha = registered_metadata(ROOT/filename)
        manifest.append(dict(key=k, location="repo", source=original(filename), accession="jewish-genetics",
                             size_bytes=size, sha256=sha))
    for name,size,sha in (
        ("PMC6506814.1.xml",91745,"7a5debb9de77915db7a5d27eced43c0aac33c1272ed57162445cba72cc89c3b7"),
        ("mmc1.pdf",2085051,"bd1e7dee6bcd34003772afdfe771b417457f1553495dbf5c1be1fadf88fde00f")):
        manifest.append(dict(key=name, location="publication",
                             source="https://pmc-oa-opendata.s3.amazonaws.com/PMC6506814.1/"+name,
                             accession="10.1016/j.ajhg.2019.03.015 ERP114192",size_bytes=size,sha256=sha))
    manifest.append(dict(key="balkans.xlsx", location="publication",
                         source="https://pmc-oa-opendata.s3.amazonaws.com/PMC10752003.1/NIHMS1944038-supplement-Data_S2.xlsx",
                         accession="10.1016/j.cell.2023.10.018 PRJEB66422",size_bytes=343436,
                         sha256="0e9b6176057a4dfdb9f86282a9b82fed0bb57fdabb2425d1c1eb486d6fbd432c"))
    save(out,"inputs",manifest)
    r = registry()
    require(len(r.pairs)==13493 and len(r.people)==5137,"search denominator")
    require(all(r.people[i]["assay"]=="1240k" for i in STARTS),"origin assay")
    pools(r,out)


def validate(cache=None):
    for m in saved("inputs"):
        if m["location"] in ("method","publication") or (cache is None and m["location"]=="cache"):
            continue
        p = cache/m["source"] if m["location"]=="cache" else ROOT/current(m["source"])
        require(registered_metadata(p)==(int(m["size_bytes"]), m["sha256"]),m["key"])


if __name__ == "__main__":
    prepare(OUT)
    validate()
