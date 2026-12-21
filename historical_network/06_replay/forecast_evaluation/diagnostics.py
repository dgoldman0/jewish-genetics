"""Recount the registered pairs and separately apply the primary study's density audit."""
import ast
from collections import Counter, defaultdict
from decimal import Decimal as D
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from study import ROOT, OUT as LOCKED, digest, read, require, save
sys.path.insert(0, str(ROOT))
from study_paths import original, registered_metadata

OUT = HERE/"outputs"
PRIMARY = ROOT/"medieval_jewish_kinship"
DATA = PRIMARY/"outputs"
DENSITY = PRIMARY/"stage4b_density_audit_and_fig7.py"
RELEASE = "85814c53e0cf41342a68e2c774718d715dcb1b6f"
DIRECT = "16ee8b74c57b145b2a55f14ba69017844212d410"
UPDATED = "12045766b35d763793158da10ec7e9a5f0942fee"
SCORER = "37ec2e971caf2013767b5cd72e98556f5f8672a6"


def inputs():
    accessions = sorted({r["study"] for r in read(DATA/"stage4b_inputs.tsv")})
    studies = ", ".join(accessions)
    medieval = "PRJEB107193, PRJEB53475, PRJEB106907, PRJEB55223, AADR v66.p1 GRCh37 doi:10.7910/DVN/FFIDCW"
    for rev, role, accession, files in [
        (DIRECT, "fixed", medieval, ["people", "screen_lock", "forecast_fixed"]),
        (UPDATED, "updated", medieval, ["replay_lock", "forecast_updated"]),
        ("3e4a2b1d0dfdd4036fa3df142b5742e0654bb48b", "rank changes", medieval, ["forecast_changes"]),
        (SCORER, "registered code", "Medieval replay", [HERE.parent/name for name in
            ("score_forecast.py", "audit.py", "study.py", "DESIGN.md")]),
        (RELEASE, "outcomes", studies + ", " + medieval, [DATA/("stage4b_"+name+".tsv") for name in
            ("imputation_qc","cross_era_pairs","tracts_verified","inputs")]),
        (RELEASE, "outcome audit", studies, [DENSITY, DATA/"stage4b_clean_density_audit.tsv"])]:
        for name in files:
            path = name if isinstance(name, Path) else LOCKED/(name+".tsv")
            size, checksum = registered_metadata(path)
            yield dict(role=role, source=original(path.relative_to(ROOT)), revision=rev, accession=accession,
                       size_bytes=size, sha256=checksum)


def intervals():
    # Read the published GRCh37 limits without executing the plotting script.
    nodes = ast.parse(DENSITY.read_text()).body
    limits, = [ast.literal_eval(n.value) for n in nodes if isinstance(n, ast.Assign)
               and n.targets[0].id == "CENTROMERES_GRCH37"]
    require(set(limits)==set(range(1,23)), "centromere map")
    rows = []
    for r in read(DATA/"stage4b_tracts_verified.tsv"):
        if r["pair_type"] != "CROSS_ERA" or r["iid2"] == "I14852.AG":
            continue
        ch, left, right = (int(r[k]) for k in ("ch","StartBP","EndBP"))
        a,b = limits[ch]
        spans = [(a-2000000,b+2000000)]
        if ch == 6:
            spans.append((25000000,35000000))
        if ch == 8:
            spans.append((7000000,13000000))
        masked = any(left <= y and right >= x for x,y in spans)
        size = D(r["length_cm"])
        density = D(r["length"])/size
        tv = int(r["raw_n_in_tv"]) >= 6 and D(r["raw_rat_tv"] or "NaN").is_finite()
        rows.append(dict(older=r["iid1"], medieval=r["iid2"], chrom=ch, start_bp=left, end_bp=right,
                         start_cm=100*D(r["StartM"]), end_cm=100*D(r["EndM"]), length_cm=size,
                         raw=int(r["raw_verified"]=="True"), markers_per_cm=round(density,2),
                         masked=int(masked), clean=int(density>=220 and not masked),
                         tv_sites=r["raw_n_in_tv"], tv_ratio=r["raw_rat_tv"] or "NA",
                         tv_measured=int(tv), tv_pass=int(tv and D(r["raw_rat_tv"]) < 1)))
    audit = [r for r in read(DATA/"stage4b_clean_density_audit.tsv") if r["section"]=="CROSS_ERA_FUNNEL"]
    for ref, subset in zip(audit, (rows, [s for s in rows if s["clean"]]), strict=True):
        require((len(subset), sum(s["raw"] for s in subset), sum(s["length_cm"]>=8 for s in subset)) ==
                (int(ref["n_tracts"]), int(ref["n_pass"]), int(ref["extra"].split(",")[0].split("=")[1])),
                "density audit")
    return rows


def analyse(folder):
    save(folder,"inputs",inputs())
    roster = read(LOCKED/"people.tsv")
    medieval = {p["person"]:p for p in roster if p["panel"]=="medieval"}
    older = {p["person"]:p for p in roster if p["panel"]=="older"}
    qc = {r["genetic_id"]:r for r in read(DATA/"stage4b_imputation_qc.tsv")}
    eligible = {p for p in older if qc[p]["pass_cov_gate"]=="True"}
    require(set(older)==set(qc) and len(eligible)==16 and len(medieval)==26, "eligibility")
    stats = defaultdict(Counter)
    by_pair = defaultdict(list)
    for r in intervals():
        scope = ("eligible" if r["older"] in eligible else "low_older",
                 "eligible" if r["medieval"] in medieval else "low_medieval")
        g = stats[scope]
        g["segments"] += 1
        g["raw"] += r["raw"]
        g["clean"] += r["clean"]
        g["both"] += r["clean"] and r["raw"]
        if scope == ("eligible","eligible") and r["raw"]:
            by_pair[r["older"],r["medieval"]].append(r)
    save(folder,"coverage",[dict(older_quality=a, medieval_quality=b, **s) for (a,b),s in sorted(stats.items())])

    ranks = {m:{(r["older"],r["medieval"]):r for r in read(LOCKED/("forecast_"+m+".tsv"))}
             for m in ("fixed","updated")}
    def common(seg, pred):
        if seg["chrom"]!=int(pred["chrom"]):
            return D(0)
        return max(D(0), min(seg["end_cm"],D(pred["end_cm"]))-max(seg["start_cm"],D(pred["start_cm"])))

    details, changes, segments = [], [], []
    for o in sorted(eligible):
        for m in sorted(medieval):
            key = o,m
            before, after = (ranks[v][key] for v in ("fixed","updated"))
            predictions = {}
            for model, r in (("fixed",before), ("updated",after)):
                for k in ("rank","chrom","start_cm","end_cm"):
                    predictions[model+"_"+k] = r[k]
            measurements = by_pair[key]
            for s in measurements:
                segments.append(dict(**s, **predictions, partner=after["partner"],
                                     fixed_common=round(common(s,before),6),
                                     updated_common=round(common(s,after),6)))
            if min(int(before["rank"]),int(after["rank"])) <= 3:
                where = ("added" if int(before["rank"])>3 else "removed" if int(after["rank"])>3 else "shared")
                changes.append(dict(older=o, medieval=m, membership=where, **predictions,
                                    max_raw_cm=max((s["length_cm"] for s in measurements),default="none"),
                                    max_clean_raw_cm=max((s["length_cm"] for s in measurements if s["clean"]),
                                                         default="none")))
            for cm in (8,6):
                for model in ranks:
                    r = ranks[model][key]
                    for tier in ("registered","density"):
                        hits = [s for s in measurements if s["length_cm"]>=cm and (tier=="registered" or s["clean"])]
                        located = [s for s in hits if common(s,r)>=4]
                        details.append(dict(tier=tier, cm=cm, forecast=model, older=o, medieval=m,
                                            rank=int(r["rank"]), cross_library=int(medieval[m]["direct"]!=m),
                                            hit=int(bool(hits)), overlap=int(bool(located)),
                                            tv_measured=int(any(s["tv_measured"] for s in hits)),
                                            tv_pass=int(any(s["tv_pass"] for s in hits)),
                                            both=int(any(s["tv_pass"] for s in located))))
    save(folder,"segments",segments)
    save(folder,"shortlists",changes)
    result = []
    for tier in ("registered","density"):
        for cm in (8,6):
            for model in ranks:
                for n in (3,26):
                    data = [s for s in details if s["tier"]==tier and s["forecast"]==model
                            and s["cm"]==cm and s["rank"]<=n]
                    totals = {k:sum(s[k] for s in data) for k in ("hit","overlap","tv_measured","tv_pass","both")}
                    result.append(dict(tier=tier,cm=cm,forecast=model,n=n,pairs=len(data),**totals,
                                       hit_rate=round(totals["hit"]/len(data),8)))
    save(folder,"counts",result)
    return details


if __name__ == "__main__":
    analyse(OUT)
