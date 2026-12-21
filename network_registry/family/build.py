"""Reconcile public, previously reviewed observations without changing measurement panels."""
import sys
import argparse
import csv
import hashlib
import io
import json
from collections import Counter, defaultdict
from decimal import Decimal
from itertools import product
from pathlib import Path
from subprocess import check_output

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from study_paths import current

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
OUT = HERE / "outputs"
REV = "b033a3375e61f536a7e71003291f9a9cdff5eeb0"
MP = "modern_placement/"
EM = "eastern_mediterranean/"
MK = "medieval_jewish_kinship/outputs/"
DS = "diaspora_survey/outputs/"
BASE = MP + "10_network_update/network/"
EAST = EM + "04_erfurt_connections/outputs/"
SIX = EM + "17_qed7_six_runs/outputs/"
PANELS = {"main": "panel.jsonl", "exploratory": "exploratory.jsonl"}
CONTEXT = {"main": "pedigrees.jsonl", "exploratory": "exploratory.jsonl"}
NA = "NA"
QED = ("I14741.AG.TW", "QED-7.SG")


def check(ok, message):
    if not ok:
        raise ValueError(message)


def sha(data):
    return hashlib.sha256(data).hexdigest()


def read(data):
    return list(csv.DictReader(io.StringIO(data.decode()), delimiter="\t", strict=True))


def tsv(rows):
    stream = io.StringIO()
    writer = csv.DictWriter(stream, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    return stream.getvalue().encode()


def lines(rows):
    return "".join(json.dumps(r, ensure_ascii=False, sort_keys=True, separators=(",", ":"),
                              allow_nan=False) + "\n" for r in rows).encode()


def unique(rows, *keys):
    result = {}
    for r in rows:
        key = r[keys[0]] if len(keys) == 1 else tuple(r[k] for k in keys)
        check(key not in result, ("duplicate", key))
        result[key] = r
    return result


def pair(a, b):
    check(a != b, "self pair")
    return tuple(sorted((a, b)))


class Sources:
    def __init__(self):
        self.inputs = {}
        self.pins = {Path(r["source"]).name: r for r in self.table(BASE + "inputs.tsv")
                     if r["source"].endswith(".jsonl")}
        self.comparison = unique(self.table(BASE + "comparison.tsv"), "scenario")
        for name, file in PANELS.items():
            p = self.pins[file]
            check(p["sha256"] == self.comparison[name]["release"], name)
            self.inputs[p["source"]] = dict(repository=p["repository"], revision=p["revision"],
                file=p["source"], accession="GRCh37 public panel", bytes=p["bytes"], sha256=p["sha256"])

    def table(self, path, accession="public study output"):
        data = (ROOT / current(path)).read_bytes()
        self.inputs[path] = dict(repository="jewish-genetics", revision=REV, file=path,
                                 accession=accession, bytes=len(data), sha256=sha(data))
        return read(data)

    def panels(self, tool):
        result = {}
        for name, file in PANELS.items():
            p = self.pins[file]
            data = check_output(["git", "-C", tool, "show", p["revision"] + ":" + p["source"]])
            check(sha(data) == p["sha256"] and len(data) == int(p["bytes"]), p["source"])
            rows = [json.loads(r) for r in data.splitlines()]
            check(lines(rows) == data and rows[0]["build"] == "GRCh37" and
                  rows[0]["min_cm"] == "4" and rows[0]["schema"] == 1, name)
            result[name] = rows
        for kind in ("person", "participant", "entry", "proposal"):
            check([r for r in result["main"] if r["kind"] == kind] ==
                  [r for r in result["exploratory"] if r["kind"] == kind], kind)
        return result


def projection(panels):
    """Retain just enough public panel data to recheck the analysis in a single checkout."""
    people = unique([r for r in panels["main"] if r["kind"] == "person"], "id")
    roster = []
    for who, r in sorted(people.items()):
        check(r["reserved"] is False, who)
        roster.append(dict(id=who, root=int(r["root"])))
    links = {k: unique([r for r in rows if r["kind"] == "link"], "ref")
             for k, rows in panels.items()}
    check(links["main"].items() <= links["exploratory"].items(), "non-nested releases")
    measures = []
    for ref, r in sorted(links["exploratory"].items()):
        c, lo, hi, x, y = r["span"]
        measures.append(dict(ref=ref, a=r["a"], b=r["b"], chrom=c, start_bp=lo, end_bp=hi,
                             start_cm=x, end_cm=y, main=int(ref in links["main"])))
    return {"members.tsv": tsv(roster), "measurements.tsv": tsv(measures)}


def profiles(src, members, panels):
    hist = unique(src.table(MK + "historical_roster.tsv",
                  "AADR v66.p1 doi:10.7910/DVN/FFIDCW, PRJEB107193, PRJEB53475, PRJEB106907"),
                  "genetic_id")
    quality = unique(src.table(MP + "04_backward/outputs/quality.tsv"), "id")
    survey = unique(src.table(DS + "people.tsv"), "genetic_id")
    out, births = [], []
    natural = {r["id"]: r for r in panels["main"] if r["kind"] == "person"} if panels else {}
    for who, row in sorted(members.items()):
        h, q = hist[who], quality[who]
        check(h["assessment"].lower() == q["release"].lower() == "pass" and
              q["exclude"] == "none" and q["build"] == "GRCh37", who)
        meta = dict(site=h["locality"], mean_ce=h["date_ce"], date=h["full_date"],
                    assay=h["data_type"], review=q["review"])
        check(all(meta[k] == q[v] for k,v in (("site","site"),("mean_ce","mean_ce"),
              ("date","full_date"),("assay","assay"))), who)
        if panels:
            check(meta.items() <= natural[who].items(), ("panel profile", who))
        if who in survey:
            check(survey[who]["master_id"] == h["master_id"], who)
        sex = h["sex"] if h["sex"] in ("M","F") else "?"
        source = q["source"] if q["source"] != ".." else "AADR v66.p1 doi:10.7910/DVN/FFIDCW"
        out.append(dict(id=who, master_id=h["master_id"], skeletal_code=h["skeletal_code"],
                        root=row["root"], sex=sex, **meta, build=q["build"], source=source,
                        publication=h["pub"], damage=q["damage"], mt=q["mt"], x=q["x"],
                        hapcon=q["hapcon"], warning=q["warning"]))
        if row["root"] == "1":
            s = survey[who]
            check(s["date_check"] == "ok" and s["full_date"] == meta["date"] and
                  s["anchor"] in {"Erfurt","Tarrega"} and sex == s["sex"], who)
            early, late = int(s["lo"]), int(s["hi"])
            if s["anchor"] == "Erfurt":
                late = min(1349, late)
                label = "AADR v66.p1 burial bounds through 1349"
            else:
                check(early == late == 1348, who)
                label = "PRJEB107193 burial in 1348"
            check(early <= late, who)
            births.append(dict(kind="birth", person=who, early=early-100, late=late, sex=sex,
                               source=label + ", possible age 0 to 100"))
    master = {r["master_id"]: r["id"] for r in out}
    check(len(master) == len(out) and not set(master) & {"", "..", "NA"}, "duplicate or missing master")
    for r in src.table(DS + "raw_identity.tsv"):
        check(not {r["a"], r["b"]} & master.keys(), "identity review")
    for r in src.table(MP + "05_discovery/outputs/duplicates.tsv"):
        check(r["second"] not in members, "secondary assay")
    return out, births, master, hist


def annotations(master, hist):
    witnesses = defaultdict(set)
    for who in master.values():
        for item in hist[who]["aadr_family_rel"].split(","):
            if item in ("..", "n/a", ""):
                continue
            label, a, b = item.split(":")
            if a in master and b in master:
                witnesses[label, master[a], master[b]].add(who)
    result = {}
    for (label, a, b), ids in sorted(witnesses.items()):
        p = pair(a,b)
        check(ids == set(p), ("one-sided annotation", p))
        parent = "unknown"
        if label in ("1.0d daughter-father", "1.0d mother-son", "1.0d mother-daughter",
                     "1.0d father-daughter"):
            roles = label.split()[1].split("-")
            for role, who in zip(roles,(a,b),strict=True):
                check(hist[who]["sex"] == ("F" if role in {"mother","daughter"} else "M"), p)
                if role in {"father","mother"}:
                    parent = who
        check(p not in result or result[p] == (label,parent), ("conflicting labels", p))
        result[p] = label, parent
    return result


def genome(src, members, master):
    """Preserve the decision field of each screen, including score-only and flagged pairs."""
    calls = defaultdict(dict)
    trials = src.table(MP + "05_discovery/outputs/audits.tsv")
    reduced = {(r["start"],r["other"]):r["support"] for r in trials if r["panel"] == "held"}
    for r in trials:
        a,b = r["start"],r["other"]
        if r["panel"] != "full" or r["support"] == "none" or not {a,b} <= members.keys():
            continue
        check(r["support"] in ("score","segment") and r["flags"] in ("none","time")
              and float(r["tv_r"]) >= 0.62, ("check flags",a,b))
        calls[pair(a,b)]["dated"] = (r["support"],r["all_n"],r["tv_n"],
                                       reduced.get((a,b),"unfitted"), r["flags"])
    for r in src.table(EM + "02_historical_search/outputs/wide/pairs.tsv"):
        a,b = r["id1"],r["id2"]
        if r["trigger"] == "1" and {a,b} <= members.keys():
            check(r["evidence"] != "check_identity", (a,b))
            calls[pair(a,b)]["eastern"] = (r["evidence"],r["all_n"],r["tv_n"])
    recurring = {pair(r["a"],r["b"]) for r in src.table(DS+"recurring.tsv")}
    for r in src.table(DS + "evidence.tsv"):
        a,b = r["a"],r["b"]
        if r["panel"] == "all" and r["trigger"] == "1" and {a,b} <= master.keys():
            check(r["reason"] == "scored" and r["original"] != "check_identity", (a,b))
            status = "stable" if pair(a,b) in recurring else r["original"]
            calls[pair(master[a],master[b])]["survey"] = (status,r["overlap"],r["tv"])
    return calls


def read_support(src, members):
    """Reconcile the primary report's autosomal checks. Never borrow chrX evidence."""
    intervals = defaultdict(dict)
    for r in src.table(MK + "stage3b_bam_damage_ibs0_audit.tsv",
                       "PRJEB107193, PRJEB53475, PRJEB106907"):
        a,b = r["iid1"], r["iid2"]
        if (r["domain"] == "AUT" and r["metric_type"] == "READ_P0" and
                r["stratum"] in {"ALL_TRIM2","ALL_TRIM2_TV"} and {a,b} <= members.keys()):
            intervals[pair(a,b)][r["stratum"]] = r["ratio_in_out"]
    approved = {pair("ROQ2","ROQ13"), pair("I13863.AG.TW","I14851.AG"),
                pair("I14741.AG.TW","I14903.AG"), pair("ROQ7","I14736.AG")}
    check(intervals.keys() == approved and all(len(v) == 2 and all(float(t)<1 for t in v.values())
                                              for v in intervals.values()), "review BAM evidence")
    return intervals


def positions(r):
    return (str(r["chrom"]), r["start_cm"],r["end_cm"])


def reviews(src, panels):
    nominations = unique(src.table(MP+"08_single_seed/outputs/review.tsv"),"recent","earlier","window")
    retired = {(r["origin"],r["target"],*positions(r)): r for r in src.table(BASE+"retired.tsv")}
    direct = {pair(r["id1"],r["id2"]):r for r in src.table(EAST+"direct/pairs.tsv")}
    readback = {(r["west"],r["east"],*positions(r)):r for r in src.table(EAST+"read_review.tsv")}
    local = unique(src.table(SIX+"scores.tsv", "PRJEB31618, PRJEB106907"),"arm","span")
    verdict = unique(src.table(SIX+"interpretation.tsv"),"span")
    proposals = unique(src.table(EM+"15_qed7_erfurt/outputs/proposals.tsv"),"window")
    panel_requests = {}
    if panels:
        for r in panels["main"]:
            if r["kind"] == "proposal" and r["source"] == "08_single_seed":
                c,lo,hi,x,y = r["span"]
                panel_requests[r["origin"],r["target"],str(c),x,y] = (lo,hi,r["seeds"])
    ledger = []
    for r in src.table(EAST+"backward.tsv"):
        a,b,w = r["recent"],r["earlier"],r["window"]
        n = nominations[a,b,w]
        key = a,b,*positions(r)
        check(positions(r) == positions(n) and n["starts"] == r["starts"], w)
        if panels:
            check((key in retired) != (key in panel_requests), ("proposal status",key))
            if key in panel_requests:
                check(panel_requests[key] == (int(n["start_bp"]),int(n["end_bp"]),
                                               n["seeds"].split(",")), key)
        d = direct[pair(a,b)]
        check(d["trigger"] == d["joint"] == r["direct_joint"] == "0", key)
        test, score, summary = "none", NA, "no_joint_segment"
        if key in retired:
            test, summary = "diploid", retired[key]["window_result"]
        elif key in readback:
            test = "targeted_reads"
            score, summary = readback[key]["observed_loglr"], readback[key]["decision"]
        elif (a,b) == QED:
            label = {"W0147":"first","W0148":"second"}[w]
            m = local["primary",label]
            check(all(m[f] == r[f] == proposals[w][f] for f in ("start_cm","end_cm")), w)
            test,score,summary = "six_runs",m["observed"],verdict[label]["outcome"]
        ledger.append(dict(a=a,b=b,window=w,chrom=r["chrom"],start_cm=r["start_cm"],
                           end_cm=r["end_cm"],start_bp=n["start_bp"],end_bp=n["end_bp"],
                           starts=r["starts"],peers=n["usable"],regional_trigger=d["trigger"],
                           regional_joint=d["joint"],follow_up=test,log_lr=score,result=summary,
                           proposal="retired" if key in retired else "pending"))
    windows = [r for r in ledger if (r["a"],r["b"]) == QED]
    core = local["primary","core"]
    result = verdict["core"]
    controls = src.table(SIX+"background.tsv")
    check(len(windows) == 2 and all(r["chrom"] == "3" for r in windows) and
          max(int(r["start_cm"]) for r in windows) == int(core["start_cm"]) and
          min(int(r["end_cm"]) for r in windows) == int(core["end_cm"]) and
          controls[0]["observed"] == core["observed"], "QED intersection")
    check(result["outcome"] == "open" and result["halves"] == "0" and
          result["controls"] == NA, "review changed QED outcome")
    common = dict(a=QED[0],b=QED[1],windows="W0147,W0148",chrom=3,
                  start_cm=core["start_cm"],end_cm=core["end_cm"],sites=core["sites"],
                  log_lr=core["observed"],left_log_lr=local["primary","left"]["observed"],
                  right_log_lr=local["primary","right"]["observed"],
                  tv_log_lr=local["transversions","core"]["observed"],null_ge=core["null_ge"],
                  trials=core["trials"],simulated_sensitivity=result["sensitivity"],
                  controls=len(controls)-1,as_dense=result["control_windows"],
                  stronger_by_null_rank=sum(int(c["background_ge"]) < int(core["null_ge"])
                                            for c in controls[1:]),outcome=result["outcome"])
    return ledger,common


def relationships(src, members, measures, known, calls, reads):
    counts = {k: Counter(pair(r["a"],r["b"]) for r in measures
                        if k == "exploratory" or r["main"] == "1") for k in PANELS}
    roots = {k for k,v in members.items() if v["root"] == "1"}
    old = {pair(r["a"],r["b"]):r for r in src.table(MP+"06_replay/outputs/pairs.tsv")}
    regional = {pair(r["id1"],r["id2"]):r for r in src.table(EAST+"direct/pairs.tsv")}
    records, arms = [], []
    for p in sorted(known.keys() | calls.keys() | reads.keys() | counts["exploratory"].keys()):
        a,b = p
        check(set(p) <= members.keys(), p)
        label,parent = known.get(p,("none","unknown"))
        g = calls.get(p,{})
        dated,_,_,held,flags = g.get("dated",(NA,NA,NA,NA,"none"))
        eastern = g.get("eastern",(NA,))[0]
        survey = g.get("survey",(NA,))[0]
        stable = (eastern == "stable" or survey == "stable" or
                  (dated == held == "segment"))
        main,short = counts["main"][p],counts["exploratory"][p]
        support = stable or p in reads or main > 0 or short > 0
        sources = []
        if p in known:
            sources.append("AADR v66.p1 " + label)
        if p in reads:
            sources.append("medieval_jewish_kinship stage3b autosomal read check")
            if old[p]["check"] != "pass":
                sources.append("06_replay " + old[p]["check"])
        for study, location in (("dated","05_discovery"),("eastern","02_historical_search"),
                                ("survey","diaspora_survey")):
            if study in g:
                sources.append(location+" "+g[study][0])
        if flags == "time":
            check(not (p in known or p in reads or main or short), p)
            evidence = "time_review"
        elif p in known:
            evidence = "recorded" if parent == "unknown" else "parent_child"
        elif p in reads or stable or dated == "segment":
            evidence = "screen_segment"
        elif g:
            evidence = "lead"
        else:
            evidence = "measured_only"
        source = " + ".join(sources) or "10_network_update"
        markers = next((k for k in ("survey","eastern","dated") if k in g), None)
        if evidence not in {"time_review","measured_only"}:
            arms.append(dict(kind="arm",a=a,b=b,evidence=evidence,parent=parent,copy="unknown",
                             detection=None,markers=int(g[markers][1]) if markers else None,source=source))
        gap = abs(Decimal(members[a]["mean_ce"])-Decimal(members[b]["mean_ce"]))
        records.append(dict(a=a,b=b,medieval_starts=len(set(p)&roots),mean_gap_years=gap,
            family=label,parent=parent,
            genome=int(bool(g)),dated=dated,omitted_chromosomes=held,eastern=eastern,survey=survey,
            regional_direct_trigger=regional.get(p,{}).get("trigger",NA),
            marker_source=markers or NA,markers=g[markers][1] if markers else NA,
            transversions=g[markers][2] if markers else NA,
            recurring_screen=int(stable),read_ratio=reads.get(p,{}).get("ALL_TRIM2",NA),
            read_ratio_tv=reads.get(p,{}).get("ALL_TRIM2_TV",NA),
            replay=old.get(p,{}).get("check",NA),main_segments=main,exploratory_segments=short,
            replicated=int(support),evidence=evidence,source=source))
    return records, arms


def overlap(x, y):
    if (x["chrom"] != y["chrom"] or
        min(int(r["end_bp"]) for r in (x,y)) <= max(int(r["start_bp"]) for r in (x,y))):
        return Decimal(0)
    length = min(Decimal(r["end_cm"]) for r in (x,y)) - max(Decimal(r["start_cm"]) for r in (x,y))
    return length if length >= 4 else Decimal(0)


def component(adj, start):
    reached, todo = set(start), list(start)
    while todo:
        for neighbor in adj[todo.pop()] - reached:
            reached.add(neighbor)
            todo.append(neighbor)
    return reached


def compare(src, members, measures, arms, records):
    """Independent undirected search. No historical date ordering or placement inference."""
    stats, hidden = [], []
    roots = {u for u,v in members.items() if v["root"] == "1"}
    for name in PANELS:
        spans = defaultdict(list)
        for r in measures:
            if name == "exploratory" or r["main"] == "1":
                spans[pair(r["a"],r["b"])].append(r)
        extra = {pair(r["a"],r["b"]) for r in arms}
        ref = src.comparison[name]
        check(len(spans) == int(ref["linked_pairs"]) and
              sum(map(len,spans.values())) == int(ref["segments"]), name)
        for mode in ("segments","families"):
            edges = set(spans) if mode == "segments" else set(spans) | extra
            adj = {w:set() for w in members}
            for a,b in edges:
                adj[a].add(b)
                adj[b].add(a)
            reach = component(adj,roots)
            check(QED[1] not in component(adj,[QED[0]]), "unreviewed bridge")
            controls = [r for r in records if r["family"]!="none" and r["medieval_starts"]==2]
            for r in controls:
                a,b = r["a"],r["b"]
                # Removing the outer edge cannot alter the intersection of these two neighbor sets.
                via = sorted(adj[a] & adj[b])
                lengths = [overlap(x,y) for v in via for x,y in product(spans.get(pair(a,v),[]),
                                                                        spans.get(pair(b,v),[]))]
                hidden.append(dict(panel=name,mode=mode,a=a,b=b,role=r["family"],intermediaries=len(via),
                                   via=",".join(via) or "none",longest_common_cm=max(lengths,default=0)))
            stats.append(dict(panel=name,mode=mode,pairs=len(edges),people=sum(bool(v) for v in adj.values()),
                        pairs_with_start=sum(bool(set(p)&roots) for p in edges),
                        within_starts=sum(set(p)<=roots for p in edges),reachable_from_starts=len(reach),
                        external_people=",".join(sorted(reach-roots)) or "none",
                        segments=ref["segments"],proposals=ref["windows"],
                        participants_with_extension=ref["with_extension"]))
    return stats,hidden


def build(tool=None):
    src = Sources()
    panels = src.panels(tool) if tool else None
    files = projection(panels) if panels else {f:(OUT/f).read_bytes()
                                              for f in ("members.tsv","measurements.tsv")}
    members = unique(read(files["members.tsv"]), "id")
    measures = read(files["measurements.tsv"])
    profiles_out,births,master,hist = profiles(src,members,panels)
    members = unique(profiles_out, "id")
    batch = src.table(BASE+"batch.tsv")
    check(len(batch) == 6 and all(r["status"] == "pending" for r in batch), "measurement batch")
    src.table(BASE+"intervals.tsv")
    records,arms = relationships(src,members,measures,annotations(master,hist),
                                 genome(src,members,master),read_support(src,members))
    ledger,common = reviews(src,panels)
    stats,hidden = compare(src,members,measures,arms,records)
    for name, rows in (("people", profiles_out), ("relationships",records), ("reviews",ledger),
                       ("intersection",[common]), ("comparison",stats), ("hidden",hidden)):
        files[name+".tsv"] = tsv(rows)
    for k,path in CONTEXT.items():
        files[path] = lines(dict(r,release=src.comparison[k]["release"]) for r in births+arms)
    files["inputs.tsv"] = tsv([r for _,r in sorted(src.inputs.items())])
    return files


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--tool",type=Path,default=ROOT.parent/"genetic-network-discovery")
    args = parser.parse_args()
    data = build(args.tool)
    OUT.mkdir(exist_ok=True)
    for name, content in data.items():
        (OUT/name).write_bytes(content)
    print(data["comparison.tsv"].decode(),end="")
