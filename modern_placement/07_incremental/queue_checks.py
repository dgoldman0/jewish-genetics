"""Prepare candidate intervals for separate review from a sealed live search."""
from engine import study, require, read


def candidates(folder):
    study.locked(folder, "screen_lock")
    study.locked(folder, "replay_lock")
    people = {r["person"]: r for r in read(folder/"people.tsv")}
    windows = {r["window"]: r for r in read(folder/"windows.tsv")}
    pairs = {study.key(r["origin"], r["target"]): r for r in read(folder/"direct.tsv")}
    for r in read(folder/"pending.tsv"):
        a, b = r["origin"], r["target"]
        pair = pairs[study.key(a, b)]
        require(r["check"] == "pending" and pair["window"] == r["window"] and
                float(pair["score"]) == float(r["score"]), "pending request")
        win = windows[r["window"]]
        yield dict(root=r["root"], cycle=r["cycle"], slot=r["slot"], origin=a, target=b,
                   origin_calls=people[a]["direct"], target_calls=people[b]["direct"],
                   origin_assay=people[a]["direct_assay"], target_assay=people[b]["direct_assay"],
                   build=people[a]["build"], chrom=win["chrom"], start_bp=win["start_bp"],
                   end_bp=win["end_bp"], start_cm=win["start_cm"], end_cm=win["end_cm"],
                   search_sites=pair["all_n"], search_tv=pair["tv_n"], score=pair["score"],
                   status="pending")


def write(folder, dest):
    rows = list(candidates(folder))
    if rows:
        require(not (dest/"queue.tsv").exists(), "A queue already exists")
        study.save(dest, "queue", rows)
    print(len(rows), "pending requests")
