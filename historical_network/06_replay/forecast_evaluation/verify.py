"""Verify the original four tables, the exact-coordinate recount and the later audit."""
from collections import Counter
from pathlib import Path
from tempfile import TemporaryDirectory

from diagnostics import DATA, LOCKED, OUT, analyse, digest, read, require
import score_forecast

PIN = "dc7452d5573f3b7ff39d004c82eac32e62af2141856f5cd5dc88fa14f3fda372"
RAW = OUT/"registered"


def keyed(row):
    return str(row["cm"]), row["forecast"], row["older"], row["medieval"]


def compare(actual, expected):
    for p in actual.iterdir():
        require(p.is_file() and digest(p) == digest(expected/p.name), p.name)


def verify():
    require(digest(OUT/"inputs.tsv")==PIN, "Release manifest")
    with TemporaryDirectory() as tmp:
        test = Path(tmp)
        details = analyse(test)
        compare(test, OUT)
        score_forecast.score(DATA, test/"registered")
        compare(test/"registered", RAW)

    observed = read(RAW/"comparisons.tsv")
    matches = {keyed(r):r for r in details if r["tier"]=="registered"}
    require(len(matches)==len(observed)==len(set(map(keyed,observed)))==1664, "All registered cells")
    for r in observed:
        recon = matches[keyed(r)]
        require(all(str(recon[k])==v for k,v in r.items()), ("Recount",keyed(r)))
    for r in read(RAW/"rates.tsv"):
        subset = [m for m in matches.values() if str(m["cm"])==r["cm"]
                  and m["forecast"]==r["forecast"] and m["rank"]<=int(r["n"])]
        require(len(subset)==int(r["pairs"])==16*int(r["n"]), "Denominator")
        for field in ("hit","overlap","tv_measured","tv_pass","both"):
            rate = sum(s[field] for s in subset)/len(subset)
            require(round(rate,8)==float(r[field+"_rate"]), (field, r))
    visits = read(OUT/"shortlists.tsv")
    require(Counter(r["membership"] for r in visits)=={"added":7,"removed":7,"shared":41},
            "Changed shortlist")
    changes = read(LOCKED/"forecast_changes.tsv")
    for r in changes:
        subset = [x for x in visits if x["older"]==r["older"]]
        if not subset:
            require(r["older"]=="I35287.TW", "Missing forecast")
            continue
        for group in ("added","removed"):
            require({x["medieval"] for x in subset if x["membership"]==group}==
                    set(r[group].split(","))-{"none"}, "Changed choices")
    for cm, totals in [(8,(1,19,1,19,0,0,0,0)), (6,(5,97,7,97,0,5,0,5))]:
        counts = [s for s in read(OUT/"counts.tsv") if int(s["cm"])==cm]
        require(tuple(int(s["hit"]) for s in counts)==totals, "Reported counts")
        require(all(int(s["overlap"])==0 for s in counts if s["tier"]=="density" or s["n"]=="3"),
                "Reported overlap")
    clean = [s for s in read(OUT/"segments.tsv") if s["clean"]=="1"]
    require(len(clean)==5 and all(s["tv_pass"]=="1" for s in clean), "Higher-density segments")
    print("PASS: both original locks, scorer outputs, 1,664 pair records, rankings and density audit")


if __name__=="__main__":
    verify()
