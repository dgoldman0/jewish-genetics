"""Remove whole segments overlapping prior calls to either modern partner."""
from common import OLD, PANELS, read, save
from summary import BY,select


def overlaps():
    from collections import defaultdict
    calls = [read(OLD/"outputs"/f) for f in ("erfurt.tsv","replay.tsv")]
    assert [len(x) for x in calls]==[560,92]
    for panel in PANELS:
        new = [r for r in select() if r["panel"]==panel]
        people = set(map(str,BY[panel]))
        modern = {r["left"] for r in new}
        erf,tar = [{r["index"] for r in z}&people for z in calls]
        for name,z in [("none",[]),("Erfurt",calls[0]),("Tarrega",calls[1]),("both",sum(calls,[]))]:
            intervals = defaultdict(list)
            for r in z:
                intervals[r["index"],r["chrom"]].append((int(r["start_bp"]),int(r["end_bp"])))
            def shared(x):
                return any(lo<=int(x["end_bp"]) and hi>=int(x["start_bp"])
                           for k in ("left","right") for lo,hi in intervals[x[k],x["chrom"]])
            kept = [r for r in new if not shared(r)]
            cm = round(sum(float(r["cm"]) for r in kept),3)
            yield dict(panel=panel,excluded=name,people=len(people),erfurt=len(erf),tarrega=len(tar),
                       modern=len(modern),modern_erfurt=len(modern&erf),modern_tarrega=len(modern&tar),
                       all_three=len(modern&erf&tar),segments=len(kept),cm=cm,cm_pair=cm/(len(people)*18))


if __name__=="__main__":
    save("overlap",overlaps())
