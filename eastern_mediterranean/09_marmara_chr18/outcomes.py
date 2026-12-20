"""Summarize robustness and third-person coverage separately from kinship."""
from prepare import rows, save, check

PARTS = ("first","second","full","best")


def summaries(dest):
    calls = rows(dest/"read_scores.tsv")
    conflicts = rows(dest/"conflicts.tsv")
    group = rows(dest/"regional.tsv")
    keep = rows(dest/"priorities.tsv")
    for name in PARTS:
        mixed,regional = [r for r in calls if r["part"]==name]
        check((mixed["start"],mixed["end"])==(regional["start"],regional["end"]),name)
        bad = [r for r in conflicts if r["part"]==name]
        many = sum(int(r["opposite10"]) for r in bad)
        support = all(r["pass_reference"]=="1" for r in (mixed,regional))
        queries = [r for r in group if r["part"]==name and r["reference"]=="earlier"]
        tests = [r for r in keep if r["part"]==name]
        yield dict(part=name,start=mixed["start"],end=mixed["end"],stable=int(support),
                   joint=sum(int(r["typed"]) for r in bad),conflicts=sum(int(r["opposite"]) for r in bad),
                   deep_conflicts=many,assessed=len(queries),adequate=sum(int(r["covered"]) for r in queries),
                   both_references=sum(int(r["adequate"]) for r in tests) if tests else "NA",
                   follow_up=sum(int(r["follow_up"]) for r in tests) if tests else "NA")


def assays(dest):
    group = rows(dest/"regional.tsv")
    for k in ("earlier","expanded"):
        for name in PARTS:
            for assay in ("1240k","Shotgun"):
                sub = [r for r in group if (r["reference"],r["part"],r["assay"])==(k,name,assay)]
                good = [r for r in sub if int(r["covered"])]
                positive = [r for r in good if min(float(r[j]) for j in ("ll","left","right","tv"))>0]
                yield dict(reference=k,part=name,assay=assay,tested=len(sub),adequate=len(good),
                           clear_adequate=sum(r["review"]=="none" for r in good),
                           total_positive=sum(float(r["ll"])>0 for r in good),
                           positive_parts=len(positive),clear_positive_parts=sum(r["review"]=="none" for r in positive))


def build(dest):
    save(dest/"outcomes.tsv",summaries(dest))
    save(dest/"assays.tsv",assays(dest))
