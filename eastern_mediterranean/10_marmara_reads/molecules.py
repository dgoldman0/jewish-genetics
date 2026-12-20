"""Summarize the bases and aligned fragments at the ten original panel conflicts."""
from collections import Counter, defaultdict
from statistics import median
import re

from fetch import OUT, PEOPLE
from materials import check, rows

FOCAL = 28748936
LEVELS = ("raw", "primary", "strict")


def limits(reads, key):
    vals = [int(r[key]) for r in reads if r[key] != "NA"]
    return (min(vals), median(vals), max(vals)) if vals else ("NA",)*3


def validate(r, groups):
    first, end, pos, q, m, flag, length, x, y = (
        int(r[k]) for k in ("first_bp","last_bp","bp","baseq","mapq","flag","length","from5","from3"))
    check(first <= pos <= end and x+y+1 == length and min(x,y) >= 0 and
          1 <= int(r["group"]) <= groups and (r["strand"] == "-") == bool(flag & 16), r)
    usable = not (flag & 0xf04) and r["base"] in "ACGT" and 30 <= min(q,m) and max(q,m) < 255
    unclipped = bool(re.fullmatch(r"(?:\d+[M=X])+",r["cigar"]))
    if unclipped:
        check(end-first+1 == length and pos-first == (x if r["strand"] == "+" else y),r)
    check((r["primary"],r["strict"]) == (
        str(int(usable and min(x,y)>=5)),
        str(int(usable and unclipped and min(q,m)>=35 and min(x,y)>=10))),r)


def summarize(conflicts, folder=OUT):
    for person in PEOPLE:
        data = rows(folder/(person+"_trace.tsv"))
        groups = int(rows(folder/(person+"_qc.tsv"))[0]["groups"])
        for r in data:
            validate(r,groups)
        check({r["bp"] for r in data} == {c["bp37"] for c in conflicts},person)
        for c in conflicts:
            pos = c["bp37"]
            key, = [k for k in ("first","second") if int(c[person+"_"+k])]
            expected = c[key]
            for level in LEVELS:
                reads = [r for r in data if r["bp"]==pos and (level=="raw" or r[level]=="1")]
                counts = Counter(r["base"] for r in reads)
                if level=="primary":
                    check(counts == Counter({expected:int(c[person+"_"+key])}),(person,pos))
                spans = defaultdict(list)
                for r in reads:
                    spans[(r["first_bp"],r["last_bp"])].append(r)
                unanimous = [v for v in spans.values() if all(r["base"]==expected for r in v)]
                strands = {r["strand"] for v in unanimous for r in v}
                keep = len(unanimous)>=6 and len(strands)==2 and counts[expected]==len(reads)
                row = dict(bp=pos,cm=c["cm"],person=person,filter=level,expected=expected,
                           n=len(reads),**{a:counts[a] for a in "ACGT"},
                           other=sum(n for a,n in counts.items() if a not in "ACGT"),
                           forward=sum(r["strand"]=="+" for r in reads),
                           reverse=sum(r["strand"]=="-" for r in reads),
                           groups=len({r["group"] for r in reads}),starts=len({s for s,_ in spans}),
                           endpoints=len(spans),supporting_endpoints=len(unanimous),
                           mixed_endpoints=sum(len({r["base"] for r in v})>1 for v in spans.values()),
                           simple=sum(bool(re.fullmatch(r"(?:\d+[M=X])+",r["cigar"])) for r in reads),
                           nearest_end=min((min(int(r["from5"]),int(r["from3"])) for r in reads),default="NA"),
                           passes=int(keep))
                for name in ("mapq","baseq","from5","from3","edit_distance"):
                    for kind,val in zip(("min","median","max"),limits(reads,name),strict=True):
                        row[name+"_"+kind] = val
                yield row
