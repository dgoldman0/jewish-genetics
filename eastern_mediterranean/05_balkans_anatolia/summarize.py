"""Connect the cross-regional calls to their exact western positions."""
from itertools import product

from cohort import ARMS, ids, key, roster, overlap
from context import calls
from prepare import HISTORY, PREVIOUS, OUT, rows, save
from quality import EXCLUDE


def tables():
    pairs, controls, links, _, meta = roster(HISTORY, PREVIOUS)
    late = {key(*ids(r)) for r in rows(HISTORY/"late/direct/pairs.tsv")}
    background = {key(r["a"], r["b"]) for r in rows(HISTORY/"reference_pairs.tsv")}
    direct = {key(*ids(r)): r for r in rows(OUT/"direct/pairs.tsv")}
    scans = calls(rows(OUT/"short.tsv"))
    restricted = calls(rows(OUT/"restricted.tsv"))
    capture = calls(rows(OUT/"cedit.tsv"))
    tables = {name:[] for name in ("pairs", "intervals", "western", "shared", "controls", "summary")}

    def site(i):
        return meta[i]["site"].split(" (")[0]

    for group, sample, data in (("original", pairs, scans),
                                ("restricted", [k for k in pairs if EXCLUDE.isdisjoint(k)], restricted)):
        summary = dict(group=group, pairs=len(sample), any_arm=0, primary=0, primary_intervals=0,
                       **{arm:0 for arm in ARMS[1:]}, either8=0, both8=0, both12=0, all8=0,
                       western_any=0, shared_person_any=0)
        for b, a in sample:
            seq = [data[b, a, arm] for arm in ARMS]
            main, tv, bal, ana = seq
            previous = key(b, a)
            who = dict(balkan=b, anatolian=a)
            same = [(u, x, y) for (u,x), (v,y) in product(links[b],links[a]) if u == v]
            best = max(overlap(main, bal), overlap(main, ana))
            core = overlap(main, bal, ana)
            all_checks = overlap(*seq)
            west = 0.
            for east in (b, a):
                for partner, interval in links[east]:
                    c, lo, hi = interval
                    lengths = {arm+"_cm":overlap([interval], s) for arm,s in zip(ARMS,seq,strict=True)}
                    west = max(west, *lengths.values())
                    if group == "original":
                        tables["western"].append(dict(**who, east=east, west=partner, chrom=c,
                                                      start=lo, end=hi, **lengths))
            for arm, s in zip(ARMS[1:], seq[1:], strict=True):
                summary[arm] += bool(s)
            summary["any_arm"] += any(seq)
            summary["primary"] += bool(main)
            summary["primary_intervals"] += len(main)
            summary["either8"] += best >= 8
            summary["both8"] += core >= 8
            summary["both12"] += core >= 12
            summary["all8"] += all_checks >= 8
            summary["western_any"] += west > 0
            summary["shared_person_any"] += bool(same) and any(seq)
            if group != "original":
                continue
            for w, x, y in same:
                tables["shared"].append(dict(**who, west=w, balkan_chrom=x[0], anatolian_chrom=y[0],
                                              shared_position_cm=overlap([x],[y]), any_arm=int(any(seq))))
            tables["pairs"].append(dict(**who, balkan_site=site(b), anatolian_site=site(a),
                                        previous_late=int(previous in late), background=int(previous in background),
                                        same_west=len(same), direct=direct[previous]["evidence"],
                                        **{arm:len(s) for arm,s in zip(ARMS, seq, strict=True)},
                                        either_cm=best, both_cm=core, all_cm=all_checks, western_cm=west))
            for v in main:
                c, lo, hi = v
                tables["intervals"].append(dict(**who, balkan_site=site(b), anatolian_site=site(a),
                    chrom=c, start=lo, end=hi, cm=hi-lo, balkan_cm=overlap([v],bal),
                    anatolian_cm=overlap([v],ana), both_cm=overlap([v],bal,ana), tv_cm=overlap([v],tv),
                    all_cm=overlap([v],tv,bal,ana),
                    balkan_west_cm=overlap([v], [x for _,x in links[b]]),
                    anatolian_west_cm=overlap([v], [x for _,x in links[a]]),
                    capture_cm=overlap([v],capture[b,"I4529.AG","mixed"]) if a == "I4529.SG" else "NA"))
        tables["summary"].append(summary)
        for pair, name in controls.items():
            seq = [data[*pair, arm] for arm in ARMS]
            d = direct[key(*pair)]
            tables["controls"].append(dict(group=group, control=name, id1=pair[0], id2=pair[1],
                direct_votes=d["priority_votes"] if group=="original" else "NA",
                **{arm+"_cm":overlap(s) for arm,s in zip(ARMS,seq,strict=True)}, common_cm=overlap(*seq)))
    return tables


if __name__ == "__main__":
    for name, table in tables().items():
        save(OUT/(name+".tsv"), table)
