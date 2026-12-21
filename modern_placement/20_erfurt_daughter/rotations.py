"""Spatial controls for two directional predictions on withheld transversions."""
from collections import defaultdict
import random
from stage import check


def contrasts(rows):
    # Precompute all within-chromosome shifts, including zero and empty bins.
    rng = random.Random(20261221)
    grouped = defaultdict(list)
    for r in rows:
        grouped[int(r['chrom'])].append(r)
    check(set(grouped)==set(range(1,23)),'autosomes')
    rotations = []
    totals = [0]*4
    for c,block in sorted(grouped.items()):
        active = [i for i,r in enumerate(block) if int(r['train_different'])>0]
        stats = [tuple(int(r[k]) for k in ('other_tv','other_n','repeat_tv','repeat_n')) for r in block]
        totals = [x+sum(col) for x,col in zip(totals,zip(*stats),strict=True)]
        variants = []
        for shift in range(len(block)):
            obs = [stats[(i+shift)%len(block)] for i in active]
            variants.append([sum(t) for t in zip(*obs)] if obs else [0]*4)
        rotations.append((variants,[sum(t) for t in zip(*stats)]))

    aligned = [sum(x) for x in zip(*(v[0] for v,t in rotations))]
    def rates(fr,all_counts):
        result = []
        for i in [0,2]:
            case = fr[i]/fr[i+1]
            other = (all_counts[i]-fr[i])/(all_counts[i+1]-fr[i+1])
            result.append((case-other) * (1 if i==0 else -1))
        return result

    obs = rates(aligned,totals)
    null = []
    for _ in range(999):
        counts = [sum(t) for t in zip(*(rng.choice(v) for v,_ in rotations))]
        null.append(rates(counts,totals))
    omit = []
    for v,t in rotations:
        counts = [x-y for x,y in zip(aligned,v[0],strict=True)]
        remain = [x-y for x,y in zip(totals,t,strict=True)]
        omit.append(rates(counts,remain))
    for j,kind in enumerate(('different','repeat')):
        i = 2*j
        extreme = sum(x[j]>=obs[j]-1e-12 for x in null)
        yield dict(kind=kind,flagged_hits=aligned[i],flagged_n=aligned[i+1],
                   other_hits=totals[i]-aligned[i],other_n=totals[i+1]-aligned[i+1],
                   directed_difference=round(obs[j],8),least_omission=round(min(x[j] for x in omit),8),
                   greatest_omission=round(max(x[j] for x in omit),8),
                   shifts_equal_or_better=extreme,tail=(1+extreme)/1000)
