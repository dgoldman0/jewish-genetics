"""Decompose existing scores by site retention and changed depths without refitting."""
from pathlib import Path
import argparse
import numpy as np
import pysam

from archive import OUT, WORK, require, save, rows
from extract import valid
from score import inputs, condition


def partition(h):
    cm, _, _, _, primary = condition(h, 'primary')
    trimmed, _, _, _, strict = condition(h, 'strict')
    strict_depth = h.reads[:,:,1,:].sum(2)
    e, q = strict_depth==0
    kept = ~(e|q)
    require(np.array_equal(cm, h.cm) and np.array_equal(trimmed, cm[kept]), 'Filter order')
    after = np.zeros_like(primary)
    after[kept] = strict
    value = lambda a: round(float(a), 9)
    for start in range(57,73,4):
        for subgroup,mask in [('transition',~h.tv), ('transversion',h.tv)]:
            here = (cm>=start)&(cm<start+4)&mask
            lost, stay = here&~kept, here&kept
            yield dict(start_cm=start,end_cm=start+4,subgroup=subgroup,
                       sites=int(here.sum()), kept=int(stay.sum()), lost=int(lost.sum()),
                       erfurt_only=int((here&e&~q).sum()), qed_only=int((here&q&~e).sum()),
                       both=int((here&q&e).sum()),
                       original_kept=value(primary[stay].sum()), original_lost=value(primary[lost].sum()),
                       largest_positive_lost=value(primary[lost].max(initial=0)),
                       strict=value(after[stay].sum()))


def largest(h, bam):
    cm, _, dep, _, primary = condition(h, 'primary')
    after = h.reads[:,:,1,:].sum(2)
    lost = (after==0).any(0)
    for start in range(57,73,4):
        for subgroup,mask in [('transition',~h.tv), ('transversion',h.tv)]:
            use = (cm>=start)&(cm<start+4)&mask&lost&(primary>0)
            if not use.any():
                continue
            i = np.argmax(np.where(use, primary, -np.inf))
            pos = int(h.pos[i])-1
            stats = []
            for r in bam.fetch('3',pos,pos+1):
                if r.flag&3844 or not 30<=r.mapping_quality<255 or r.query_qualities is None:
                    continue
                for j,x in r.get_aligned_pairs(matches_only=True):
                    edge = min(j,r.query_length-j-1)
                    if x==pos and edge>=5 and 30<=r.query_qualities[j]<255 and r.query_sequence[j] in 'ACGT':
                        stats.append((edge,r.mapping_quality))
            require(len(stats)==dep[1,i] and sum(x>=8 and m>=35 for x,m in stats)==after[1,i],pos)
            yield dict(start_cm=start,subgroup=subgroup,bp37=pos+1,cm=round(float(cm[i]),7),
                       score=round(float(primary[i]),9),erfurt=dep[0,i],qed=dep[1,i],
                       strict_erfurt=after[0,i],strict_qed=after[1,i],
                       qed_end_bases=','.join(str(x) for x,m in stats),
                       qed_mapping_quality=','.join(str(m) for x,m in stats))


if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('prior',type=Path)
    ap.add_argument('reference',type=Path)
    ap.add_argument('populations',type=Path)
    ap.add_argument('--out',type=Path,default=OUT)
    a=ap.parse_args()
    h = inputs(a.prior,a.reference,a.populations)
    save(a.out/'filters.tsv',partition(h))
    record, = rows(OUT/'QED-7_counts.tsv')
    with pysam.AlignmentFile(str(valid(WORK/'align.bam',record['bam_sha256'])),'rb') as fh:
        save(a.out/'influence.tsv',largest(h,fh))
