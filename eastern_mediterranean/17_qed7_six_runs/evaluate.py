"""Apply the fixed pilot scores, measure new positions and summarize the 24 controls."""
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace as NS
import argparse
import numpy as np
import pysam
from shared import OUT, WORK, PILOT, save, rows, require
import score
import filters
import readout
from extract import valid


def contextual(h, output):
    cm, copies, dep, p, actual = score.condition(h,'primary')
    spans = [(61,69)] + [(int(t['start_cm']),int(t['end_cm'])) for t in rows(output/'controls.tsv')]
    for key,(lo,hi) in enumerate(spans):
        mask = (cm>=lo)&(cm<hi)
        require(mask.any(),'No observations '+str(lo))
        value = actual[mask].sum()
        seed = 317410 if key==0 else 1474100+key
        null,one = score.simulate(copies[:,mask],dep[:,mask],p[mask],seed)
        yield dict(start_cm=lo,end_cm=hi,sites=int(mask.sum()),observed=round(float(value),9),
                   seed=seed,background_ge=int((null>=value).sum()),trials=len(null),
                   recovered=int((one>np.quantile(null,.95)).sum()))


def excluded(h, output):
    # Exclude every pilot observation in QED-7, irrespective of allele compatibility.
    r, = rows(PILOT/'outputs/QED-7_counts.tsv')
    with np.load(valid(PILOT/'work/QED-7.npz',r['counts_sha256'])) as q:
        mask = ~np.isin(h.pos,q['bp'],assume_unique=True)
    novel = NS(**vars(h))
    novel.pos,novel.tv,novel.cm = (x[mask] for x in (h.pos,h.tv,h.cm))
    novel.reads,novel.copies = h.reads[:,mask],h.copies[:,mask]
    require(0<len(novel.pos)<len(h.pos),'New positions')
    # Raw intersection totals pertain to the full alignment. Keep only the subset scores.
    with TemporaryDirectory(dir=WORK) as tmp:
        score.score(novel,Path(tmp))
        save(output/'additional.tsv',rows(Path(tmp)/'scores.tsv'))
        save(output/'additional_controls.tsv',rows(Path(tmp)/'controls.tsv'))
    for k,(lo,hi) in score.SPANS.items():
        present = (h.cm>=lo)&(h.cm<hi)
        yield dict(span=k,start_cm=lo,end_cm=hi,joint=int(present.sum()),
                   earlier=int((present&~mask).sum()),new=int((present&mask).sum()),
                   new_tv=int((present&mask&h.tv).sum()))


def previous(h, bam):
    cm,_,dep,_,primary = score.condition(h,'primary')
    trims = h.reads[:,:,1,:].sum(2)
    kept = (trims>0).all(0)
    strict = np.zeros_like(primary)
    strict[kept] = score.condition(h,'strict')[-1]
    for r in rows(PILOT/'outputs/influence.tsv'):
        p = int(r['bp37'])
        idx = np.flatnonzero(h.pos==p)
        observed = len(idx)==1
        hits = []
        for frag in bam.fetch('3',p-1,p):
            if frag.flag & 3844 or not 30<=frag.mapping_quality<255 or frag.query_qualities is None:
                continue
            for j,x in frag.get_aligned_pairs(matches_only=True):
                edge = min(j,frag.query_length-1-j)
                if x==p-1 and edge>=5 and 30<=frag.query_qualities[j]<255 and frag.query_sequence[j] in 'ACGT':
                    hits.append((frag.get_tag('RG'),edge,frag.mapping_quality))
        clean = sum(x>=8 and m>=35 for _,x,m in hits)
        if observed:
            i, = idx
            require(dep[1,i]==len(hits) and trims[1,i]==clean and int(dep[0,i])==int(r['erfurt'])
                    and abs(cm[i]-float(r['cm']))<1e-6,p)
        def join(field):
            return ','.join(str(hit[field]) for hit in hits) or 'NA'
        yield dict(bp37=p,cm=r['cm'],subgroup=r['subgroup'],pilot=r['score'],erfurt=r['erfurt'],
                   strict_erfurt=r['strict_erfurt'],qed=len(hits),strict_qed=clean,
                   source=join(0),end_bases=join(1),mapping=join(2),
                   six=round(float(primary[i]),9) if observed else 'NA',
                   strict=round(float(strict[i]),9) if observed and kept[i] else 'NA')


def compare(old,bcf,pop,output):
    score.WORK,score.OUT = WORK,OUT
    h = score.inputs(old,bcf,pop)
    score.score(h,output)
    save(output/'support.tsv',excluded(h,output))
    save(output/'background.tsv',contextual(h,output))
    save(output/'filters.tsv',filters.partition(h))
    record, = rows(OUT/'QED-7_counts.tsv')
    with pysam.AlignmentFile(str(valid(WORK/'align.bam',record['bam_sha256'])),'rb') as fh:
        save(output/'influence.tsv',previous(h,fh))
    readout.OUT = output
    save(output/'interpretation.tsv',readout.check_scores())
    print(rows(output/'interpretation.tsv')[0],flush=True)


if __name__=='__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('prior',type=Path)
    ap.add_argument('reference',type=Path)
    ap.add_argument('populations',type=Path)
    ap.add_argument('--out',type=Path,default=OUT)
    a = ap.parse_args()
    compare(a.prior,a.reference,a.populations,a.out)
