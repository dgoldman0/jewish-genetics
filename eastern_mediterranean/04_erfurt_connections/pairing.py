"""Common-site chromosome 3 contrasts for the two Erfurt and two eastern burials."""
from pathlib import Path
import sys
import numpy as np

from compare import chromosome, depth_table, materials
from prepare import FOCAL, LATER, OUT, WORK, bindings, check, save, sha

PAIRS = {"sipar":(0,1),"anatolia":(2,3),"swap_sipar":(2,1),"swap_anatolia":(0,3)}
REGIONS = ("outside","left","earlier","first","second","right")


def contrast(arrays, mask, p, reverse):
    blocks = list(range(0,len(mask),500000))
    sums = np.zeros((3,6,9))
    for start in blocks[::-1] if reverse else blocks:
        data = [x[start:start+500000] for x in arrays]
        keep = np.flatnonzero(np.logical_and.reduce([d.any(1) for d in data]))
        if not len(keep):
            continue
        cm = np.interp(start+keep+1,p.bp,p.cm)
        area = np.searchsorted([73.5,85.5,105,111,117,129],cm,side="right")%6
        keys = 6*mask[start+keep]+area
        freq = [x[keep].astype(float)/x[keep].sum(1)[:,None] for x in data]
        values = [np.ones(len(keep))]
        for a,b in PAIRS.values():
            u,v = freq[a],freq[b]
            x,y = u[:,0]+u[:,2],v[:,0]+v[:,2]
            values.extend([1-(u*v).sum(1),x*(1-y)+y*(1-x)])
        for j,v in enumerate(values):
            sums[:,:,j] += np.bincount(keys,weights=v,minlength=18).reshape(3,6)
    for kind,table in zip(("off_panel","extra","grid"),sums,strict=True):
        for region,stats in [*zip(REGIONS,table),("core",table[3]+table[4])]:
            for j,change in enumerate(("all","tv"),1):
                vals = stats[j::2]
                check(len(vals)==4 and stats[0]>0, "Position counts")
                yield dict(markers=kind,region=region,change=change,sites=int(stats[0]),
                           **{label:round(v,7) for label,v in zip(PAIRS,vals)},
                           swap_minus_original=round(sum(vals[2:])-sum(vals[:2]),7))


def run(old,full):
    bindings()
    pilot,archive,g,ids,matrix = materials(old,full)
    g.original = g.bins
    p,fixed,positions,_,allele = chromosome(3,pilot,archive,g,ids,matrix)
    codes = FOCAL[3][:2]+LATER[3][:2]
    data = [depth_table(k,p,fixed,allele(k))[0] for k in codes]
    check(len({x.shape for x in data})==1,"Lengths")
    mask = np.zeros(len(data[0]),dtype="u1")
    mask[positions-1] = 1
    mask[p.bp[fixed]-1] = 2
    forward,reverse = OUT/"pairing.tsv",WORK/"reverse_pairing.tsv"
    for flag,file in enumerate((forward,reverse)):
        save(file,contrast(data,mask,p,flag))
    check(sha(forward)==sha(reverse),"Block order")
    save(OUT/"pairing_replay.tsv",[dict(file=forward.name,forward=sha(forward),reverse=sha(reverse))])


if __name__=="__main__":
    run(Path(sys.argv[1]),Path(sys.argv[2]))
