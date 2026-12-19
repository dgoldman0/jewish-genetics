"""Align all three modern grids without consulting historical matches."""
from pathlib import Path
import sys
import numpy as np
from common import sources, WORK, grid, require, save, N, windows
from arrays import calls, match, freq, correlation
from data import snp_bases


def prepare(cache):
    WORK.mkdir(exist_ok=True)
    t,paths = sources(cache)
    ch,bp,tv,cm,f = grid(paths,t)
    keys = ch.astype('i8')*10**9+bp
    require((np.diff(keys)>0).all(),'Map')
    bases = snp_bases(paths['snp'],ch,bp,tv)
    names = [s.split()[1] for s in paths['fam'].read_text().splitlines()]
    import csv
    with paths['tsv'].open() as fp:
        ann = {r['orig_id']:(r['broad_group'],r['fine_pop']) for r in csv.DictReader(fp,delimiter='\t')}
    new = np.setdiff1d(np.arange(len(names)),[int(r['row']) for r in t['people']])
    require([ann[names[i]] for i in new]==[(r['broad'],r['population']) for r in t['labels']],'Behar order')
    bnames = [s.split()[1] for s in paths['br_fam'].read_text().splitlines()]
    other = np.array([bnames.index(r['ind_id']) for r in t['retained']
                      if r['cohort']=='GSE23636_unrel' and r['is_ancestry_outlier']=='False'])
    require((len(np.unique(new)),len(np.unique(other)))==N and
            sum(int(r['flagged']) for r in t['prior_dupes'])==0,'Cohorts')
    a,i,aflip = match(paths['bim'],keys,bases)
    b,j,bflip = match(paths['br_bim'],keys,bases,paths['snp'])
    m,ia,ib = np.intersect1d(a,b,return_indices=True,assume_unique=True)
    require((len(a),len(b),len(m))==(155282,141028,40373),'Alignment')
    ga = calls(paths['bed'],len(names),i,aflip,new)
    gb = calls(paths['br_bed'],len(bnames),j,bflip,other)
    union = np.union1d(a,b)
    np.save(WORK/'both_arrays.npy',union)
    w = windows(ch,cm,bp)
    save('windows',w)
    out = []
    for tag,loc,g in [('AA',a,ga),('AB',m,np.vstack([ga[:,ia],gb[:,ib]])),('BB',b,gb)]:
        p = freq(g)
        r = correlation(p,f[loc])
        require(r>.90,'Polarity')
        use = (p>=.1)&(p<=.9)
        ix = loc[use]
        keep = ~(((ch[ix]==6)&(bp[ix]>=25000000)&(bp[ix]<=35000000)) |
                 ((ch[ix]==8)&(bp[ix]>=7000000)&(bp[ix]<=13000000)))
        ix = ix[keep]
        x = np.ascontiguousarray(g[:,use][:,keep])
        q = p[use][keep]
        out.append(dict(grid=tag,people=len(g),aligned=len(loc),r=round(r,6),kept=len(ix),
                        tv=tv[ix].sum(),missing=round(float((x==3).mean()),7)))
        np.savez(WORK/(tag+'.npz'),loc=ix,g=x,p=q,tv=tv[ix],cm=cm[ix])
    save('grids',out)
    print('Grids:',out,'Windows',len(w),flush=True)


if __name__=='__main__':
    prepare(Path(sys.argv[1]))
