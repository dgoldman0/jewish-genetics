"""Align the two public arrays without reading the new participants' labels."""
from collections import Counter
from pathlib import Path
import sys
import numpy as np
from records import sources, WORK, save, require, table, digest, OUT
from data import FLIP, orientation


def calls(path, nsamples, at, flip, rows):
    bed = np.memmap(path,mode='r',dtype='u1')
    require(list(bed[:3])==[108,27,1],'SNP-major array')
    packed = bed[3:].reshape(-1,(nsamples+3)//4)
    g = np.empty((len(rows),len(at)),'u1')
    for k in range(0,len(at),8192):
        sl = slice(k,k+8192)
        codes = (packed[at[sl]][:,rows//4] >> (2*(rows%4)).astype('u1')) & 3
        x = np.array([2,3,1,0],'u1')[codes.T]
        rev = flip[sl].astype(bool)
        x[:,rev] = FLIP[x[:,rev]]
        g[:,sl] = x
    return g


def freq(g):
    return np.where(g<3,g,0).sum(0)/np.maximum(1,2*(g<3).sum(0))


def correlation(x,y):
    valid = np.isfinite(x)&np.isfinite(y)&(x>=0)&(x<=1)&(y>=0)&(y<=1)
    return float(np.corrcoef(x[valid],y[valid])[0,1])


def match(path, keys, bases, snp=None):
    # Behar uses GRCh37 coordinates. Bray requires an rsID crosswalk to GRCh37.
    pos = {}
    with path.open() as f:
        for i,line in enumerate(f):
            c,rs,_,bp,a,b = line.split()
            if not c.isdigit() or not 1<=int(c)<=22:
                continue
            k = (int(c),rs) if snp else int(c)*10**9+int(bp)
            pos[k] = None if k in pos else (i,a+b)
    if snp:
        by_id = {}
        with snp.open() as f:
            for line in f:
                rs,c,_,bp,a,b = line.split()
                if c.isdigit() and (int(c),rs) in pos:
                    k = (int(c),rs)
                    by_id[k] = None if k in by_id else (int(c)*10**9+int(bp),a+b)
        mapped = {}
        for k,m in by_id.items():
            if m and pos[k] and orientation(pos[k][1],m[1])>=0:
                mapped[m[0]] = None if m[0] in mapped else pos[k]
        pos = mapped
    matched = []
    for j,k in enumerate(keys):
        pair = pos.get(k)
        if pair:
            flip = orientation(pair[1],bases[j])
            if flip>=0:
                matched.append((j,pair[0],flip))
    return np.asarray(matched).T


def duplicate_screen(cohorts):
    g = np.vstack(cohorts)
    require(g.shape[1]>=2000,'Duplicate screen')
    # Two bits per call, packed across sites. Reject impossible duplicates
    # early if disagreements already exceed 2% of all available positions.
    limit = .02*g.shape[1]
    partial = g[:,:min(600,g.shape[1])]
    lo,hi,called = [np.packbits(x,axis=1) for x in (partial&1,partial>>1,partial<3)]
    n = len(cohorts[0])
    seen = Counter()
    flagged = []
    def code(i):
        return f'A{i:04}' if i<n else f'B{i-n:04}'
    for i in range(len(g)):
        discord = ((lo[i]^lo[:i])|(hi[i]^hi[:i])) & called[i] & called[:i]
        bad = np.bitwise_count(discord).sum(1)
        for j in np.flatnonzero(bad<=limit):
            valid = (g[i]<3)&(g[j]<3)
            c = int(valid.sum())
            different = int((valid&(g[i]!=g[j])).sum())
            if c>=2000 and different<.02*c:
                flagged.append(dict(a=code(j),b=code(i),compared=c,different=different))
                seen[code(j)[0]+code(i)[0]]+=1
    save('duplicate_pairs',flagged,['a','b','compared','different'])
    m = len(g)-n
    save('duplicate_audit',[dict(series=k,markers=g.shape[1],pairs=count,flagged=seen[k])
                            for k,count in [('AA',n*(n-1)//2),('AB',n*m),('BB',m*(m-1)//2)]])


def align(cache):
    t,files = sources(cache)
    with np.load(WORK/'ancient.npz') as z:
        keys,bases,covered,f,tv = (z[k] for k in ('keys','bases','covered','f','tv'))
    # Exclude the 325 pilot rows before assembling the blind sample.
    pilot = np.array([int(r['row']) for r in t['people']])
    count = len(files['fam'].read_text().splitlines())
    new = np.setdiff1d(np.arange(count),pilot)
    fam = [s.split()[1] for s in files['br_fam'].read_text().splitlines()]
    rows = np.array([fam.index(r['ind_id']) for r in t['retained']
                     if r['cohort']=='GSE23636_unrel' and r['is_ancestry_outlier']=='False'])
    require(len(set(pilot))==325 and len(new)==1449 and len(set(rows))==len(rows)==467,'Array roster')
    a,i,aflip = match(files['bim'],keys,bases)
    require(len(a)==155282 and aflip.sum()==112334,'Behar grid')
    g0 = calls(files['bed'],count,i,aflip,pilot)
    with np.load(files['discovery']) as z:
        disc = np.isin(keys[a],z['chrom'].astype('i8')*10**9+z['bp'])
    with np.load(files['observed']) as z:
        require(disc.sum()==57385 and np.array_equal(g0[:,~disc],z['modern']) and
                np.array_equal(keys[a[~disc]],z['chrom'].astype('i8')*10**9+z['bp']) and
                np.array_equal(tv[a[~disc]],z['tv']),'Marker replay')
    b,j,bflip = match(files['br_bim'],keys,bases,files['snp'])
    shared,ia,ib = np.intersect1d(a,b,return_indices=True,assume_unique=True)
    bd = ((keys[b]%10**9)//250000)%2==0
    bd[ib] = disc[ia]
    ga = calls(files['bed'],count,i,aflip,new)
    gb = calls(files['br_bed'],len(fam),j,bflip,rows)
    fb = freq(gb)
    fa = freq(g0)
    old = np.array([r['panel']=='Ashkenazi' for r in t['people']])
    require(old.sum()==18,'Reference sample')
    stats = []
    for label,ref,target in [('Behar pilot vs European',fa,f[a]),('Behar new vs European',freq(ga),f[a]),
                             ('Bray vs European',fb,f[b]),('Bray vs pilot',fb[ib],fa[ia]),
                             ('Bray vs 18',fb[ib],freq(g0[old][:,ia]))]:
        r = correlation(ref,target)
        stats.append(dict(comparison=label,n=len(ref),r=round(r,6),reversed=round(-r,6)))
        if label!='Bray vs 18':
            require(r>.90,(label,r))
    save('frequency',stats)
    outside = np.flatnonzero(~covered[shared])
    sample = np.linspace(0,len(outside)-1,min(5000,len(outside))).astype(int)
    ix = outside[sample]
    duplicate_screen((ga[:,ia[ix]],gb[:,ib[ix]]))
    grids = []
    for label,k,q,ff,x,flip in [('Behar',a,disc,fa,ga,aflip),('Bray',b,bd,f[b],gb,bflip)]:
        inside = covered[k] & (ff>=.05) & (ff<=.95)
        ix = k[inside]
        grids.append(dict(array=label,people=len(x),aligned=len(k),swapped=int(flip.sum()),
                          shared=len(shared),discovery=int(q.sum()),check=int((~q).sum()),
                          in_windows=len(ix),transversions=int(tv[ix].sum())))
        kw = dict(pilot=g0[:,inside]) if label=='Behar' else {}
        np.savez(WORK/(label+'.npz'),loc=np.searchsorted(np.flatnonzero(covered),ix),
                 freq=ff[inside],disc=q[inside],g=x[:,inside],**kw)
    save('grids',grids)
    print('Aligned',grids,stats,flush=True)


if __name__=='__main__':
    align(Path(sys.argv[1]))
