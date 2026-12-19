"""Prepare medieval allele requirements without opening any modern genotype matrix."""
from hashlib import sha256
from pathlib import Path
import sys
import numpy as np
import h5py
from records import WORK, OUT, require, save, sources, roster, segments, recoveries
import study
from data import audit_people, snp_bases, orientation
from search import template, Panel


def spans(s):
    left,right = s['start_cm'],s['end_cm']
    yield s['segment'],'full',left,right
    if s['segment'].startswith('P'):
        return
    require(right-left>8,s)
    for i,start in enumerate(sorted(set(np.round([*np.arange(left,right-8,4),right-8],5))),1):
        yield s['segment']+f'w{i:02}','window',float(start),round(float(start)+8,5)


def load_grid(files,t,names):
    roster_rows = {r['genetic_id']:int(r['idx']) for r in t['roster']}
    with np.load(files['matrix']) as source:
        require(list(source['genetic_id'])==[r['genetic_id'] for r in t['roster']], 'Historical order')
        packed = source['packed_mat'][[roster_rows[k] for k in names]]
        ch,bp,tv,cm,f = (source[k] for k in ('chrom','bp37','is_tv','cm','af_eur'))
    for x,r in zip((ch,bp,tv,cm),t['map'],strict=True):
        require(sha256(x.tobytes()).hexdigest()==r['sha256'],r['source'])
    keys = ch.astype('i8')*10**9+bp
    require((np.diff(keys)>0).all(),'Unique historical grid')
    raw = np.empty((len(names),packed.shape[1]*4),np.uint8)
    for j in range(4):
        raw[:,j::4] = (packed>>(6-2*j))&3
    raw = raw[:,:len(ch)]
    bases = snp_bases(files['snp'],ch,bp,tv)
    # The previous audit expects the 31 medieval records after 325 modern rows.
    study.OUT = OUT
    quality = audit_people(t,files,[None]*325+names,raw,tv,f,bases)
    for r in quality[31:]:
        r['series'] = 'regional'
    save('quality',quality)
    return keys,ch,bp,tv,cm,f,bases,raw


def impute(keys,bases,files,names,raw):
    imp = np.full((len(names),len(keys)),3,np.uint8)
    for c in range(1,23):
        with h5py.File(files['ch'+str(c)]) as h:
            who = h['samples'][:].astype('U').tolist()
            idx = [who.index(k) for k in names]
            pos = h['variants/POS'][:].astype('i8')
            require((np.diff(pos)>0).all(),'Reference map')
            ref = h['variants/REF'][:].astype('U').reshape(-1)
            alt = h['variants/ALT'][:].astype('U').reshape(-1)
            _,j,i = np.intersect1d(keys,c*10**9+pos,assume_unique=True,return_indices=True)
            flips = np.array([orientation(alt[a]+ref[a],bases[b]) for a,b in zip(i,j)])
            use = flips>=0
            gp = h['calldata/GP'][:][i[use]][:,idx]
            g = gp.argmax(2).astype('u1')
            g[flips[use]==1] = 2-g[flips[use]==1]
            g[~(gp.max(2)>=.90)] = 3
            imp[:,j[use]] = g.T
    rows = []
    for i,k in enumerate(names):
        keep = ((imp[i]==0)|(imp[i]==2)) & (raw[i]<3)
        rate = float((imp[i,keep]==raw[i,keep]).mean())
        require(rate>.90 and keep.sum()>200,k)
        rows.append(dict(id=k,homozygotes=keep.sum(),agreement=round(rate,6)))
    save('ancient_alignment',rows)
    return imp


def freeze(cache):
    WORK.mkdir(exist_ok=True)
    t,files = sources(cache)
    names = roster(t)
    chosen = segments(t)
    save('segments',chosen)
    keys,ch,bp,tv,cm,f,bases,raw = load_grid(files,t,names)
    imp = impute(keys,bases,files,names[:31],raw)
    keep = ~(((ch==6)&(bp>=25000000)&(bp<=35000000))|((ch==8)&(bp>=7000000)&(bp<=13000000)))
    windows,freezes = [],[]
    covered = np.zeros(len(keys),bool)
    for s in chosen+recoveries(t):
        ix = np.flatnonzero((ch==s['chrom']) & (bp>=s['start_bp']) & (bp<=s['end_bp']) & keep)
        covered[ix] = True
        a,b = names.index(s['a']),names.index(s['b'])
        p = Panel(imp[[a,b]][:,ix],None,f[ix],tv[ix])
        shared = template(p,[0,1])
        h = sha256(keys[ix].astype('<i8').tobytes()+shared.allele.astype('u1').tobytes())
        freezes.append(dict(segment=s['segment'],a=s['a'],b=s['b'],sites=len(ix),
                            joint=shared.joint,conflict=shared.bad,determined=shared.n,sha256=h.hexdigest()))
        for key,kind,left,right in spans(s):
            k = ix if kind=='full' else ix[(cm[ix]>=left-.0001)&(cm[ix]<=right+.0001)]
            require(len(k)>0,(key,s))
            windows.append(dict(test=key,segment=s['segment'],region=s['region'],chrom=s['chrom'],
                                a=s['a'],b=s['b'],kind=kind,start_bp=int(bp[k[0]]),end_bp=int(bp[k[-1]]),
                                start_cm=left,end_cm=right))
    save('windows',windows)
    save('frozen',freezes)
    np.savez(WORK/'ancient.npz',keys=keys,cm=cm,tv=tv,f=f,bases=bases,covered=covered,
             imp=imp[:,covered],raw=raw[:,covered])
    print('Historical freeze:',len(names),'burials,',len(chosen),'full starts,',len(windows)-len(freezes),
          'shorter windows,',len(freezes)-len(chosen),'recovery checks.')


if __name__=='__main__':
    freeze(Path(sys.argv[1]))
