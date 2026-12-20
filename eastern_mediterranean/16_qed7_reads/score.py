"""Compare the two read samples away from every site in the original archive."""
from pathlib import Path
import argparse
from types import SimpleNamespace as NS

from cyvcf2 import VCF
import numpy as np

from archive import WORK, OUT, require, save, rows
from extract import valid

TRIALS = 4096
SPANS = dict(core=(61,69), first=(57,69), second=(61,73), left=(61,65), right=(65,69))
ARMS = ('primary','transversions','strict','global','separate')
BASES = np.array(list('ACGT'))


def read_sample(name):
    r, = rows(OUT/(name+'_counts.tsv'))
    with np.load(valid(WORK/(name+'.npz'), r['counts_sha256'])) as s:
        return s['bp'], s['reads']


def inputs(old, bcf, population):
    with np.load(valid(old/'map.npz','e686b86dbc25d98085f5db10b14ca08a4c272c2fa5901966a044e731d54da6af')) as z:
        chrom, bp, cm, ii = (z[k] for k in ('chrom','bp','cm','take'))
    ii = ii[chrom[ii]==3]
    en, qn = (read_sample(k) for k in ('I14741','QED-7'))
    common, ie, iq = np.intersect1d(en[0],qn[0],assume_unique=True,return_indices=True)
    outside = ~np.isin(common,bp[chrom==3],assume_unique=True)
    seen = common[outside]
    data = np.stack((en[1][ie[outside]],qn[1][iq[outside]]),axis=0)
    valid(population,'b4023dc6ee2d62ee89c8d4d347db4d348e65518d66d346574cdae7a4bbd76858')
    meta = {r['sample']:r['super_pop'] for r in rows(population)}
    valid(bcf,'11167558a75a6a39bd29aab5363df23a0a7cd6fd9f10638b96cece8d0f1717b5')
    source = VCF(str(bcf))
    eur = np.array([meta[k]=='EUR' for k in source.samples])
    require(len(eur)==2504 and eur.sum()==503, 'Population panel')
    loc = {int(p):i for i,p in enumerate(seen)}
    found, duplicates = set(), set()
    measurements, copies = [], []
    for r in source:
        p = r.POS
        if p not in loc:
            continue
        if p in found:
            duplicates.add(p)
            continue
        found.add(p)
        require(r.CHROM=='3' and len(r.ALT)==1 and len(r.REF)==len(r.ALT[0])==1,
                'Reference marker')
        a = r.genotype.array()
        require(a[:,2].all() and a[:,:2].min()>=0 and a[:,:2].max()<=1, 'Phased alleles')
        if not .05<=a[eur,:2].mean()<=.95:
            continue
        measurements.append((p,r.REF,r.ALT[0],loc[p]))
        copies.append(a[:,:2].astype('u1').ravel())
    source.close()
    sel = np.array([p not in duplicates for p,_,_,_ in measurements])
    require(sel.any(), 'No common off-panel markers')
    pos, ref, alt, j = [np.array([v[k] for v in measurements])[sel] for k in range(4)]
    hap = np.stack(copies)[sel].T
    vals = data[:,j]
    calls = np.stack([vals[:,np.arange(len(j)),:,np.searchsorted(BASES,x)] for x in (ref,alt)],axis=-1)
    # Advanced indexing of a four-axis array places the site axis first.
    calls = calls.transpose(1,0,2,3)
    require(calls.shape==(2,len(pos),3,2) and np.all(np.diff(pos)>0), 'Position and sample axes')
    clean = (calls[:,:,0,:].sum(2)==vals[:,:,0,:].sum(2)).all(0)
    tv = np.isin(ref,['A','G']) != np.isin(alt,['A','G'])
    return NS(pos=pos[clean], cm=np.interp(pos[clean],bp[ii],cm[ii]), tv=tv[clean],
              reads=calls[:,clean], copies=hap[:,clean], eur=eur, end=cm[ii[-1]],
              shared=len(common), outside=len(seen), unique=len(found)-len(duplicates),
              eligible=len(pos))


def log_ratio(depth, alt, p):
    # Marginalize the second allele. The shared-copy model draws the first
    # allele once, the background model draws it separately for each person.
    ref = depth-alt
    hom0 = ref*np.log(.99)+alt*np.log(.01)
    hom1 = alt*np.log(.99)+ref*np.log(.01)
    het = depth*np.log(.5)
    q0, q1 = np.log1p(-p),np.log(p)
    x = np.logaddexp(q0+hom0,q1+het)
    y = np.logaddexp(q0+het,q1+hom1)
    return np.logaddexp(q0+x.sum(0),q1+y.sum(0))-np.logaddexp(q0+x,q1+y).sum(0)


def condition(h, arm):
    idx = {'strict':1, 'separate':2}.get(arm,0)
    reads = h.reads[:,:,idx,:].astype('i4')
    ok = (reads.sum(2)>0).all(0)
    if arm=='transversions':
        ok &= h.tv
    cm = h.cm[ok]
    ref = np.ones(len(h.eur),bool) if arm=='global' else h.eur
    copies = h.copies[np.repeat(ref,2)][:,ok]
    p = copies.mean(0)
    dep = reads[:,ok].sum(2)
    require(((p>0)&(p<1)).all(),arm)
    actual = log_ratio(dep,reads[:,ok,1],p)
    return cm, copies, dep, p, actual


def simulate(copies, dep, p, seed, trials=TRIALS):
    rng = np.random.default_rng(seed)
    n = len(copies)//2
    # One chromosome from each of four distinct reference individuals.
    picks = np.array([2*rng.choice(n,4,replace=False)+rng.integers(2,size=4)
                      for _ in range(trials)])
    values = []
    for i in range(0,trials,128):
        a,b,c,d = copies[picks[i:i+128].T]
        obs1 = rng.binomial(dep[0],.01+.49*(a+b))
        other = [rng.binomial(dep[1],.01+.49*(z+d)) for z in (c,a)]
        values.append([log_ratio(dep[:,None,:], np.stack((obs1,y)), p).sum(1)
                      for y in other])
    return np.concatenate(values,axis=1)


def score(h, output):
    comparisons, controls = [], []
    for k,arm in enumerate(ARMS):
        cm,copies,dep,p,observed = condition(h,arm)
        for j,(label,(lo,hi)) in enumerate(SPANS.items()):
            sel = (lo<=cm)&(cm<hi)
            n = int(sel.sum())
            score = observed[sel].sum()
            seed = 317410 + 10*k + j
            row = dict(arm=arm, span=label, start_cm=lo, end_cm=hi, sites=n,
                       erfurt_reads=dep[0,sel].sum(), lebanon_reads=dep[1,sel].sum(), seed=seed)
            if n==0:
                comparisons.append(dict(**row,observed='NA',per_site='NA',trials=0,null95='NA',
                                        null_ge='NA',shared025='NA',shared_le='NA',recovered='NA'))
                continue
            null,shared = simulate(copies[:,sel],dep[:,sel],p[sel],seed)
            cut = np.quantile(null,.95)
            comparisons.append(dict(**row,observed=round(float(score),9), per_site=round(float(score/n),10),
                           trials=TRIALS, null95=round(float(cut),9), null_ge=int((null>=score).sum()),
                           shared025=round(float(np.quantile(shared,.025)),9),
                           shared_le=int((shared<=score).sum()), recovered=int((shared>cut).sum())))
        if arm=='primary':
            for x in range(0,int(h.end)-7,8):
                if x+8>57 and x<73:
                    continue
                m = (cm>=x)&(cm<x+8)
                n = int(m.sum())
                controls.append(dict(start_cm=x,end_cm=x+8,sites=n,
                                     observed=round(float(observed[m].sum()),9) if n else 'NA',
                                     per_site=round(float(observed[m].mean()),10) if n else 'NA'))
    save(output/'scores.tsv',comparisons)
    save(output/'controls.tsv',controls)
    save(output/'overlap.tsv',[dict(shared=h.shared, outside=h.outside, unique=h.unique,
           common_frequency=h.eligible, clean=len(h.cm), transversions=int(h.tv.sum()))])
    print(comparisons[0], 'controls',len(controls),flush=True)


if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('prior',type=Path)
    ap.add_argument('reference',type=Path)
    ap.add_argument('populations',type=Path)
    ap.add_argument('--out',type=Path,default=OUT)
    a=ap.parse_args()
    score(inputs(a.prior,a.reference,a.populations), a.out)
