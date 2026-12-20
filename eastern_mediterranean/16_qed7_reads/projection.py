"""Planning simulations for deeper coverage. No new QED-7 runs enter this estimate."""
from pathlib import Path
import argparse
import numpy as np
from cyvcf2 import VCF

from archive import OUT, rows, save, require
from extract import valid
from score import read_sample, simulate, BASES

PROFILES, PER_PROFILE = 32, 512


def inventory(old, bcf, population):
    with np.load(valid(old/'map.npz','e686b86dbc25d98085f5db10b14ca08a4c272c2fa5901966a044e731d54da6af')) as m:
        ix = m['chrom']==3
        orig = m['take'][m['chrom'][m['take']]==3]
        grid = m['bp'][ix]
        bp,cm = m['bp'][orig],m['cm'][orig]
    x,reads = read_sample('I14741')
    q,qr = read_sample('QED-7')
    lo,hi = np.ceil(np.interp([61,69],cm,bp)).astype(int)
    keep = np.flatnonzero((x>=lo)&(x<hi)&~np.isin(x,grid,assume_unique=True))
    lookup = {int(x[i]):i for i in keep}
    valid(population,'b4023dc6ee2d62ee89c8d4d347db4d348e65518d66d346574cdae7a4bbd76858')
    meta = {r['sample']:r['super_pop'] for r in rows(population)}
    valid(bcf,'11167558a75a6a39bd29aab5363df23a0a7cd6fd9f10638b96cece8d0f1717b5')
    valid(Path(str(bcf)+'.csi'),'edb7a4accffa982f8ad1ba1576522fcdaaad5083bdd6830ca515f54128e706b7')
    source = VCF(str(bcf))
    eur = np.array([meta[k]=='EUR' for k in source.samples])
    require(eur.sum()==503,'Reference')
    have,seen = {},set()
    for r in source(f'3:{lo}-{hi-1}'):
        if r.POS not in lookup:
            continue
        if r.POS in seen:
            have.pop(r.POS,None)
            continue
        seen.add(r.POS)
        genotype = r.genotype.array()
        require(len(r.ALT)==1 and genotype[:,2].all() and genotype[:,:2].min()>=0 and
                genotype[:,:2].max()<=1, 'Reference SNP')
        copies = genotype[eur,:2].astype('u1').ravel()
        if not .05 <= copies.mean() <= .95:
            continue
        a,b = r.REF,r.ALT[0]
        ij = np.searchsorted(BASES,[a,b])
        site = reads[lookup[r.POS],0]
        if site[ij].sum()!=site.sum():
            continue
        k = np.searchsorted(q,r.POS)
        qsite = qr[k,0] if k<len(q) and q[k]==r.POS else np.zeros(4)
        if qsite[ij].sum()!=qsite.sum():
            continue
        have[r.POS] = (site.sum(),qsite.sum(),(a in 'AG')!=(b in 'AG'),copies)
    source.close()
    e,z,t,c = zip(*have.values(),strict=True)
    dep = np.array([e,z],dtype='i4')
    truth = {r['arm']:int(r['sites']) for r in rows(OUT/'scores.tsv') if r['span']=='core'}
    tv = np.asarray(t)
    require(truth['primary']==int((dep[1]>0).sum()) and
            truth['transversions']==int(((dep[1]>0)&tv).sum()),'Independent measurement of core overlap')
    return dep,tv,np.stack(c,axis=1)


def estimate(dep,tv,copies):
    lane = {r['run']:int(r['reads']) for r in rows(OUT/'archive.tsv')}
    reads = lane['ERR3210477']
    freq = copies.mean(0)
    for k,(group,total) in enumerate([('six_small',sum(lane.values())-lane['ERR3210506']),
                                      ('all_seven',sum(lane.values()))]):
        for j,fraction in enumerate((.5,1.)):
            seed = 20261220+2*k+j
            rng = np.random.default_rng(seed)
            extra = dep[1].mean()*(total/reads-1)*fraction
            profiles = dep[1] + rng.poisson(extra,size=(PROFILES,dep.shape[1]))
            for a,subset in enumerate(('all','tv')):
                mask = tv if a else np.ones(len(tv),bool)
                n, recovery = [], []
                for i,q in enumerate(profiles):
                    use = mask & (q>0)
                    n.append(int(use.sum()))
                    require(n[-1]>0,'No usable common sites')
                    null,one = simulate(copies[:,use],np.stack((dep[0,use],q[use])),
                                        freq[use],100*seed+50*a+i,PER_PROFILE)
                    recovery.append(int((one>np.quantile(null,.95)).sum()))
                yield dict(scenario=group, efficiency=fraction, subset=subset, seed=seed, profiles=PROFILES,
                           trials=PER_PROFILE, read_ends=total, erfurt_sites=int(mask.sum()),
                           observed_sites=int((mask & (dep[1]>0)).sum()), observed_reads=int(dep[1,mask].sum()),
                           depth_fit_reads_all=int(dep[1].sum()),
                           added_depth=round(float(extra),8), sites_min=min(n),sites_median=np.median(n),
                           sites_max=max(n), recovered_min=min(recovery), recovered_median=np.median(recovery),
                           recovered_max=max(recovery))


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('prior',type=Path)
    parser.add_argument('ref',type=Path)
    parser.add_argument('pop',type=Path)
    parser.add_argument('--out',type=Path,default=OUT)
    opts=parser.parse_args()
    data=inventory(opts.prior,opts.ref,opts.pop)
    print('Observed depth',data[0].shape,data[0][1].mean(),flush=True)
    save(opts.out/'projection.tsv',estimate(*data))
