"""Post-pilot planning check for coverage of the unchanged control windows."""
from pathlib import Path
import argparse
import numpy as np
from cyvcf2 import VCF
from archive import OUT, rows, require, save
from extract import valid, LEN
from score import read_sample, BASES


def coverage(old, bcf, pop):
    with np.load(valid(old/'map.npz','e686b86dbc25d98085f5db10b14ca08a4c272c2fa5901966a044e731d54da6af')) as m:
        orig = m['take'][m['chrom'][m['take']]==3]
        grid = m['bp'][m['chrom']==3]
        bp,cm = m['bp'][orig],m['cm'][orig]
    x,reads = read_sample('I14741')
    q,qr = read_sample('QED-7')
    idx = np.full(LEN+1,-1,dtype='i4')
    idx[x] = np.arange(len(x),dtype='i4')
    idx[grid] = -1
    valid(pop,'b4023dc6ee2d62ee89c8d4d347db4d348e65518d66d346574cdae7a4bbd76858')
    valid(bcf,'11167558a75a6a39bd29aab5363df23a0a7cd6fd9f10638b96cece8d0f1717b5')
    meta = {r['sample']:r['super_pop'] for r in rows(pop)}
    src = VCF(str(bcf))
    eur = np.array([meta[k]=='EUR' for k in src.samples])
    require(eur.sum()==503 and len(eur)==2504,'Panel size')
    have,seen = {},set()
    for r in src:
        p = r.POS
        i = idx[p]
        if i<0:
            continue
        if p in seen:
            have.pop(p,None)
            continue
        seen.add(p)
        a,b = r.REF,r.ALT[0]
        require(len(r.ALT)==1 and len(a)==len(b)==1 and r.CHROM=='3','Biallelic chr3')
        pair = np.searchsorted(BASES,[a,b])
        if reads[i,0,pair].sum()!=reads[i,0].sum():
            continue
        genotype = r.genotype.array()
        require(genotype[:,2].all() and genotype[:,:2].min()>=0 and
                genotype[:,:2].max()<=1,'Phased SNP')
        if not .05<=genotype[eur,:2].mean()<=.95:
            continue
        k = np.searchsorted(q,p)
        depth = 0
        if k<len(q) and q[k]==p:
            depth = int(qr[k,0].sum())
            if qr[k,0,pair].sum()!=depth:
                continue
        have[p] = depth
    src.close()
    loc = np.interp(list(have),bp,cm)
    reads = np.array(list(have.values()))
    for r in [dict(start_cm=61,end_cm=69,sites=70),*rows(OUT/'controls.tsv')]:
        lo,hi = int(r['start_cm']),int(r['end_cm'])
        within = reads[(loc>=lo)&(loc<hi)]
        n = int((within>0).sum())
        require(n==int(r['sites']),('Joint coverage',r,n))
        yield dict(start_cm=lo,end_cm=hi,possible=len(within),joint=n,
                   qed_reads=within.sum())


def estimate(coverage):
    n,obs,depth = (np.array([int(r[k]) for r in coverage]) for k in ('possible','joint','qed_reads'))
    require(n[0]==1961 and depth[0]==74 and len(n)==25,'Observations')
    model = [r for r in rows(OUT/'projection.tsv') if r['subset']=='all']
    for m,r in enumerate(model):
        for i,mode in enumerate(('shared','per_window')):
            rng = np.random.default_rng(55000+2*m+i)
            extra = float(r['added_depth'])
            if i:
                extra *= (depth/n)/(depth[0]/n[0])
            counts = obs+rng.binomial(n-obs,-np.expm1(-extra),size=(4096,len(n)))
            matches = (counts[:,1:]>=counts[:,0,None]).sum(1)
            yield dict(scenario=r['scenario'],efficiency=r['efficiency'],fit=mode,
                       seed=55000+2*m+i,profiles=len(matches),minimum=matches.min(),
                       median=np.median(matches),maximum=matches.max(),
                       ten_or_more=(matches>=10).sum())


if __name__=='__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('prior',type=Path)
    ap.add_argument('ref',type=Path)
    ap.add_argument('pop',type=Path)
    ap.add_argument('--out',type=Path,default=OUT)
    args = ap.parse_args()
    windows = list(coverage(args.prior,args.ref,args.pop))
    save(args.out/'supply.tsv',windows)
    save(args.out/'availability.tsv',estimate(windows))
