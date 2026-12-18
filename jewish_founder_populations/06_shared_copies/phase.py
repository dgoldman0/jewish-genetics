"""Blind the modern partners to one another, then phase them and the known controls."""
from concurrent.futures import ThreadPoolExecutor
import gzip
import subprocess
import numpy as np
from config import CASES,WORK,JAR,REPS,SEEDS,HERE,Evidence,digest,read,OUT

def phase(job):
    chrom,side,seed=job
    prefix=WORK/f'chr{chrom}_{side}'
    folder=WORK/f'run_{chrom}_{side}_{seed}'
    log=folder.with_suffix('.stdout')
    with log.open('w') as fp:
        proc=subprocess.run(['java','-Xmx1536m','-XX:ActiveProcessorCount=1','-jar',str(JAR),
            'gt='+str(prefix.with_suffix('.vcf')),'map='+str(WORK/f'chr{chrom}.map'),
            'out='+str(folder),'nthreads=1','impute=false','seed='+str(seed)],stdout=fp,stderr=subprocess.STDOUT)
    if proc.returncode:
        raise RuntimeError(log.read_text()[-750:])
    vcf=folder.with_suffix('.vcf.gz')
    with np.load(WORK/f'chr{chrom}.npz') as data:
        truth=data['truth']
        expected=np.vstack((data['modern'][side],truth[:,0]+truth[:,1+side]))
        expected[:,expected[0]==3]=3
        bp=data['bp']
        ab=data['ab']
    calls=[]
    with gzip.open(vcf,'rt') as f:
        for line in f:
            if line.startswith('#CHROM'):
                assert line.split()[9:10+REPS]==['s'+str(i) for i in range(REPS+1)]
            if line[0]=='#':
                continue
            z=line.rstrip().split('\t',10+REPS)
            i=len(calls)
            assert int(z[1])==bp[i] and z[4]+z[3]==ab[i] and z[8]=='GT'
            calls.append(z[9:10+REPS])
    pairs=np.array(calls,dtype='S3').view('u1').reshape(len(bp),REPS+1,3)
    assert (pairs[:,:,1]==124).all()
    haps=(pairs[:,:,[0,2]].transpose(1,2,0)-48).astype('i1')
    assert np.isin(haps,[0,1]).all()
    assert np.all((haps.sum(1)==expected)|(expected==3))
    out=folder.with_suffix('.npy')
    np.save(out,haps)
    print('Finished',chrom,side,seed,len(bp),flush=True)
    return dict(chrom=chrom,side=side,seed=seed,markers=len(bp),subjects=1773+REPS,
                input_sha256=digest(prefix.with_suffix('.vcf')),map_sha256=digest(WORK/f'chr{chrom}.map'),
                calls_sha256=digest(out))

if __name__=='__main__':
    assert digest(JAR)==next(r['sha256'] for r in read(OUT/'inputs.tsv') if r['source'].endswith('.jar'))
    jobs=[(c,i,s) for c in CASES for i in (0,1) for s in SEEDS[i]]
    with ThreadPoolExecutor(3) as pool:
        runs=list(pool.map(phase,jobs))
    Evidence(HERE).save('phasing',runs)
