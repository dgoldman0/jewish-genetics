"""Blind each participant to the other and verify all phased diploid sums."""
import gzip
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor
import numpy as np
from locus import WORK,JAR,SEEDS,LABELS,resume,digest

def phase(job):
    side,seed=job
    prefix=WORK/f'run_{side}_{seed}'
    path=WORK/f'side{side}.vcf'
    mp=WORK/'local.map'
    if '--reuse-pilot' in sys.argv and job==(0,SEEDS[0][0]):
        assert prefix.with_suffix('.npy').is_file()
        assert prefix.with_suffix('.vcf.gz').stat().st_mtime>max(p.stat().st_mtime for p in (path,mp,JAR))
    else:
        with prefix.with_suffix('.out').open('w') as f:
            subprocess.run(['java','-Xmx1536m','-XX:ActiveProcessorCount=1','-jar',str(JAR),
                            'gt='+str(path),'map='+str(mp),'out='+str(prefix),'nthreads=1',
                            'impute=false','seed='+str(seed)],stdout=f,stderr=f,check=True,timeout=800)
    with np.load(WORK/'data.npz') as d:
        expected,bp,ab=d['inputs'][side],d['bp'],d['ab']
    n=len(LABELS)
    assert len(expected)==n
    calls=[]
    with gzip.open(prefix.with_suffix('.vcf.gz'),'rt') as f:
        for line in f:
            if line.startswith('#CHROM'):
                header=line.strip().split()[9:]
                assert header==['s'+str(i) for i in range(n+1772)]
            if line.startswith('#'):
                continue
            z=line.rstrip().split('\t',n+9)
            j=len(calls)
            assert int(z[1])==bp[j] and z[4]+z[3]==ab[j] and z[8]=='GT'
            calls.append(z[9:9+n])
    gen=np.array(calls,dtype='S3').view('u1').reshape(len(bp),n,3)
    assert (gen[:,:,1]==124).all()
    phased=(gen[:,:,[0,2]].transpose(1,2,0)-48).astype('i1')
    assert np.isin(phased,[0,1]).all() and ((phased.sum(1)==expected)|(expected==3)).all()
    np.save(prefix.with_suffix('.npy'),phased)
    return dict(side=side,seed=seed,people=len(header),markers=len(bp),input_sha256=digest(path),
                map_sha256=digest(mp),calls_sha256=digest(prefix.with_suffix('.npy')))

if __name__=='__main__':
    jobs=[(i,s) for i in (0,1) for s in SEEDS[i]]
    t=time.monotonic()
    if '--pilot' in sys.argv:
        print(phase(jobs[0]))
    else:
        e=resume()
        with ThreadPoolExecutor(5) as pool:
            rows=list(pool.map(phase,jobs))
        e.save('phasing',rows)
    print('seconds',time.monotonic()-t)
