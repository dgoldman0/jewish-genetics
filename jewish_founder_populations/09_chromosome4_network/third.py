"""Independent phasing panels for third people and displaced donor controls."""
from concurrent.futures import ThreadPoolExecutor
import gzip
import subprocess
import numpy as np
from locus import WORK,JAR,digest,resume

SEEDS=(49937,59441,77213)

def data(d,source,rng):
    t=d['truth']
    x=d['gt' if source=='Behar' else 'bg']
    ids=np.array([i for i in range(len(x)) if source=='Bray' or i not in d['ids']])
    grid=(x<3).any(0)
    mask=x[rng.choice(ids,size=len(t),replace=False)]==3
    gt=np.vstack((x[ids],np.where(mask,3,t[:,0]+t[:,3])))
    return ids,grid,gt

def sources(d):
    rng=np.random.default_rng(4502913)
    for source in ('Behar','Bray'):
        yield (source,*data(d,source,rng))

def run(job):
    source,seed,gt,ix=job
    base=WORK/f'third_{source}_{seed}'
    path=WORK/f'{source}.vcf'
    with base.with_suffix('.out').open('w') as f:
        subprocess.run(['java','-Xmx1536m','-XX:ActiveProcessorCount=1','-jar',str(JAR),
                        'gt='+str(path),'map='+str(WORK/'local.map'),'out='+str(base),'nthreads=1',
                        'impute=false','seed='+str(seed)],stdout=f,stderr=f,check=True,timeout=800)
    h=np.zeros((len(gt),2,gt.shape[1]),'i1')
    j=0
    with gzip.open(base.with_suffix('.vcf.gz'),'rt') as f:
        for line in f:
            if line.startswith('#CHROM'):
                assert line.split()[9:]==['s'+str(i) for i in range(len(gt))]
            if not line.startswith('#'):
                r=line.rstrip().split('\t')
                assert int(r[1])==bp[ix[j]] and r[4]+r[3]==ab[ix[j]] and r[8]=='GT'
                z=np.array(r[9:],dtype='S3').view('u1').reshape(len(gt),3)
                assert (z[:,1]==124).all()
                h[:,:,ix[j]]=z[:,[0,2]]-48
                j+=1
    assert j==len(ix) and np.isin(h,[0,1]).all() and ((h.sum(1)==gt)|(gt==3)).all()
    dest=base.with_suffix('.npy')
    np.save(dest,h)
    return dict(array=source,seed=seed,n=len(gt),sites=len(ix),input_sha256=digest(path),calls_sha256=digest(dest))

if __name__=='__main__':
    e=resume()
    d=dict(np.load(WORK/'data.npz'))
    bp,ab=d['bp'],d['ab']
    jobs=[]
    for source,ids,grid,gt in sources(d):
        ix=np.flatnonzero(grid)
        with (WORK/f'{source}.vcf').open('w') as f:
            print('##fileformat=VCFv4.2','##contig=<ID=4>',
                  '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',sep='\n',file=f)
            print('#CHROM','POS','ID','REF','ALT','QUAL','FILTER','INFO','FORMAT',
                  *[f's{i}' for i in range(len(gt))],sep='\t',file=f)
            codes=np.array(['0/0','0/1','1/1','./.'])
            for j in ix:
                print(4,bp[j],'m'+str(bp[j]),ab[j][1],ab[j][0],'.','PASS','.','GT',
                      '\t'.join(codes[gt[:,j]].tolist()),sep='\t',file=f)
        jobs.extend((source,seed,gt,ix) for seed in SEEDS)
    with ThreadPoolExecutor(6) as pool:
        e.save('third_phase',list(pool.map(run,jobs)))
