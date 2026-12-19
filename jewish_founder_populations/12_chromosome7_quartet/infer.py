"""Phase one member at a time with the remaining three absent."""
import gzip,subprocess,time
from concurrent.futures import ThreadPoolExecutor
from quartet import *

SEEDS=(385417,627391,589733)
PILOT='--pilot' in sys.argv
TAG='role' if PILOT else 'window'

def prepare(d):
    mp=WORK/'map'
    text=''.join(f"7 m{p} {u:.9f} {p}\n" for p,u in zip(d['bp'],d['cm']))
    if mp.exists():
        assert mp.read_text()==text
    else:
        mp.write_text(text)
    if not PILOT:
        assert d['bp'][2836]==22482415 and d['bp'][0]==46239
        for key in d:
            d[key]=d[key][...,:2837]
    codes=np.array(['0/0','0/1','1/1','./.'])
    truth=d['truth'].sum(1,dtype='i1')
    for role in range(4):
        path=WORK/f'{TAG}{role}.vcf'
        x=np.vstack([d['gt'][role],truth,d['background']])
        assert len(x)==2175
        with path.open('w') as f:
            print('##fileformat=VCFv4.2','##contig=<ID=7>',
                  '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',sep='\n',file=f)
            print('#CHROM','POS','ID','REF','ALT','QUAL','FILTER','INFO','FORMAT',
                  *[f's{k}' for k in range(len(x))],sep='\t',file=f)
            for p,ab,calls in zip(d['bp'],d['ab'],x.T):
                print(7,p,'m'+str(p),ab[1],ab[0],'.','PASS','.','GT',
                      '\t'.join(codes[calls].tolist()),sep='\t',file=f)
        if '--pilot' in sys.argv:
            break

def job(d,role,k):
    t=time.monotonic()
    src=WORK/f'{TAG}{role}.vcf'
    seed=SEEDS[k]+role*117
    name=WORK/(('call' if PILOT else 'first')+f'{role}_{k}')
    stamp=name.with_suffix('.sha256')
    target=name.with_suffix('.npy')
    key=' '.join([digest(src),digest(WORK/'map'),digest(JAR),str(seed)])
    if not (stamp.exists() and target.is_file() and stamp.read_text()==key+' '+digest(target)):
        with name.with_suffix('.logrun').open('w') as f:
            subprocess.run(['java','-XX:ActiveProcessorCount=1','-Xmx2500m','-jar',str(JAR),'gt='+str(src),
                        'map='+str(WORK/'map'),'out='+str(name),'nthreads=1','impute=false','seed='+str(seed)],
                        stdout=f,stderr=f,check=True,timeout=300 if PILOT else 600)
        expected=np.vstack([d['gt'][role],d['truth'].sum(1,dtype='i1')])
        h=np.empty((405,2,len(d['bp'])),'i1')
        j=0
        with gzip.open(name.with_suffix('.vcf.gz'),'rb') as f:
            for line in f:
                if line.startswith(b'#CHROM'):
                    assert line.split()[9:]==[f's{i}'.encode() for i in range(2175)]
                if line.startswith(b'#'):
                    continue
                z=line.split(b'\t',9)
                assert int(z[1])==d['bp'][j] and (z[4]+z[3]).decode()==d['ab'][j] and z[8]==b'GT'
                calls=np.frombuffer(z[-1][:4*405],'u1').reshape(405,4)
                assert (calls[:,1]==124).all() and (calls[:,3]==9).all()
                h[:,:,j]=calls[:,::2]-48
                j+=1
        assert j==h.shape[-1] and np.isin(h,[0,1]).all()
        assert ((h.sum(1)==expected)|(expected==3)).all()
        np.save(target,h[:,:,core(d['bp'])])
        stamp.write_text(key+' '+digest(target))
    print('role',role,'replicate',k,round(time.monotonic()-t,1),'seconds',flush=True)
    return dict(role=role,replicate=k,seed=seed,markers=len(d['bp']),samples=2175,
                genotype=digest(src),map=digest(WORK/'map'),phased=digest(target))

def run():
    d=load()
    prepare(d)
    if '--pilot' in sys.argv:
        try:
            print(job(d,0,0))
        except subprocess.TimeoutExpired:
            log=(WORK/'call0_0.logrun').read_text()
            if 'Window 2 [' not in log:
                raise
            print('First window complete. Later windows stopped at the pilot time limit.')
        return
    with ThreadPoolExecutor(12) as pool:
        rows=list(pool.map(lambda t:job(d,*t),itertools.product(range(4),range(3))))
    save('phasing',rows)
    e=resume()
    e.bind(WORK/'map',KG+' genetic map on the aligned sites')
    for role in range(4):
        e.bind(WORK/f'window{role}.vcf',BEHAR+', '+KG+' unphased')
        for k in range(3):
            e.bind(WORK/f'first{role}_{k}.npy',BEHAR+', '+KG+' Beagle 5.5 inferred copies')
    e.close()

if __name__=='__main__':
    run()
