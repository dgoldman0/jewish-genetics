"""Replay the diploid caller on known tracts with real missingness masks."""
import subprocess
from time import monotonic
import sys
import numpy as np
import h5py
from panel import (WORK,ROOT,SHARED,ITA,IMP,EAST,AADR,KG,KINDS,EDGES,LENGTHS,arrays,freq,
                   resume,checked,read,OUT)
from matches import Search

def donors(e,c,main,held):
    hashes={r['source']:r['sha256'] for r in read(ITA/'outputs/reference_inputs.tsv')}
    bcftools=e.bind(ROOT/'tools/mamba_bio/bin/bcftools','bcftools 1.25')
    path=SHARED/f'refs/1000g_phase3_b37/ALL.chr{c}.biallelic_snps.bcf'
    for src in (path,path.with_suffix('.bcf.csi')):
        e.bind(src,KG,hashes[src.name])
    regions=WORK/f'chr{c}.tsv'
    regions.write_text(''.join(f'{c}\t{p}\n' for p in np.union1d(main,held)))
    ids=[r['person'] for r in e.table(EAST,'aadr',AADR) if r['group'] in ('TSI','CEU')]
    assert len(set(ids))==40
    cmd=[bcftools,'query','-R',regions,'-s',','.join(ids),'-f',r'%POS\t%REF\t%ALT[\t%GT]\n',path]
    variants={}
    for line in subprocess.check_output(cmd).splitlines():
        p,a,b,seq=line.split(b'\t',3)
        key=int(p)
        variants[key]=None if key in variants else (a,b,seq)
    def fetch(positions):
        calls=np.full((40,2,len(positions)),3,'u1')
        for j,p in enumerate(positions):
            if variants.get(p) is not None:
                raw=np.frombuffer(variants[p][2]+b'\t','u1').reshape(40,4)
                assert (raw[:,1]==124).all()
                calls[:,:,j]=raw[:,::2]-48
        assert (calls[0,0]<3).mean()>.95
        return calls
    with h5py.File(IMP/f'work/ancibd_h5/ch{c}.h5') as f:
        pos=f['variants/POS'][:]
        ref,alt=(f['variants/'+k][:].reshape(-1) for k in ('REF','ALT'))
        for p,i in zip(main,np.searchsorted(pos,main)):
            if variants.get(p) is not None:
                assert variants[p][:2]==(ref[i],alt[i])
    return fetch(main),fetch(held)

def run(pilot):
    e=resume()
    start=monotonic()
    scan=Search(e)
    ch,bp,cm,x,key,tv,g,_=arrays(e)
    modern=[int(r['id']) for r in read(OUT/'people.tsv') if r['group']!='E']
    with np.load(WORK/'erfurt.npz') as f:
        mask1=np.vstack([x[modern],f['main']])==3
        mask2=np.vstack([g[modern],f['held']])==3
    pool=np.clip(freq(x),.01,.99)
    records=[]
    for c in ([22] if pilot else [22,12,6,1]):
        ma=ch==c
        he=key//10**9==c
        pos=key[he]%10**9
        a,b=donors(e,c,bp[ma],pos)
        cc=ch[ma].astype('i4')
        af=pool[ma]
        m=cm[ma]
        h=np.interp(pos,bp[ma],m)
        stop=np.searchsorted(pos,bp[ma])
        mm,hm=mask1[:,ma],mask2[:,he]
        rng=np.random.default_rng(28000+c)
        reps=20 if pilot else 125
        for length in LENGTHS:
            values=np.zeros((3,2,reps))
            for rep in range(reps):
                i,j=rng.choice(40,2,replace=False)
                copy,keep=rng.integers(2,size=2)
                start_cm=rng.uniform(m.min(),m.max()-length)
                end_cm=start_cm+length
                def mix(d,axis):
                    left=d[i].sum(0,dtype='u1')
                    background=d[j].sum(0,dtype='u1')
                    implant=np.where((axis>=start_cm)&(axis<=end_cm),d[i,copy]+d[j,keep],background)
                    return np.minimum(3,np.vstack((left,background,implant)))
                calls,held=mix(a,m),mix(b,h)
                modern_ids=rng.choice(28,2,replace=False)
                early_ids=28+rng.choice(12,2,replace=False)
                for z,(r,s) in enumerate([modern_ids,(modern_ids[0],early_ids[0]),early_ids]):
                    d=np.where(mm[[r,s,s]],np.uint8(3),calls)
                    v=np.where(hm[[r,s,s]],np.uint8(3),held)
                    best=[0,0]
                    for _,k,l,u,span in scan.calls(cc,m,d[:1],d[1:],af):
                        overlap=min(end_cm,m[u])-max(start_cm,m[l])
                        if overlap<.5*length or overlap<=best[k]:
                            continue
                        sl=slice(stop[l],stop[u])
                        if checked(v[0,sl],v[k+1,sl])[2]:
                            best[k]=overlap
                            values[z,k,rep]=span
            for z,kind in enumerate(KINDS):
                for k,label in enumerate(('background','implant')):
                    records.append(dict(chrom=c,mask=kind,type=label,truth=length,trials=reps,
                                        **{f'n{a}':(values[z,k]>=a).sum() for a in EDGES}))
        print(c,round(monotonic()-start,2),'seconds',flush=True)
    if not pilot:
        e.save('calibration',records)
        e.close()

if __name__=='__main__':
    run('--pilot' in sys.argv)
