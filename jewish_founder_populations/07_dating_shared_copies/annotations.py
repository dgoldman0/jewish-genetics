"""Extract the ancestral allele annotation using only two indexed public VCF ranges."""
from pathlib import Path
import csv
import gzip
import struct
import subprocess
import zlib

WORK=Path(__file__).resolve().parent/'work'
URL='https://1000genomes.s3.amazonaws.com/release/20130502/ALL.chr{}.phase3_shapeit2_mvncall_integrated_v5a.20130502.genotypes.vcf.gz'

def fetch(c,lo,hi):
    url=URL.format(c)
    index=WORK/f'chr{c}.tbi'
    raw=WORK/f'chr{c}.bgzf'
    if not index.exists():
        subprocess.run(['curl','-fsSL','--max-time','30',url+'.tbi','-o',index],check=True)
    with gzip.open(index,'rb') as f:
        def integer():
            return struct.unpack('<i',f.read(4))[0]
        assert f.read(4)==b'TBI\1'
        assert integer()==1
        f.read(24)
        assert f.read(integer()).rstrip(b'\0')==str(c).encode()
        for _ in range(integer()):
            integer()
            f.read(16*integer())
        offsets=[struct.unpack('<Q',f.read(8))[0]>>16 for _ in range(integer())]
    start=offsets[(lo-1)//16384-1]
    end=offsets[(hi-1)//16384+3]+65535
    assert 0<end-start<100_000_000
    if not raw.exists() or raw.stat().st_size!=end-start+1:
        subprocess.run(['curl','-fsSL','--retry','2','--max-filesize','100000000','--max-time','90',
                        '-r',f'{start}-{end}',url,'-o',raw],check=True)
    assert raw.stat().st_size==end-start+1
    # The range starts on a BGZF block boundary, possibly inside a record.
    with raw.open('rb') as f,(WORK/f'chr{c}.aa.tsv').open('w') as dest:
        dest.write('bp\tid\tref\talt\taa\n')
        buf=None
        first,last=None,None
        while True:
            header=f.read(18)
            if len(header)!=18:
                break
            size=struct.unpack('<H',header[-2:])[0]+1
            block=header+f.read(size-18)
            if len(block)!=size:
                break
            data=zlib.decompress(block,31)
            if buf is None:
                if b'\n' not in data:
                    continue
                buf,data=b'',data.split(b'\n',1)[1]
            *lines,buf=(buf+data).split(b'\n')
            for line in lines:
                row=line.split(b'\t',8)
                pos=int(row[1])
                first=first or pos
                last=pos
                if lo<=pos<=hi and len(row[3])==len(row[4])==1:
                    aa=next((v[3:].split(b'|')[0] for v in row[7].split(b';') if v.startswith(b'AA=')),b'.')
                    dest.write(b'\t'.join(row[1:5]+[aa]).decode()+'\n')
        assert first<lo and last>hi
    print(c,start,end,first,last)

if __name__=='__main__':
    for args in [(5,146188475,151955813),(15,78349337,88453736)]:
        fetch(*args)
