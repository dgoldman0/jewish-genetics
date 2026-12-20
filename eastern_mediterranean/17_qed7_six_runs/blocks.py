"""Check a closed, failed ENA transfer against the published CRAM index. Read only."""
import argparse
import gzip
from pathlib import Path
import subprocess
import hashlib
from shared import WORK, RUNS, lanes, require, prepare, save


def boundaries(run):
    r = lanes()[run]
    index = WORK/(run+'.cram.crai')
    require(prepare.sha(index)==r['index_sha256'],index)
    with gzip.open(index,'rt') as fp:
        offsets = [int(s.split()[3]) for s in fp]
    require(len(offsets)==int(r['slices']) and offsets==sorted(set(offsets)),'One slice per container')
    # The CRAM 3.0 EOF marker occupies 38 bytes.
    return [*offsets,int(r['bytes'])-38]


def check_file(run,path):
    source = lanes()[run]
    require(path.is_file() and not path.with_name(path.name+'.aria2').exists()
            and path.stat().st_size==int(source['bytes']),'Only closed, full-size files')
    offsets = boundaries(run)
    with path.open('rb') as stream:
        digest = hashlib.file_digest(stream,'md5').hexdigest()
        require(digest!=source['md5'],'Already correct')
        stream.seek(0)
        start = stream.read(offsets[0])
        stream.seek(offsets[-1])
        end = stream.read()
        require(start[:6]==b'CRAM\x03\x00' and len(end)==38,'CRAM version or EOF')
        bad = []
        def inspect(lo,hi):
            stream.seek(offsets[lo])
            data = stream.read(offsets[hi]-offsets[lo])
            rc = subprocess.run(['samtools','view','-u','-o','/dev/null','-'],
                                input=start+data+end,stderr=subprocess.PIPE)
            if rc.returncode==0:
                return
            if hi-lo==1:
                bad.append((lo,hi))
                print(run,'failed container',lo,rc.stderr[:140],flush=True)
                require(len(bad)<32,'Many unreadable containers')
            else:
                mid = (lo+hi)//2
                inspect(lo,mid)
                inspect(mid,hi)
        for k in range(0,len(offsets)-1,48):
            inspect(k,min(k+48,len(offsets)-1))
    digest2 = prepare.sha(path)
    require(bad,'No corrupt containers identified')
    return [dict(run=run,received_md5=digest,received_sha256=digest2,
                 bytes=path.stat().st_size,container=lo,first_byte=offsets[lo],
                 end_exclusive=offsets[hi]) for lo,hi in bad]


if __name__=='__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('run',choices=RUNS)
    ap.add_argument('file',type=Path)
    args = ap.parse_args()
    save(args.file.parent/'corrupt.tsv',check_file(args.run,args.file))
