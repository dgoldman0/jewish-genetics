"""Recover a closed transfer using a small, indexed CRAM container in a separate file."""
import argparse
from hashlib import sha256
from pathlib import Path
from urllib.request import Request,urlopen
import subprocess
import shutil
from shared import WORK, RUNS, lanes, rows, save, require, prepare
from blocks import boundaries


def restore(run):
    r = lanes()[run]
    lane = WORK/run
    raw = lane/'attempt1'/(Path(r['url']).name+'.part')
    failures = rows(raw.parent/'corrupt.tsv')
    bounds = boundaries(run)
    # Keep the failed full transfer and any live aria2 state untouched.
    require(raw.stat().st_size==int(r['bytes']) and
            not raw.with_name(raw.name+'.aria2').exists() and
            prepare.sha(raw)==failures[0]['received_sha256'] and
            'download completed' in (raw.parent/'fetch.log').read_text(),raw)
    require(sum(int(t['end_exclusive'])-int(t['first_byte']) for t in failures)<5000000,
            'Small indexed requests only')
    out = lane/'recovered.cram'
    require(not out.exists(),'Recovery already present')
    tmp = lane/'recovered.pending'
    shutil.copyfile(raw,tmp)
    data = []
    with tmp.open('r+b') as fp:
        for f in failures:
            k = int(f['container'])
            lo,hi = bounds[k:k+2]
            require((lo,hi)==(int(f['first_byte']),int(f['end_exclusive'])) and
                    0<hi-lo<1000000 and f['run']==run,'Index boundaries')
            name = 'bytes='+str(lo)+'-'+str(hi-1)
            req = Request(r['url'],headers={'Range':name,'Accept-Encoding':'identity'})
            # One sub-megabyte range in isolation, never an aria2 resume or a bulk stream.
            with urlopen(req,timeout=35) as response:
                require(response.status==206 and
                        response.headers['Content-Range']==name.replace('=',' ')+'/'+r['bytes'],
                        ('Unexpected range',response.status,response.headers.get('Content-Range')))
                block = response.read(hi-lo+1)
            require(len(block)==hi-lo,'Short block')
            fp.seek(lo)
            before = fp.read(hi-lo)
            changes = sum(x!=y for x,y in zip(before,block,strict=True))
            require(changes>0,'Same failed block')
            fp.seek(lo)
            fp.write(block)
            data.append(dict(**f,block_bytes=len(block),changed_bytes=changes,
                             block_sha256=sha256(block).hexdigest()))
    with tmp.open('rb') as stream:
        import hashlib
        require(tmp.stat().st_size==int(r['bytes']) and
                hashlib.file_digest(stream,'md5').hexdigest()==r['md5'],'Full ENA digest')
    h = prepare.sha(tmp)
    subprocess.run(['samtools','view','-u','-o','/dev/null',str(tmp)],check=True)
    save(lane/'recovery.tsv',[dict(**t,recovered_md5=r['md5'],recovered_sha256=h) for t in data])
    tmp.rename(out)
    print('Verified',run,h,data,flush=True)


if __name__=='__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('run',choices=RUNS)
    restore(ap.parse_args().run)
