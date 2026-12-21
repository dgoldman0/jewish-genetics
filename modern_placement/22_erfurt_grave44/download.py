"""Resumable public ENA transfers. Process one alignment at a time on the workstation."""
from pathlib import Path
import hashlib
import os
import signal
import subprocess
import sys
import time

from stage import HERE,WORK,S,G,check,read,digest

FILES = {
    S: ('ERR9847107',222336024,'ac40afea55decd1e850db0414f3d1fb8'),
    G: ('ERR9837046',366208297,'3feaa36b77113e2f5011c6322bf2d051')
}
ARIA = Path.home()/'jewish-genetics/tools/mamba_bio/bin/aria2c'


def transfer(p,pilot=False):
    check(digest(HERE/'READ_CHECK.md')=='b6aa087e5a6d38b8624d01c326189b4b06bc4a4f57d4f9d5d540b5cc275d5504',
          'read check registration')
    check(os.getpriority(os.PRIO_PROCESS,0)>=15 and ARIA.parents[3] in HERE.parents,'workstation')
    run,size,md5 = FILES[p]
    r, = read(WORK/(run+'.tsv'))
    expected = 'ftp.sra.ebi.ac.uk/vol1/run/'+run[:6]+'/'+run+'/'+p.split('.')[0]+'.bam'
    check(r['run_accession']==run and r['study_accession']=='PRJEB53475' and
          tuple(r[k].split(';')[0] for k in ('submitted_ftp','submitted_bytes','submitted_md5'))==
          (expected,str(size),md5),'ENA metadata')
    path = WORK/Path(expected).name
    part = path.with_name(path.name+'.part')
    state = path.with_name(path.name+'.part.aria2')
    check(not (state.exists() and not part.exists()) and not (path.exists() and
          (part.exists() or state.exists())),'inconsistent transfer state')
    check(not part.exists() or state.exists(),'partial file missing control')
    cmd = [str(ARIA),'-x','4','-s','4','-k','10M','--file-allocation=none','--max-tries=20',
           '--retry-wait=8','--timeout=45','--connect-timeout=20','--lowest-speed-limit=10K',
           '--continue=true','--auto-file-renaming=false','--auto-save-interval=5',
           '--summary-interval=10','--show-console-readout=true','--console-log-level=warn',
           '-d',str(WORK),'-o',part.name,'http://'+expected]
    t = time.monotonic()
    if not path.exists():
        for j in range(12):
            proc = subprocess.Popen(cmd)
            try:
                rc = proc.wait(timeout=23 if pilot else None)
            except subprocess.TimeoutExpired:
                proc.send_signal(signal.SIGINT)
                proc.wait()
                check(part.exists() and state.exists(),'pilot resume state')
                print('pilot saved',round(time.monotonic()-t,2),part.stat().st_blocks*512)
                return
            if rc==0 and part.exists() and not state.exists():
                break
            if pilot:
                raise RuntimeError('pilot failed')
            time.sleep(12)
        else:
            raise RuntimeError('preserve the data and aria2 control file')
    source = path if path.exists() else part
    check(source.stat().st_size==size and not state.exists(),'ENA size')
    with source.open('rb') as f:
        check(hashlib.file_digest(f,'md5').hexdigest()==md5,'ENA MD5')
    sha = digest(source)
    if source==part:
        part.rename(path)
    print(p,sha,round(time.monotonic()-t,2),'s',flush=True)
    return path,dict(person=p,run=run,study='PRJEB53475',bytes=size,md5=md5,sha256=sha,url='https://'+expected)


if __name__=='__main__':
    transfer(sys.argv[1],sys.argv[-1]=='pilot')
