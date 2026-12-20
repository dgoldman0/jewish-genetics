"""Verify, align and release a single small run. Preserve pre-deduplication records."""
import argparse
from pathlib import Path
from urllib.parse import unquote
import re
import subprocess
from shared import WORK, PILOT, RUNS, lanes, transfer_record, require, prepare, rows, save


def read_group(path):
    header = subprocess.check_output(['samtools','view','-H','--no-PG',str(path)],text=True)
    rg, = [dict(x.split(':',1) for x in s.split('\t')[1:]) for s in header.splitlines()
           if s.startswith('@RG\t')]
    return rg


def mapped_reads(path):
    subprocess.run(['samtools','quickcheck',str(path)],check=True)
    a = int(subprocess.check_output(['samtools','view','-c',str(path)]))
    b = int(subprocess.check_output(['samtools','view','-c','-F','2820','-q','30',
                                     '-e','rname == "3"',str(path)]))
    require(a==b and a>0,'Mapped chr3 records')
    return a


def timing(root,key):
    line = (root/(key+'.time')).read_text().splitlines()[-1]
    secs,mem = line.split()
    return float(secs),int(mem)


def measured(lane,step,run,raw):
    subprocess.run(['/usr/bin/time','-f','%e %M','-o',step+'.time','bash','../../map.sh',
                    step,run,raw.name],cwd=lane,check=True)


def process(run):
    lane = WORK/run
    r, = rows(lane/'verified.tsv')
    require(all(r[k]==v for k,v in transfer_record(run).items()),run)
    raw = lane/Path(r['url']).name
    group = read_group(raw)
    require(group['ID']==unquote(raw.stem) and group['SM']=='lbancient7252122'
            and group['LB']=='20625865',(run,group))
    require(raw.stat().st_size==int(r['size_bytes']) and prepare.sha(raw)==r['sha256'],run)
    require(prepare.sha(PILOT/'work/local/usr/bin/AdapterRemoval')==
            '3f735507023212582989b759b4f89f82bf85da957d29056769d48f6282c2e1bd','Adapter')
    fq,sai,bam = (lane/k for k in ('merged.fq','mapped.sai','sorted.bam'))
    if not fq.exists() and not bam.exists():
        measured(lane,'merge',run,raw)
    text = (lane/'lane.settings').read_text()
    def count(key):
        return int(re.search('^'+key+r': (\d+)$',text,re.M)[1])
    pairs = count('Total number of read pairs')
    merged = count('Number of full-length collapsed pairs')+count('Number of truncated collapsed pairs')
    require(int(lanes()[run]['reads'])==2*pairs and
            merged==int((lane/'merged.count').read_text()) and 0<merged<=pairs,'Merged pairs')
    if not sai.exists() and not bam.exists():
        measured(lane,'aln',run,raw)
    if not bam.exists():
        measured(lane,'samse',run,raw)
    frag = mapped_reads(bam)
    rg = read_group(bam)
    require(rg['ID']==run and rg['SM']=='QED-7' and rg['LB']==r['library'],'Mapped group')
    sizes = [p.stat().st_size for p in (raw,fq,sai,bam)]
    stages = [timing(lane,k) for k in ('fetch','merge','aln','samse')]
    row = dict(**r,sample_alias=group['SM'],run_alias=group['ID'],library_code=group['LB'],
               pairs=pairs,merged=merged,mapped=frag,fastq_bytes=sizes[1],sai_bytes=sizes[2],
               sorted_bytes=sizes[3],sorted_sha256=prepare.sha(bam),stage_bytes=sum(sizes),
               fetch_s=stages[0][0],merge_s=stages[1][0],aln_s=stages[2][0],samse_s=stages[3][0],
               peak_kib=max(m for _,m in stages))
    save(lane/'complete.tmp',[row])
    (lane/'complete.tmp').replace(lane/'complete.tsv')
    verify(run)
    print('Complete',row,flush=True)
    # Release the verified source and intermediates only after preserving the alignment.
    for path in (raw,fq,sai):
        path.unlink()


def verify(run):
    lane = WORK/run
    r, = rows(lane/'complete.tsv')
    bam = lane/'sorted.bam'
    require(all(r[k]==v for k,v in transfer_record(run).items()) and
            prepare.sha(bam)==r['sorted_sha256'] and mapped_reads(bam)==int(r['mapped']),run)
    return r


if __name__=='__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('run',choices=RUNS)
    ap.add_argument('action',choices=('process','verify'))
    a = ap.parse_args()
    (process if a.action=='process' else verify)(a.run)
