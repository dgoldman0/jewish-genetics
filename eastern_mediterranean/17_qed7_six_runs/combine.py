"""Merge all chromosome 3 alignments from one library, then remove duplicates once."""
import argparse
from pathlib import Path
import subprocess
import os
import shutil
from shared import OUT, WORK, PILOT, RUNS, FIRST, prepare, save, rows, require
from lane import verify, mapped_reads
import pysam
import extract


def command(*args):
    subprocess.run(['samtools',*map(str,args)],check=True)


def sources():
    first, = rows(PILOT/'outputs/alignment.tsv')
    original = PILOT/'work/align.sorted.bam'
    require(prepare.sha(original)==first['sorted_sha256'],'Pilot pre-deduplication file')
    lanes = [verify(run) for run in RUNS]
    save(OUT/'lanes.tsv',lanes)
    mapped = mapped_reads(original)
    require(mapped>=int(first['deduplicated']),'Pilot duplicate count')
    return [original,*[WORK/k/'sorted.bam' for k in RUNS]], [mapped,*[int(r['mapped']) for r in lanes]]


def combine():
    paths, counts = sources()
    merged, dst = WORK/'together.bam',WORK/'align.bam'
    if not dst.exists():
        if not merged.exists():
            temp = WORK/'together.partial.bam'
            command('merge','-@','2','-o',temp,*paths)
            command('quickcheck',temp)
            temp.replace(merged)
        require(mapped_reads(merged)==sum(counts),'Combined alignments')
        tmp = WORK/'joint.partial.bam'
        # All groups have the same library. The default duplicate key ignores read groups.
        command('markdup','-r','-s',merged,tmp)
        command('quickcheck',tmp)
        tmp.replace(dst)
    command('index',dst)
    with pysam.AlignmentFile(str(dst),'rb') as bam:
        require({g['ID'] for g in bam.header.to_dict()['RG']}==set([FIRST,*RUNS]),'Run IDs')
        final = dict.fromkeys([FIRST,*RUNS],0)
        for r in bam.fetch('3'):
            require(not r.flag & (4|256|512|1024|2048),'Output flags')
            final[r.get_tag('RG')] += 1
    records = []
    for (run,kept),n in zip(final.items(),counts,strict=True):
        require(0<kept<=n,'Retained reads')
        records.append(dict(run=run,mapped=n,retained=kept,removed=n-kept))
    require(sum(final.values())==mapped_reads(dst),'Joint records')
    save(OUT/'duplicates.tsv',records)
    print(records,flush=True)


def counts(prior,wide):
    extract.WORK,extract.OUT = WORK,OUT
    extract.extract('QED-7',prior,wide)
    previous = PILOT/'outputs/I14741_counts.tsv'
    row, = rows(previous)
    source = extract.valid(PILOT/'work/I14741.npz',row['counts_sha256'])
    dst = WORK/'I14741.npz'
    if not dst.exists():
        os.link(source,dst)
    extract.valid(dst,row['counts_sha256'])
    shutil.copyfile(previous,OUT/previous.name)
    old, = rows(OUT/'QED-7_counts.tsv')
    extract.valid(WORK/'QED-7.npz',old['counts_sha256'])
    require(int(old['mapped'])==sum(int(r['retained']) for r in rows(OUT/'duplicates.tsv')),
            'Merged counts')
    merged = WORK/'together.bam'
    if merged.exists():
        merged.unlink()


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('prior',type=Path)
    parser.add_argument('wide',type=Path)
    args=parser.parse_args()
    OUT.mkdir(exist_ok=True)
    combine()
    counts(args.prior,args.wide)
