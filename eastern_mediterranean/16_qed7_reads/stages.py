"""Record stage sizes and retain chromosome 3 checkpoints before releasing temporary inputs."""
import argparse
import re
import hashlib
from pathlib import Path
from archive import WORK, OUT, rows, save, require


def digest(path):
    with path.open('rb') as stream:
        return hashlib.file_digest(stream,'sha256').hexdigest()


def verify_counts(name):
    row, = rows(OUT/(name+'_counts.tsv'))
    require(digest(WORK/(name+'.npz')) == row['counts_sha256'], 'Count digest')
    return row


def qed():
    r = verify_counts('QED-7')
    source, = rows(OUT/'ERR3210477_verified.tsv')
    raw = WORK/Path(source['url']).name
    require(digest(raw) == source['sha256'] and digest(WORK/'align.bam') == r['bam_sha256'], 'Read digest')
    for label in ('pilot_fetch','merge','aligned'):
        require((WORK/(label+'.rc')).read_text().strip()=='0', label)
    header = (WORK/'source.sam').read_text().splitlines()
    g, = [dict(tag.split(':',1) for tag in line.split('\t')[1:]) for line in header if line.startswith('@RG\t')]
    require(g['SM']=='lbancient7252122' and g['ID']=='24765_2#9', 'ENA run and sample aliases')
    text = (WORK/'lane.settings').read_text()
    def value(key):
        return int(re.search('^'+key+r': (\d+)$',text,re.M)[1])
    pairs = value('Total number of read pairs')
    merged = value('Number of full-length collapsed pairs')+value('Number of truncated collapsed pairs')
    require(2*pairs==18354828 and merged==int((WORK/'fragments.count').read_text()), 'Lane size')
    require(int((WORK/'align.count').read_text())==int(r['mapped']), 'Chromosome 3 total')
    data = dict(run=source['run'],sample=g['SM'],group=g['ID'],library_code=g['LB'],pairs=pairs,
                merged=merged, prefix=100000, prefix_mapped=int((WORK/'pilot.count').read_text()),
                fastq_bytes=(WORK/'merged.fq').stat().st_size, sai_bytes=(WORK/'align.sai').stat().st_size,
                sorted_bytes=(WORK/'align.sorted.bam').stat().st_size,
                sorted_sha256=digest(WORK/'align.sorted.bam'), deduplicated=r['mapped'])
    save(OUT/'alignment.tsv',[data])
    return [raw, *(WORK/f for f in ('merged.fq','prefix.fq','pilot.sai','align.sai'))]


def erfurt():
    r = verify_counts('I14741')
    pins = rows(OUT/'I14741_verified.tsv')
    require(len(pins)==2 and r['bam_sha256']==pins[0]['sha256'], 'Erfurt files')
    results = []
    for row in pins:
        p = WORK/Path(row['url']).name
        require(p.name in ('I14741.AG.TW.bam','I14741.AG.TW.bam.bai') and digest(p)==row['sha256'], p.name)
        results.append(p)
    return results


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('stage',choices=('qed','erfurt'))
    ap.add_argument('--release-completed',action='store_true')
    args=ap.parse_args()
    files = qed() if args.stage=='qed' else erfurt()
    require(all(f.is_file() and f.parent==WORK for f in files),'Missing stage input')
    if args.release_completed:
        for path in files:
            path.unlink()
    print([p.name for p in files], 'released' if args.release_completed else 'verified')


if __name__=='__main__':
    main()
