"""Record failures, wall times and resource measurements from the host."""
from shared import RUNS,WORK,OUT,rows,save,require
from lane import timing


def measurements():
    for k in RUNS:
        root = WORK/k
        for directory in sorted(root.glob('attempt*'))+[root]:
            if not (directory/'fetch.time').exists():
                continue
            sec,mem = timing(directory,'fetch')
            text = (directory/'fetch.log').read_text(errors='replace')
            if directory==root:
                label = 'verified'
            elif 'download completed' in text:
                label = 'failed_digest'
            else:
                label = 'partial_preserved'
            yield dict(run=k,stage=label,seconds=sec,peak_kib=mem,
                       attempts=text.count('Download Results:'),
                       stalled_connections=text.count('Too slow Downloading speed'),
                       recovered=int((root/'recovery.tsv').exists()))
        if (root/'restore.time').exists():
            sec,mem = timing(root,'restore')
            yield dict(run=k,stage='restore',seconds=sec,peak_kib=mem,attempts='NA',
                       stalled_connections='NA',recovered=1)
    for k in ('count','evaluate','replay'):
        sec,mem = timing(WORK,k)
        yield dict(run='six',stage=k,seconds=sec,peak_kib=mem,attempts='NA',
                   stalled_connections='NA',recovered='NA')


def damaged():
    for k in RUNS:
        pin, = rows(WORK/k/'complete.tsv')
        if (WORK/k/'recovery.tsv').exists():
            for t in rows(WORK/k/'recovery.tsv'):
                require(t['recovered_sha256']==pin['sha256'] and t['recovered_md5']==pin['md5'],k)
                yield t


if __name__=='__main__':
    save(OUT/'performance.tsv',measurements())
    blocks=list(damaged())
    if blocks:
        save(OUT/'recovery.tsv',blocks)
