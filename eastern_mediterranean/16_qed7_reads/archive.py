"""Identify the public QED-7 runs and verify every small ENA index before budgeting."""
from pathlib import Path
import csv
import gzip
import hashlib
import io
import time
from urllib.request import urlopen
from concurrent.futures import ThreadPoolExecutor

HERE = Path(__file__).resolve().parent
OUT = HERE / 'outputs'
WORK = HERE / 'work'
URL = ('https://www.ebi.ac.uk/ena/portal/api/filereport?accession=ERS3189338&result=read_run'
       '&fields=study_accession,sample_accession,secondary_sample_accession,sample_alias,'
       'experiment_accession,run_accession,library_name,read_count,base_count,submitted_ftp,'
       'submitted_bytes,submitted_md5,fastq_bytes&format=tsv')


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def save(path, data):
    path.parent.mkdir(parents=True, exist_ok=True)
    table = list(data)
    with path.open('w', newline='') as fp:
        out = csv.DictWriter(fp, fieldnames=list(table[0]), delimiter='\t', lineterminator='\n')
        out.writeheader()
        out.writerows(table)


def rows(path):
    with path.open(newline='') as fp:
        return list(csv.DictReader(fp, delimiter='\t'))


def small(url, path):
    if not path.exists():
        path.parent.mkdir(parents=True, exist_ok=True)
        for i in range(4):
            try:
                with urlopen(url, timeout=20) as req:
                    data = req.read(1024*1024)
                require(0 < len(data) < 1024*1024, url)
                path.write_bytes(data)
                break
            except OSError:
                if i == 3:
                    raise
                time.sleep(2+i)
    return path.read_bytes()


def inspect(r):
    run = r['run_accession']
    path, idx = r['submitted_ftp'].replace('#', '%23').split(';')
    size, n = map(int, r['submitted_bytes'].split(';'))
    md5, chk = r['submitted_md5'].split(';')
    require(r['sample_accession']=='SAMEA5382965' and r['secondary_sample_accession']=='ERS3189338'
            and r['study_accession']=='PRJEB31618' and r['library_name']=='NT1254809F'
            and path.startswith('ftp.sra.ebi.ac.uk/vol1/run/ERR321/'+run+'/') and idx==path+'.crai', r)
    data = small('https://'+idx, WORK/(run+'.cram.crai'))
    require(len(data)==n and hashlib.md5(data).hexdigest()==chk, idx)
    records = [list(map(int, line.split())) for line in gzip.decompress(data).splitlines()]
    require(all(len(v)==6 for v in records), run)
    return dict(run=run, study=r['study_accession'], sample=r['secondary_sample_accession'],
                biosample=r['sample_accession'], experiment=r['experiment_accession'],
                library=r['library_name'], reads=r['read_count'], bases=r['base_count'],
                url='http://'+path, bytes=size, md5=md5, index_bytes=n, index_md5=chk,
                index_sha256=hashlib.sha256(data).hexdigest(), slices=len(records),
                unplaced=sum(x[0]==-1 for x in records), indexed_references=','.join(
                    map(str,sorted({x[0] for x in records}))))


def main():
    meta = small(URL, WORK/'ena.tsv')
    items = sorted(csv.DictReader(io.StringIO(meta.decode()), delimiter='\t'), key=lambda r:r['run_accession'])
    require(len(items)==len({r['run_accession'] for r in items})==7, 'ENA sample')
    with ThreadPoolExecutor(max_workers=3) as pool:
        results = list(pool.map(inspect, items))
    save(OUT/'archive.tsv', results)
    print(sum(r['bytes'] for r in results), sum(r['index_bytes'] for r in results),
          sum(int(r['reads']) for r in results), [(r['run'], r['slices'], r['unplaced']) for r in results])


if __name__ == '__main__':
    main()
