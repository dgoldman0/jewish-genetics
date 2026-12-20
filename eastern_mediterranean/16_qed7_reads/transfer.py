"""One pilot run or the Erfurt alignment. Reuse the four-connection transfer routine."""
import argparse
import sys
from time import monotonic
from urllib.parse import urlsplit
from archive import HERE, OUT, WORK, require, rows, save

sys.path.insert(0, str(HERE.parent/'08_iznik_infant'))
import prepare


def selection(name):
    if name=='I14741':
        return rows(HERE.parent/'07_erfurt_zeytinliada/outputs/I14741_files.tsv')
    r = min(rows(OUT/'archive.tsv'), key=lambda x: int(x['bytes']))
    require(name==r['run']=='ERR3210477', 'Only the pilot lane is enabled')
    return [dict(person='QED-7', project=r['study'], sample=r['sample'], run=r['run'],
                 library=r['library'], url=r['url'].replace('http://','https://'),
                 size_bytes=r['bytes'], md5=r['md5'])]


def main(name):
    prepare.WORK = WORK
    WORK.mkdir(exist_ok=True)
    results = []
    for row in selection(name):
        start = monotonic()
        require(urlsplit(row['url']).hostname=='ftp.sra.ebi.ac.uk', row)
        # The transfer routine inserts its computed digest. Retain the older
        # digest separately for the comparison with the prior Erfurt file.
        checked = prepare.transfer({k:v for k,v in row.items() if k!='sha256'})
        if 'sha256' in row:
            require(checked['sha256']==row['sha256'], 'Earlier Erfurt digest')
        print(row['run'], row['size_bytes'], round(monotonic()-start,2), checked['sha256'], flush=True)
        results.append(checked)
    save(OUT/(name+'_verified.tsv'), results)


if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('run',choices=('ERR3210477','I14741'))
    main(ap.parse_args().run)
