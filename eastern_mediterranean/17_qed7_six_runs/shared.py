"""Paths, archive scope and immutable dependencies of the five-file extension."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
PILOT = HERE.parent/'16_qed7_reads'
WORK, OUT = HERE/'work', HERE/'outputs'
sys.path.insert(0,str(PILOT))
from archive import rows, save, require
from transfer import prepare

RUNS = ('ERR3210471','ERR3210483','ERR3210489','ERR3210495','ERR3210501')
FIRST = 'ERR3210477'


def lanes():
    data = {r['run']:r for r in rows(PILOT/'outputs/archive.tsv') if r['run'] in RUNS}
    require(tuple(data)==RUNS and sum(int(r['bytes']) for r in data.values())==3952822659 and
            sum(int(r['reads']) for r in data.values())==116888532,'Five small runs')
    for k,r in data.items():
        require(r['sample']=='ERS3189338' and r['study']=='PRJEB31618' and
                r['library']=='NT1254809F' and r['url'].startswith(
                'http://ftp.sra.ebi.ac.uk/vol1/run/ERR321/'+k+'/') and
                int(r['bytes'])<866000000 and r['slices']==r['unplaced'],r)
    return data


def transfer_record(run):
    r = lanes()[run]
    return dict(person='QED-7', project=r['study'],sample=r['sample'],run=run,
                library=r['library'],url=r['url'].replace('http://','https://'),
                size_bytes=r['bytes'],md5=r['md5'])
