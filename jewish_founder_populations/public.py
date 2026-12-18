"""File checks and numerical utilities for the public founder population studies."""
import csv
from hashlib import sha256
from pathlib import Path
import numpy as np

TRACK = Path(__file__).resolve().parent
ROOT = TRACK.parent
TS = ROOT/'medieval_tsarfat/02_diaspora_ibd_and_european_source'
EAST = ROOT/'medieval_jewish_diaspora/03_eastern_affinity'
MED = ROOT/'medieval_jewish_diaspora/04_sepharad_segments'
ITA = ROOT/'medieval_jewish_diaspora/06_italian_ashkenazi'
DEM = ROOT/'medieval_tsarfat/03_demographic_separation'
SHARED = ROOT/'shared_public'
AADR = 'AADR v66.p1 GRCh37, doi:10.7910/DVN/FFIDCW'
BEHAR = 'Behar et al. 2013, Estonian Biocentre khazar3'
BRAY = 'Bray et al. 2010, GEO GSE23636'
SITES = 'PRJEB107193, PRJEB53475, PRJEB106907'
COHORT = 'Gladstein and Hammer 2019, '+BRAY+', '+SITES

def read(path):
    with path.open() as f:
        return list(csv.DictReader(f, delimiter='\t'))

def dump(path, rows, fields=None):
    path.parent.mkdir(exist_ok=True, parents=True)
    rows=list(rows)
    with path.open('w') as f:
        writer=csv.DictWriter(f, fieldnames=fields or list(rows[0]), delimiter='\t', lineterminator='\n')
        writer.writeheader()
        for r in rows:
            writer.writerow({k:format(v,'.12g') if isinstance(v,(float,np.floating)) else v for k,v in r.items()})

def digest(p):
    h=sha256()
    with p.open('rb') as f:
        for part in iter(lambda:f.read(2**20),b''):
            h.update(part)
    return h.hexdigest()

class Evidence:
    def __init__(self, folder):
        self.out=folder/'outputs'
        self.manifest={}
        self.work=folder/'work'

    def bind(self,p,source,expected=None):
        key=p.relative_to(ROOT).as_posix()
        assert p.resolve()==p and p.is_file(),key
        h=digest(p)
        if expected is not None:
            assert h==expected,(key,h,expected)
        self.manifest[key]=dict(source=key,accession=source,size_bytes=p.stat().st_size,sha256=h)
        return p

    def table(self,base,name,source):
        return read(self.bind(base/'outputs'/(name+'.tsv'),source))

    def save(self,name,rows,fields=None):
        dump(self.out/(name+'.tsv'),rows,fields)

    def close(self):
        self.save('inputs',[self.manifest[k] for k in sorted(self.manifest)])

def audit(folder):
    rows=read(folder/'outputs/inputs.tsv')
    assert len(set(r['source'] for r in rows))==len(rows)>0
    count=0
    for r in rows:
        p=ROOT/r['source']
        assert p.resolve()==p and p.is_relative_to(ROOT) and r['accession']
        assert len(bytes.fromhex(r['sha256']))==32 and int(r['size_bytes'])>0
        if p.exists():
            assert digest(p)==r['sha256'] and p.stat().st_size==int(r['size_bytes']),p
            count+=1
        else:
            assert 'work' in p.parts or p.is_relative_to(SHARED) or p.is_relative_to(ROOT/'tools'),p
    print(f'{count}/{len(rows)} source files rehashed. {len(rows)-count} workstation-only inputs recorded.')

def corr(a,b):
    a=a-a.mean()
    b=b-b.mean()
    return (a@b)/np.sqrt((a@a)*(b@b))

def standardized(a):
    y=a-a.mean()
    return y/np.linalg.norm(y)

def freq(x):
    return np.where(x<3,x,0).sum(0)*.5/np.maximum(1,(x<3).sum(0))

def at_least(null,value):
    return (1+int(np.count_nonzero(null>=value-1e-12)))/(1+len(null))

def replay(folder,name,rows):
    stored=read(folder/'outputs'/(name+'.tsv'))
    rows=list(rows)
    assert len(stored)==len(rows),name
    for a,b in zip(stored,rows):
        assert a.keys()==b.keys(),name
        for k,v in b.items():
            if isinstance(v,(float,np.floating)):
                assert np.isclose(float(a[k]),v,rtol=1e-9,atol=1e-10),(name,k,a[k],v)
            else:
                assert a[k]==str(v),(name,k,a[k],v)
