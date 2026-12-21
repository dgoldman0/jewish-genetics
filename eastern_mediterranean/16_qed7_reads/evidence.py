"""Bind the ENA identifiers, software sources and GRCh37 references to the analysis."""
import sys
from hashlib import sha256
from pathlib import Path
from xml.etree import ElementTree as ET
import argparse
from archive import HERE, OUT, WORK, rows, save, require, small

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from study_paths import original, registered_metadata

BASE = 'f105bcd598dd5bc3912836b2537c09587b02de7b'
PLAN = '0cb76b07b1ae68644659e04d511d5b182f7fe0f8'
BUDGET = 'd596d9069e402b561a94205e220da4c5cd9dbdd4'
PANEL = '1000 Genomes phase 3 20130502 GRCh37'
ARCHIVE = 'AADR v66.p1 GRCh37 doi:10.7910/DVN/FFIDCW'
FA = '1000 Genomes hs37d5'
FILES = (
    (FA,'hs37d5.fa',3189750467,'65add55817fc9a5de8221caf36e84bf8670f94bef9cff7889093692b271a765d'),
    (FA,'hs37d5.fa.bwt',3137454592,'8dcb19f0ce8528fc89562482790cec94b33b7651b97211ae4a83dca55657d124'),
    (FA,'hs37d5.fa.sa',1568727304,'6bfdebd1e1d3eece02821149ebc6949581daeb6ffa43032c8405c7ae52c15463'),
    (FA,'hs37d5.fa.ann',6924,'4c78c797c578e7c548240b5306f183c42f3565dc5f67809e35bb57dca9fa8edc'),
    (FA,'hs37d5.fa.amb',106669,'9fcf626abe7dda817d6d44b90f791fc38e32400cf0cc60dcc62acb81786d2d86'),
    (FA,'hs37d5.fa.pac',784363628,'b0e4b5104a45b51218c62d24e82bfaf3453f18199aef4666ba0548e82556c6f5'),
    (PANEL,'ALL.chr3.biallelic_snps.bcf',647979915,'11167558a75a6a39bd29aab5363df23a0a7cd6fd9f10638b96cece8d0f1717b5'),
    (PANEL,'ALL.chr3.biallelic_snps.bcf.csi',137203,'edb7a4accffa982f8ad1ba1576522fcdaaad5083bdd6830ca515f54128e706b7'),
    (PANEL,'integrated_call_samples_v3.20130502.ALL.panel',55156,'b4023dc6ee2d62ee89c8d4d347db4d348e65518d66d346574cdae7a4bbd76858'),
    (ARCHIVE,'map.npz',34033190,'e686b86dbc25d98085f5db10b14ca08a4c272c2fa5901966a044e731d54da6af'),
    (ARCHIVE+' and PRJEB107193','wide/panel.npz',112237690,'419a668a8aa15879454541b8c6f4c6951aee1b0e36b679f166a63116fac06bf7'),
    ('PRJEB106907 ERR16136697','I14741.npy',14922500,'1c034fab32d5ed4177d04c82e4d93266ab1c91f25e8cb3fa17996b72449991aa'),
    ('Ubuntu resolute universe','adapterremoval_2.3.4-1build1_amd64.deb',168342,
     'f6fa61929f5ec0660fa833d1f1218829ba878f9115a77f315923fce1d87d2160'),
)

TRACK = HERE.parents[1]/'historical_network'
NETWORK = [TRACK/'06_replay/outputs'/name for name in ('people.tsv','check.tsv','audit.tsv')]
NETWORK += [TRACK/'10_network_update/network/admitted.tsv', HERE.parent/'11_marmara_network/outputs/network.tsv']


def network():
    """Audit the accepted intervals anchored at I14741, without adding any edges."""
    target = 'I14741.AG.TW'
    profiles = {r['id']:r['root'] for r in rows(NETWORK[4])}
    require(profiles[target]=='1' and profiles['QED-7.SG']=='0', 'Network roles')
    aliases = {r['person']:r['direct'] for r in rows(NETWORK[0]) if r['panel']=='medieval'}
    tests = []
    for r,t in zip(rows(NETWORK[1]),rows(NETWORK[2]),strict=True):
        require(all(r[k]==t[k] for k in ('a','b','chrom','start_bp','end_bp','source_row')), 'Network checks')
        if r['result']==t['result']=='pass':
            tests.append((aliases[r['a']],aliases[r['b']],r))
    tests += [(r['a'],r['b'],r) for r in rows(NETWORK[3]) if r['tier']=='main']
    require(len(tests)==139 and all('QED-7.SG' not in (a,b) for a,b,r in tests),'Earlier network')
    for a,b,r in tests:
        if target in (a,b):
            overlap = r['chrom']=='3' and int(r['start_bp'])<=55735226 and int(r['end_bp'])>=32919191
            yield dict(person=target, other=b if a==target else a,
                       **{k:r[k] for k in ('chrom','start_bp','end_bp','start_cm','end_cm')},
                       overlaps_proposals=int(overlap))


def archive_links():
    documents = {}
    pins = []
    for k in ('ERS3189338','ERX3238088','ERR3210477'):
        data = small('https://www.ebi.ac.uk/ena/browser/api/xml/'+k, WORK/(k+'.xml'))
        documents[k] = ET.fromstring(data)
        pins.append(dict(accession=k,file=k+'.xml',bytes=len(data),sha256=sha256(data).hexdigest()))
    s, e, r = documents.values()
    require(s.findtext('SAMPLE/TITLE')=='lbancient7252122'
            and s.find('SAMPLE').get('accession')=='SAMEA5382965'
            and s.findtext('.//SECONDARY_ID')=='ERS3189338','Sample')
    require(e.find('.//SAMPLE_DESCRIPTOR').get('accession')=='ERS3189338'
            and e.findtext('.//LIBRARY_NAME')=='NT1254809F','Experiment')
    lane, = [x for x in rows(OUT/'archive.tsv') if x['run']=='ERR3210477']
    require(r.find('.//EXPERIMENT_REF').get('accession')==lane['experiment']
            and r.find('RUN').get('alias')=='SC_RUN_24765_2#9'
            and r.find('.//FILE').get('checksum')==lane['md5'],'Run')
    save(OUT/'records.tsv',pins)


def manifest():
    def entry(source, rev, name, n, sha):
        return dict(source=source,version=rev,file=name,bytes=n,sha256=sha)
    sources = [
        '03_interval_validation/counts.py','07_erfurt_zeytinliada/outputs/I14741_files.tsv',
        '07_erfurt_zeytinliada/outputs/I14741_qc.tsv','07_erfurt_zeytinliada/outputs/burials.tsv',
        '08_iznik_infant/prepare.py','10_marmara_reads/counter.cpp','14_independent_search/outputs/lebanon.tsv',
        '15_qed7_erfurt/outputs/inputs.tsv','15_qed7_erfurt/outputs/proposals.tsv',
        '15_qed7_erfurt/outputs/recovery.tsv']
    for path,rev in [*((HERE.parent/f,BASE) for f in sources), *((f,BASE) for f in NETWORK),
                     (HERE/'DESIGN.md',PLAN),
                     (HERE/'PROJECTION.md',BUDGET)]:
        yield entry('jewish-genetics',rev,original(path.relative_to(HERE.parents[1])),*registered_metadata(path))
    for source,name,n,sha in FILES:
        yield entry(source,'public',name,n,sha)
    for r in rows(OUT/'records.tsv'):
        yield entry('ENA browser',r['accession'],r['file'],r['bytes'],r['sha256'])
    for r in rows(OUT/'archive.tsv'):
        yield entry('PRJEB31618 ERS3189338',r['run'],Path(r['url']).name+'.crai',
                    r['index_bytes'],r['index_sha256'])
    for source in ('ERR3210477','I14741'):
        for r in rows(OUT/(source+'_verified.tsv')):
            yield entry(r['project']+' '+r['sample'],r['run'],Path(r['url']).name,r['size_bytes'],r['sha256'])


if __name__=='__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--metadata',action='store_true')
    args=ap.parse_args()
    if args.metadata:
        archive_links()
    else:
        save(OUT/'network.tsv',network())
        save(OUT/'inputs.tsv',manifest())
