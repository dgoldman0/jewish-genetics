"""Record additional computational inputs and check every Beagle job hash."""
from regions import *

def run():
    e=Evidence(HERE)
    e.manifest={r['source']:r for r in table('inputs')}
    for base,names in [(G,['frozen','lock']),(E,['alignment','recovery'])]:
        for name in names:
            e.table(base,name,BEHAR+', '+SITES+', '+KG)
    assert digest(G/'outputs/frozen.tsv')==table('lock',G)[0]['sha256']
    for file in [G/'background.py',G/'forecast.py',E/'model.py',E/'panel.py',C/'config.py']:
        e.bind(file,'Background and sample definitions')
    lib=D/'work/mslibs'
    for pat,src in [('msprime/_msprime*.so','msprime 1.3.4'),('_tskit*.so','tskit 0.6.4')]:
        path,=lib.glob(pat)
        e.bind(path,src)
    for q in TESTS:
        folder=WORK/f"p{q['test']}"
        e.bind(folder/'input.npz',BEHAR+', '+KG+' masked control inputs')
        e.bind(folder/'run0_0.vcf.gz','Beagle 5.5, phased background chromosomes')
    for r in table('phasing'):
        directory=WORK/('p'+r['test'])
        for key,name in [('phased','run{slot}_{run}.npy'),('genotype','side{slot}.vcf'),('map','map')]:
            assert digest(directory/name.format(**r))==r[key+'_sha256']
    e.close()
    print(len(e.manifest),'source entries')

if __name__=='__main__':
    run()
