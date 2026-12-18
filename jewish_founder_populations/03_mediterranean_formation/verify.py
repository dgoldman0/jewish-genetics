from analyze import calculate,estimate,np
from sources import HERE,OUT,AXES,archive,Evidence
from public import read,replay,audit
audit(HERE)
replay(HERE,'archive',archive(Evidence(HERE)))
old=read(OUT/'archive.tsv')
assert len(old)==30 and all(r['target']=='Norwich_clean' for r in old if r['sites']=='corrected')
qc=read(OUT/'validation_roster.tsv')
assert sum(r['assay']=='Shotgun' and r['assessment']=='Pass' for r in qc)==5
assert len(read(OUT/'roster.tsv'))==19
t=calculate()
for k,rows in t.items():
    replay(HERE,k,rows)
for r in t['predictions']:
    assert 0<=r['morocco']<=1 and 0<=r['europe_three']<=1-r['morocco']+1e-10
    if r['variant']=='primary':
        assert r['n']==dict(all=107825,tv=18940)[r['markers']]
    gain=sum(r[key+'_two']**2-r[key+'_three']**2 for key in ['guanche','neolithic'])
    assert abs(gain-r['improvement'])<1e-15
# A noise-free model must recover the imposed interior solution on each deletion.
rows=[r for r in read(OUT/'products.tsv') if r['target']=='Core' and r['markers']=='all' and r['variant']=='primary']
def matrix(label):
    return np.array([[float(r[k]) for k in AXES] for r in rows if r['source']==label])
n=np.array([int(r['n']) for r in rows if r['source']=='Target'])
for bg in ('Spain','Sicily','Abruzzo'):
    a,b,c=src=[matrix(k) for k in ['Levant',bg,'Morocco']]
    _,u,w,_,s,*_=estimate(.55*a+.35*b+.1*c,src,n)
    assert np.allclose(u,.35) and np.allclose(w,.10) and abs(s).max()<1e-10
print('Archived fits, common-site predictions, simulations and noise-free controls verified.')
