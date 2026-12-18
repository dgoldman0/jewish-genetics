from analyze import HERE,OUT,calculate,allocations,read,ASH,REGIONS,np
from public import replay,audit,ITA

audit(HERE)
rows=read(OUT/'segments.tsv')
panels={ASH,*REGIONS[2:]}
assert [r for r in rows if r['panel'] in panels]==[r for r in read(ITA/'outputs/segments.tsv') if r['panel'] in panels]
assert all((r['passes']=='True')==(int(r['unused'])>=75 and int(r['opposite'])*100<=int(r['unused'])) for r in rows)
a=allocations()
assert a.shape==(48620,18) and np.allclose(a.sum(1),0) and np.allclose(a[0],-a[-1])
t=calculate()
for k,v in t.items():
    replay(HERE,k,v)
assert t['within'][0]['segments']==99
x=t['sharing'][:12]
assert [r['segments'] for r in x]==[0,2,1,2,0,0,0,0,0,1,0,1]
assert sum(r['pairs'] for r in x[:2])==342 and sum(r['pairs'] for r in x[2:8])==1260
check=x[0]['cm_per_pair']-x[1]['cm_per_pair']-sum(u['cm_per_pair']-v['cm_per_pair'] for u,v in zip(x[2:8:2],x[3:8:2]))/3
assert np.isclose(t['tests'][0]['difference'],check)
assert all(len({r['survival'] for r in t['equivalence'] if r['min_cm']==c})==1 for c in (8,12,16))
assert len(t['omissions'])==148 and len(t['individuals'])==18 and not t['decisions'][0]['joint_support']
print('Geographic contrasts, correlation tests, sensitivity simulations and length equivalence verified.')
