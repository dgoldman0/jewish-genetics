from collections import Counter
from analyze import calculate,HERE,OUT,MED,read,NETWORK
from public import audit,replay,ITA

audit(HERE)
t=calculate()
for k,rows in t.items():
    replay(HERE,k,rows)
calls=read(OUT/'segments.tsv')
assert [r for r in calls if r['panel']!='Bulgaria']==[r for r in read(ITA/'outputs/segments.tsv') if r['panel'] in ('Italy','Turkey')]
book=read(MED/'outputs/people.tsv')
assert sum(r['panel']=='Bulgaria' for r in book)==8
assert sum(r['panel']=='Europe_Seph_unresolved' for r in book)==1
assert all(book[int(r['left'])]['panel']==r['panel'] and (r['passes']=='True')==
           (int(r['unused'])>=75 and int(r['opposite'])*100<=int(r['unused'])) for r in calls)
assert Counter(r['panel'] for r in calls if r['method']=='pool' and r['passes']=='True')==dict(Italy=56,Bulgaria=37,Turkey=18)
for r in t['sharing']:
    assert abs((r['first_cm']+r['second_cm'])*r['balance']-r['first_cm']+r['second_cm'])<1e-10
    assert r['first_segments']+r['second_segments']==r['segments']
assert t['decisions'][0]['supported']==False
assert sum(r['defined']==43758 for r in t['tests'])==10
print('Modern call replay, medieval sharing, exact allocations and omissions verified.')
