from analyze import HERE,OUT,calculate
from public import audit,replay,read,ITA
from collections import Counter
audit(HERE)
t=calculate()
for k,rows in t.items():
    replay(HERE,k,rows)
a=read(OUT/'medieval.tsv')
assert Counter(r['group'] for r in a)==dict(Erfurt_ME=560,Erfurt_EU=150,Tarrega_western=62,Tarrega_Iberian=30)
assert all(0<=int(r['tv_n'])<=int(r['n']) and abs(float(r['adv']))<=int(r['n']) for r in a)
b=read(OUT/'modern.tsv')
orig=read(ITA/'outputs/segments.tsv')
assert [{k:r[k] for k in orig[0]} for r in b]==[r for r in orig if r['panel'] in ('Italy','Turkey','Morocco','Ashkenazi') and r['passes']=='True']
z=read(OUT/'observed.tsv')
assert all(r['dosage']=='111' for r in t['phase_examples']) and {r['common'] for r in t['phase_examples']}=={0,2}
assert [(int(r['segment']),r['person']) for r in z if r['assay']!='capture']==[(r['segment'],r['person']) for r in t['intersections'] if r['observed']]
print('Three-pair intersections and permutations verified.')
