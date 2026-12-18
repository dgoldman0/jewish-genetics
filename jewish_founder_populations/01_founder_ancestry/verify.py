"""Replay the two numerical comparisons from the compact records."""
from analyze import HERE,OUT,local,between,decisions
from public import read,audit,replay

audit(HERE)
alignment=read(OUT/'alignment.tsv')
assert len(alignment)==102 and [r['test'] for r in alignment[:2]]==['18','27']
assert float(alignment[0]['r'])<.90<float(alignment[1]['r']) and alignment[1]['over_40']=='0'
assert all(abs(float(r['r'])+float(r['reversed']))<1e-8 for r in alignment)
grid=read(OUT/'grid.tsv')
assert [int(r['chrom']) for r in grid]==list(range(1,23))
assert [sum(int(r[k]) for r in grid) for k in ['search','check']]==[55613,71223]
stats={k:int(v) for k,v in read(OUT/'counts.tsv')[0].items()}
assert stats['pairs']==467*466//2 and stats['participants']==467
assert len(read(OUT/'permutations.tsv'))==999 and len(read(OUT/'continuity.tsv'))==11
a,b=local(),between()
assert a[0]['n']==stats['passed'] and a[-1]['n']==stats['candidates']
assert sum(int(r['sites']) for r in read(OUT/'chromosomes.tsv') if r['test']=='primary')==stats['complete']
replay(HERE,'local',a)
replay(HERE,'between',b)
replay(HERE,'decisions',decisions(a,b))
assert decisions(a,b)==[dict(alignment=False,continuity=True,local_supported=False,replicated=False)]
print('Founder ancestry and the two independent cohorts verified.')
