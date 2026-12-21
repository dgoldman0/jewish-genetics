"""Show the physical overlap and the observed opposition sites on a single GRCh37 axis."""
from stage import HERE,OUT,S,G,read,check


def figure():
    bounds = {r['region']:r for r in read(OUT/'intervals.tsv')}
    a,b = [{int(r['bp']):r for r in read(OUT/(p+'_reads.tsv')) if r['chrom']=='5'} for p in (S,G)]
    check(a.keys()==b.keys() and len(a)==26,'opposition sites')
    def x(pos):
        return 214+72*(int(pos)/1e6-76)
    parts = ['<svg xmlns="http://www.w3.org/2000/svg" width="1280" height="550" viewBox="0 0 1280 550">',
             '<title>Erfurt chromosome 5. The two matches to grave 45 overlap.</title>',
             '<desc>Twenty-six opposite male genotypes fall inside the overlap. Four positions have agreeing evidence from the original reads of both males. The woman is heterozygous at all twenty-six.</desc>',
             '<rect width="1280" height="550" fill="white"/>',
             '<g font-family="DejaVu Sans, sans-serif" fill="#183044">']
    def text(px,py,s,size=18,weight=400,align='start',color='#183044'):
        parts.append(f'<text x="{px:.2f}" y="{py}" font-size="{size}" font-weight="{weight}" text-anchor="{align}" fill="{color}">{s}</text>')
    def box(px,py,width,h,color):
        parts.append(f'<rect x="{px:.2f}" y="{py}" width="{width:.2f}" height="{h}" fill="{color}"/>')
    def dot(px,py,color):
        parts.append(f'<circle cx="{px:.2f}" cy="{py}" r="7.5" fill="{color}" stroke="white" stroke-width="1.5"/>')
    text(34,45,'Chromosome 5 in medieval Erfurt',31,700)
    text(34,81,'Two reported matches to the woman in grave 45 overlap. The males’ inferred genotypes conflict at 26 positions.',19)
    L,R = [x(bounds['overlap'][k]) for k in ('start_bp','end_bp')]
    box(L,106,R-L,286,'#eaf3f1')
    text((L+R)/2,132,'9.35 cM overlap',18,700,'middle','#145a57')
    for tick in range(76,91):
        px = x(tick*1e6)
        box(px,147,1,245,'#d1dbe2')
        text(px,419,str(tick),16,400,'middle')
    for tag,label,py,color in [('boy_woman','Boy • grave 50',150,'#176767'),('man_woman','Man • grave 44',201,'#344e7a')]:
        r = bounds[tag]
        lo,hi = x(r['start_bp']),x(r['end_bp'])
        text(34,py+24,label,18,700)
        box(lo,py,hi-lo,34,color)
        text(hi-12,py+23,f"{float(r['cm']):.2f} cM",17,700,'end','white')
    text(34,304,'Opposing male',18,700)
    text(34,327,'genotypes',18,700)
    rows = []
    for pos,r in sorted(a.items()):
        px = x(pos)
        check(L<=px<=R and r['first']!=r['second'],'physical position')
        i = next((i for i,last in enumerate(rows) if px-last>=17),len(rows))
        if i==len(rows):
            rows.append(px)
        rows[i] = px
        high = int(r['first_count'])>0 and int(b[pos]['second_count'])>0
        dot(px,379-18*i,'#aa3b16' if high else '#557186')
        check(i<7,'site layout')
    box(214,392,1009,2,'#536778')
    text(718,447,'Chromosome 5 position in millions of bases (GRCh37)',17,400,'middle')
    dot(44,483,'#aa3b16')
    text(63,489,'Both males have supporting reads (4)',17)
    dot(512,483,'#557186')
    text(531,489,'One or neither has supporting reads (22)',17)
    text(34,527,'Each dot represents one position. Nearby dots stack vertically. Segment lengths are in centimorgans (cM).',16,400,'start','#39566a')
    return '\n'.join([*parts,'</g>','</svg>',''])


if __name__=='__main__':
    (HERE/'overlap.svg').write_text(figure(),encoding='utf8')
