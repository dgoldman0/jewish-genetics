"""Draw a fixed-scale map of observed differences in the paternal transmissions."""
from collections import Counter
from html import escape
from stage import HERE, OUT, check, read


def draw():
    rows = [r for r in read(OUT/'blocks.tsv') if r['width']=='4' and r['gp']=='0.99']
    shades = ('#e0e6e9','#73b8be','#dc8542','#142f57')
    svg = ['<svg xmlns="http://www.w3.org/2000/svg" width="1320" height="902" viewBox="0 0 1320 902"',
           ' role="img" aria-labelledby="title desc">',
           '<title id="title">Paternal alleles that differ between the Erfurt children</title>',
           '<desc id="desc">Each cell spans four centimorgans. The children differ on 772 sites. '
           'Both marker types indicate differences in 76 cells on 16 autosomes.</desc>',
           '<rect width="1320" height="902" fill="#fff"/>',
           '<g font-family="DejaVu Sans, sans-serif" fill="#142f49">']
    def text(x,y,s,size=16,weight=400,align='start',color='#142f49'):
        svg.append(f'<text x="{x}" y="{y}" font-size="{size}" font-weight="{weight}" '
                   f'text-anchor="{align}" fill="{color}">{escape(str(s))}</text>')
    def rect(x,y,w,h,color):
        svg.append(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" fill="{color}"/>')
    text(30,46,'Evidence for different paternal alleles in the Erfurt children',29,700)
    text(30,78,'Each cell covers 4 centimorgans (cM). Dark blue marks 76 intervals where both marker types show a difference.',18)
    for x,k,label in [(30,3,'Both marker types'),(295,1,'Transitions only'),(527,2,'Transversions only'),
                      (785,0,'No difference observed')]:
        rect(x,106,19,18,shades[k])
        text(x+28,121,label)
    text(1278,121,'Blank means no test',16,400,'end','#516779')
    text(70,167,'Chr.',15,700,'end')
    text(1146,167,'Differences',15,700,'end')
    text(1285,167,'Both types',15,700,'end')
    for cm in range(0,281,40):
        x = 91+3.25*cm
        text(x,167,str(cm),15,400,'middle')
        rect(x,176,1,612,'#becbd2')
    counts = Counter()
    for chrom in range(1,23):
        y = 186+27*(chrom-1)
        text(65,y+15,chrom,16,700,'end')
        sites = both = 0
        for r in rows:
            if int(r['chrom'])!=chrom or int(r['train_n'])+int(r['other_n'])==0:
                continue
            a,b = int(r['train_different']),int(r['other_tv'])
            color = int(a>0)+2*int(b>0)
            left = int(r['start_cm'])
            start = max(0,left)
            rect(91+3.25*start,y,3.25*(left+4-start)-1,18,shades[color])
            counts[color] += 1
            sites += a+b
            both += color==3
        text(1146,y+15,sites,16,400,'end')
        text(1285,y+15,both,16,700,'end')
    check(counts=={0:521,1:274,2:29,3:76},'plotted cells')
    rect(30,791,1260,1,'#becbd2')
    text(30,820,'Distance along each chromosome (cM)',17,700)
    text(1146,820,'772 sites',17,700,'end')
    text(1285,820,'76 cells',17,700,'end')
    text(30,853,'A difference requires an allele in the girl that her mother and brother were both inferred to lack.',16)
    text(30,880,'Counts assume a shared father and correct genotypes. The cells locate observations and leave crossover points unresolved.',16)
    return '\n'.join(svg+['</g>','</svg>',''])


if __name__=='__main__':
    folder = HERE/'figures'
    folder.mkdir(exist_ok=True)
    (folder/'paternal_differences.svg').write_text(draw(),encoding='utf8')
