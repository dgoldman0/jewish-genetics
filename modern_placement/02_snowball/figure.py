"""Render the two evidence scales in a self-contained vector figure."""
from html import escape
from study import HERE, OUT, read

FIG = HERE/'figures'/'intervals.svg'


def render():
    parts = ['<svg xmlns="http://www.w3.org/2000/svg" width="960" height="540" viewBox="0 0 960 540" role="img" aria-labelledby="title desc">',
             '<title id="title">Following a chromosome interval through the search</title>',
             '<desc id="desc">Observed first-round matches exceed the group shuffle counts. '
             'The second-round lead shows ordinary agreement with Tàrrega at additional sites.</desc>',
             '<rect width="960" height="540" fill="#fcfbf7"/>']
    ink,muted,green,blue = '#182d33','#495d65','#00715e','#835128'
    def text(x,y,label,size=15,color=ink,bold=False,anchor='start'):
        parts.append(f'<text x="{x}" y="{y}" font-family="DejaVu Sans, sans-serif" font-size="{size}" '
                     f'fill="{color}" font-weight="{700 if bold else 400}" text-anchor="{anchor}">'
                     f'{escape(str(label))}</text>')
    def line(x,y,x1,y1,color,width):
        parts.append(f'<line x1="{x}" y1="{y}" x2="{x1}" y2="{y1}" stroke="{color}" stroke-width="{width}"/>')
    def dot(x,y,r,color):
        parts.append(f'<circle cx="{x}" cy="{y}" r="{r}" fill="{color}"/>')
    text(32,41,'Who matches on both sets of markers?',25,bold=True)
    text(32,70,'First search across 163 starting intervals, excluding links in the starting register',16,muted)
    dot(40,101,7,green)
    text(55,106,'Observed matches',14)
    line(244,101,292,101,'#ced7d9',11)
    line(264,91,264,111,muted,3)
    text(308,106,'Range and mean of 999 shuffles within comparison groups',14)
    null = read(OUT/'null_counts.tsv')
    x = lambda n: 248 + 27*float(n)
    for i in range(0,25,4):
        line(x(i),126,x(i),277,'#dce1df',1)
        text(x(i),297,i,13,muted,anchor='middle')
    for j,r in enumerate(read(OUT/'permutations.tsv')):
        y = 149+j*52
        text(32,y+5,('Modern participants','Medieval burials','Later burials')[j],16)
        dist = [int(a['hits']) for a in null if a['series']==r['series']]
        line(x(min(dist)),y,x(max(dist)),y,'#ced7d9',12)
        m = x(r['mean'])
        line(m,y-10,m,y+10,muted,3)
        text(m,y+25,format(float(r['mean']),'.2f'),12,muted,anchor='middle')
        p = x(r['observed'])
        dot(p,y,8,green)
        text(p+16,y+6,r['observed'],17,green,True)
    line(32,315,928,315,'#c2cfcb',1)
    text(32,350,'The one second-round lead in Sint-Truiden',22,bold=True)
    text(32,378,'How often did this person match the Tàrrega man more closely than a cemetery peer?',16,muted)
    rows = [r for r in read(OUT/'direct.tsv') if r['round']=='2' and r['scope']=='site']
    for j,r in enumerate(rows):
        y = 413+j*41
        text(32,y+5,('All extra markers','Transversions')[j],16)
        n,w = int(r['usable']),int(r['wins'])
        line(248,y,788,y,'#e3e3de',15)
        line(248,y,248+540*w/n,y,blue,15)
        line(518,y-12,518,y+12,ink,2)
        text(812,y+6,f'{w} of {n}',16,blue,True)
    text(32,493,'The vertical marks on the lower bars indicate half the comparisons. Only shared, directly',14,muted)
    text(32,514,'observed sites outside the modern grid count. Transversions are less sensitive to DNA damage.',14,muted)
    return '\n'.join(parts+['</svg>',''])


if __name__=='__main__':
    FIG.parent.mkdir(exist_ok=True)
    FIG.write_text(render(), encoding='utf-8')
