"""Show how retaining short-range agreement changes the shuffle baseline."""
from html import escape
from records import HERE, table

FIG = HERE/'figures'/'windows.svg'


def render():
    parts = ['<svg xmlns="http://www.w3.org/2000/svg" width="1000" height="525" viewBox="0 0 1000 525" role="img" aria-labelledby="title desc">',
             '<title id="title">Matches across eight-centimorgan windows</title>',
             '<desc id="desc">With intact halves shuffled, the wider sample falls inside the observed '
             'shuffle range. The Bray sample remains above it. Sample sizes and marker sets differ.</desc>',
             '<rect width="1000" height="525" fill="#fcfbf7"/>']
    ink,muted,green = '#182d33','#475d64','#006d5b'
    def text(x,y,label,size=15,color=ink,bold=False,anchor='start'):
        parts.append(f'<text x="{x}" y="{y}" font-family="DejaVu Sans, sans-serif" font-size="{size}" '
                     f'fill="{color}" font-weight="{700 if bold else 400}" text-anchor="{anchor}">'
                     f'{escape(str(label))}</text>')
    def line(x,y,x1,y1,color,width):
        parts.append(f'<line x1="{x}" y1="{y}" x2="{x1}" y2="{y1}" stroke="{color}" stroke-width="{width}"/>')
    def dot(x,y):
        parts.append(f'<circle cx="{x}" cy="{y}" r="7" fill="{green}" stroke="#fcfbf7" stroke-width="1"/>')
    text(34,42,'How much of a match survives when we keep nearby markers together?',23,bold=True)
    text(34,73,'Eight-centimorgan windows  /  Each person counts once per matching region',16,muted)
    dot(43,104)
    text(61,109,'Observed',15)
    line(177,104,230,104,'#ced7d9',12)
    line(205,94,205,114,muted,3)
    text(246,109,'Range and mean of 999 shuffles within population groups',15)
    x = lambda v: 276+2.59*float(v)
    for v in range(0,251,50):
        for y in (166,303):
            line(x(v),y,x(v),y+95,'#dce1df',1)
        text(x(v),419,v,14,muted,anchor='middle')
    for j,(label,heading) in enumerate([('Behar','Wider Behar sample · 1,449 people'),('Bray','Bray sample · 467 people')]):
        base = 152+j*137
        text(34,base,heading,17,ink,True)
        r, = [t for t in table('recurrence') if t['array']==label and t['kind']=='window' and t['scope']=='all']
        a, = [t for t in table('halves') if t['array']==label and t['scope']=='all']
        z = [int(t['matches']) for t in table('shuffles') if t['array']==label and
             t['kind']=='window' and t['scope']=='all']
        for i,(tag,lo,hi,mean) in enumerate([('Shuffle check markers',min(z),max(z),r['shuffled_mean']),
                                              ('Shuffle intact halves',a['low'],a['high'],a['mean'])]):
            y = base+34+i*47
            text(34,y+5,tag)
            line(x(lo),y,x(hi),y,'#ced7d9',12)
            line(x(mean),y-10,x(mean),y+10,muted,3)
            text(x(mean),y+26,f'{float(mean):.1f}',14,muted,anchor='middle')
            dot(x(a['observed']),y)
            text(x(a['observed'])+13,y-12 if float(hi)>float(a['observed']) else y+5,a['observed'],15,green,True)
    line(34,441,966,441,'#c2cfcb',1)
    text(34,471,'Keeping each half intact preserves local patterns of inheritance. The higher baseline changes the',16)
    text(34,497,'interpretation in Behar. The two samples differ in recruitment, size and markers, so compare within rows.',16)
    return '\n'.join(parts+['</svg>',''])


if __name__=='__main__':
    FIG.parent.mkdir(exist_ok=True)
    FIG.write_text(render(),encoding='utf8')
