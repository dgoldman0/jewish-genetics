"""The additional-marker score comparison, as a standalone static SVG."""
from html import escape
from common import HERE, table
import sys

FIG=HERE/'figures'/'intermediate.svg'


def render():
    data={r['comparison']:r for r in table('exchange_summary')}
    ink='#1c3038'
    blue='#00675f'
    brown='#98501e'
    grey='#536670'
    pages=['<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1070 530" width="1070" height="530" role="img" aria-labelledby="title description">',
           '<title id="title">Additional DNA agreement after following a modern match back in time</title>',
           '<desc id="description">The original matches pass the additional score thresholds more frequently overall and in Bray. Replacing the newer burial can give similar results in the small Jewish cemetery subset.</desc>',
           '<rect width="1070" height="530" fill="#fafaf7"/>',
           '<g font-family="DejaVu Sans, sans-serif">']
    def text(x,y,value,size=16,color=ink,bold=False,align='start'):
        weight='bold' if bold else 'normal'
        pages.append(f'<text x="{x}" y="{y}" font-size="{size}" font-weight="{weight}" fill="{color}" text-anchor="{align}">{escape(str(value))}</text>')
    def line(x,y,b,d,color,width=1):
        pages.append(f'<line x1="{x}" y1="{y}" x2="{b}" y2="{d}" stroke="{color}" stroke-width="{width}"/>')
    def dot(x,y,color,fill):
        pages.append(f'<circle cx="{x}" cy="{y}" r="6" fill="{fill}" stroke="{color}" stroke-width="2.6"/>')
    text(30,43,'What does the more recent burial add?',26,ink,True)
    text(30,76,'Share of earlier candidates passing both score thresholds at markers outside the modern arrays',17)
    dot(39,111,blue,blue)
    text(55,117,'Matched burial',16,blue,True)
    dot(261,111,brown,'white')
    text(277,117,'Mean after swapping burials within each site',16,brown,True)
    def x(p):
        return round(325+80*p,2)
    for k in range(7):
        line(x(k),161,x(k),425,'#dae0dc')
        text(x(k),152,str(k)+'%',14,grey,False,'middle')
    text(921,152,'Matched',15,blue,True,'end')
    text(1033,152,'Swapped',15,brown,True,'end')
    series=[('all','All comparisons'),('AA','Behar pairs'),('BB','Bray pairs'),('AB','Between arrays'),('outside_HU_AT','Outside Hungary and Austria'),('either_focal','Jewish cemetery involved')]
    for j,(key,label) in enumerate(series):
        y=181+45*j
        row=data[key]
        a,b=[float(row[k]) for k in ('observed_pct','mean_pct')]
        text(30,y+6,label,16,ink,j==0)
        line(x(b),y+8,x(a),y-8,'#a9b7b4',2.6)
        dot(x(b),y+8,brown,'white')
        dot(x(a),y-8,blue,blue)
        text(921,y+6,f'{a:.2f}%',16,blue,True,'end')
        text(1033,y+6,f'{b:.2f}%',16,brown,True,'end')
    line(30,437,1040,437,'#bfcbc7')
    text(30,467,'The 39 swaps preserve site, date band, assay and coverage. Rows overlap. The last row covers 1,044 tests,',15,grey)
    text(30,493,'including five passes. Twelve swaps produced a rate at least as high in that subset.',15,grey)
    return '\n'.join(pages+['</g></svg>',''])


if __name__=='__main__':
    if '--check' in sys.argv:
        if FIG.read_text()!=render():
            raise ValueError('Figure discrepancy')
    else:
        FIG.parent.mkdir(exist_ok=True)
        FIG.write_text(render(),encoding='utf8')
