"""Plot matched overlap counts with identical targets across both control designs."""
from collections import Counter
from itertools import combinations,product
from argparse import ArgumentParser
from cohort import HERE,OUT,registry,saved,require
from ranking import partners
from sensitivity import trimmed,choices


def svg():
    people=registry().people
    rows=[q for q in saved("sensitivity",OUT/"common") if q["draws"]=="all" and q["unit"]=="overlaps"]
    panels=[]
    for r in rows:
        pool=choices(OUT,r["matching"])
        ranked=trimmed(OUT/"common",people,int(r["omit_site"]))
        f=Counter()
        for d,v,m in product(pool["D"],pool["V"],combinations(pool["M"],2)):
            group=dict(D=(d,),V=(v,),M=m)
            f[sum(len(set.intersection(*partners(c,group,ranked))) for c in ("DV","DM","VM"))]+=1
        n=int(r["selections"])
        obs=int(r["observed"])
        require(sum(f.values())==n and sum(v for x,v in f.items() if x>=obs)==int(r["at_least"]),"bars")
        panels.append((r,f,n,obs))
    hi=max(max(f) for r,f,n,obs in panels)
    step=415/(hi+1)
    blue="#45728b"
    red="#ab401a"
    ink="#182f3e"
    lines=['<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1050 610" role="img">',
           '<title>Overlap of leading partners in three pairs of regions</title>',
           '<desc>Removing Qornet ed-Deir reduces the count from nine to six. The six overlaps are common when matching background ancestry.</desc>',
           '<rect width="1050" height="610" fill="#fff"/>',
           '<g font-family="DejaVu Sans, sans-serif">']
    def label(x,y,t,size=15,color=ink,weight=400,anchor="start"):
        lines.append(f'<text x="{x}" y="{y}" font-size="{size}" fill="{color}" font-weight="{weight}" text-anchor="{anchor}">{t}</text>')
    label(37,37,"How often did matched groups reach the same earlier people?",24,ink,700)
    label(37,70,"Bars show the percentage of groups at each count.",17,blue)
    label(560,70,"Orange marks the observed count.",17,red,700)
    label(290,112,"Including Qornet ed-Deir",18,ink,700,"middle")
    label(795,112,"Excluding Qornet ed-Deir",18,ink,700,"middle")
    for j,(r,f,n,obs) in enumerate(panels):
        x=75+505*(j%2)
        y=302+219*(j//2)
        title=("Regional controls" if j<2 else "Controls matched on genetic background")
        label(x-20,y-156,title,16,ink,700)
        label(x-20,y-132,f'{100*int(r["at_least"])/n:.1f}% reached {obs} overlaps or more',15,red)
        for tick in [0,10,20,30]:
            a=y-tick*3.6
            lines.append(f'<path d="M{x} {a}h415" stroke="#d6dee4" fill="none"/>')
            label(x-8,a+5,f"{tick}%",12,blue,400,"end")
        for i in range(hi+1):
            h=360*f[i]/n
            c=x+step*(i+.5)
            color=red if i==obs else blue
            lines.append(f'<rect x="{c-step*.39:.2f}" y="{y-h:.2f}" width="{step*.78:.2f}" height="{h:.2f}" fill="{color}"/>')
            if i%2==0 or i==obs:
                label(c,y+19,str(i),14,color,700 if i==obs else 400,"middle")
            if i==obs:
                lines.append(f'<path d="M{c-5} {y-h-12}h10l-5 8z" fill="{red}"/>')
    label(525,590,"Overlaps between the top 1% lists, summed across three pairs of regions",17,ink,400,"middle")
    return "\n".join(lines+["</g>","</svg>",""])


if __name__=="__main__":
    parser=ArgumentParser(description=__doc__)
    parser.add_argument("--check",action="store_true")
    path=HERE/"figures"/"overlap.svg"
    rendered=svg()
    if parser.parse_args().check:
        require(path.read_text()==rendered,"figure changed")
    else:
        path.parent.mkdir(exist_ok=True)
        path.write_text(rendered)
