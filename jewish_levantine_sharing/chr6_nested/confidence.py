"""Filter a chromosome by genotype probability independently of diploid agreement."""
from trio_data import *
from posteriors import orientation, masks, assess, call
from gap import GAP, POINTS, parts


def evaluate(d,who,cutoff):
    keep=d["gp"][:,:len(who)].max(2).min(1)>=cutoff
    a={k:d[k][keep] for k in ("bp","cm","af","tv","ab","hap","gp")}
    ends,q=call(a,WORK/"confidence")
    p,z=orientation(q)
    _,sure,same=masks(p,z,.9)
    gap=inside(a["bp"],GAP)
    blocks=parts(a,q["TE"])
    if who=="TER" and cutoff==.99:
        intervals=[]
        for pair in PAIRS:
            for x,y in parts(a,q[pair]):
                left,right=np.interp([x,y],a["bp"],a["cm"])
                intervals.append(dict(pair=pair,lo=x,hi=y,start_cm=rnd(left),
                                      end_cm=rnd(right),length=rnd(right-left)))
        out("filter_map",intervals)
    spans=any(lo<=POINTS[0] and hi>=POINTS[1] for lo,hi in blocks)
    first=inside(a["bp"],(TR[0],100411417))
    both=(p["TR"]>=.99)&(p["ER"]>=.99)
    r=gap&both&(np.maximum(z[2],1-z[2]).min(0)>=.9)
    n=assess(a,p,z)
    b=first&sure.all(0)
    row=dict(who=who,cutoff=cutoff,kept=keep.sum(),sites=gap.sum(),
             lowest_te=min(1-q["TE"][0,gap],default="."),
             R_resolved=r.sum(),R_opposite=(r&~same[2]).sum(),
             first_kept=first.sum(),first_resolved=b.sum(),
             first_opposite=(b&~same[0]&~same[1]).sum(),
             common_resolved=n["resolved"],common_same=n["same"],
             spans_both=int(spans))
    for k in PAIRS:
        lo,hi,x,y=ends.get(k,(".",".",0,0))
        row.update({k+"_start":lo,k+"_end":hi,k+"_length":rnd(y-x)})
    for i,person in enumerate("TER"):
        x,y=[k for k in PAIRS if person in k]
        usable=first&(p[x]>=.99)&(p[y]>=.99)&(np.maximum(z[i],1-z[i]).min(0)>=.9)
        row["first_"+person+"_resolved"]=usable.sum()
        row["first_"+person+"_opposite"]=(usable&~same[i]).sum()
    return row


if __name__=="__main__":
    d=load()
    rows=[evaluate(d,"TER",0)]
    for who in ("TE","TER"):
        for cutoff in (.9,.95,.99,.999):
            rows.append(evaluate(d,who,cutoff))
    out("confidence",rows)
