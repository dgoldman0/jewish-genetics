"""Exploratory checks for geography, technology and coordinate overlap."""
from collections import Counter,defaultdict
from pathlib import Path
import sys
import numpy as np
from common import HERE,OUT,ROOT,PERIOD,save,read,table,require,digest
from history import eligible,lock,stratum
from results import arrays,tests
from historical_screen import data,modern_data,fraction,raw


def prior_check():
    require(digest(OUT/'check_inputs.tsv')=='b11fd07c59ffadfb932f45750f9d6eac77bee4fd308b307da05ca38bbb43399d',
            'Follow-up source manifest')
    item, = table('check_inputs')
    require(digest(ROOT/item['source'])==item['sha256'],'Prior compatible windows')


def controls(people,seeds,masks):
    out=[]
    for name in ('same_site','outside_HU_AT'):
        if name=='same_site':
            res,_,_ = tests(masks,people,seeds,lambda r:stratum(r)+(r['site'],))
        else:
            keep = np.array([x['country'] not in ('Hungary','Austria') for x in people])
            res,_,_ = tests(tuple(z[:,keep] for z in masks),[x for x,k in zip(people,keep) if k],seeds)
        out.extend(dict(control=name,**x) for x in res if x['kind'] in ('primary','grid','period'))
    save('sensitivity',out)


def erfurt(people,seeds,masks):
    possible,d,h = masks
    anchor = np.array([r['grid']=='BB' for r in seeds])
    num = (d[anchor]&h[anchor]).sum(0)
    den = possible[anchor].sum(0)
    groups = defaultdict(list)
    isef = np.array([r['role']=='FOCAL_ERFURT' for r in people])
    for i,r in enumerate(people):
        if r['country']=='Germany' and r['period']==PERIOD[1]:
            groups[r['assay'],int(r['snps1240k'])//100000].append(i)
    subsets = []
    stats = []
    for (lab,bin0),indices in sorted(groups.items()):
        ix = np.array(indices)
        e,o = ix[isef[ix]],ix[~isef[ix]]
        use = den[e].sum()>0 and den[o].sum()>0
        if use:
            subsets.append(ix)
        stats.append(dict(assay=lab,min_sites=bin0*100000,erfurt=len(e),controls=len(o),
            ef_n=den[e].sum(),ef_hits=num[e].sum(),control_n=den[o].sum(),control_hits=num[o].sum(),
            included=int(use)))
    save('germany',stats)
    rows = []
    totals = np.concatenate(subsets)
    for omit in [-1,*totals.tolist()]:
        rng = np.random.default_rng(1348)
        observed,comp,draws = [],[],[]
        scale = 0.
        for ix in subsets:
            ix = ix[ix!=omit]
            e,o = ix[isef[ix]],ix[~isef[ix]]
            if den[e].sum()==0 or den[o].sum()==0:
                continue
            observed.extend(e)
            comp.extend(o)
            scale += den[e].sum()*num[o].sum()/den[o].sum()
            draws.append(rng.permuted(np.broadcast_to(ix,(9999,len(ix))),axis=1)[:,:len(e)])
        t = np.concatenate(draws,axis=1)
        n = den[observed].sum()
        k = num[observed].sum()
        at_least = int((num[t].sum(1)*n>=den[t].sum(1)*k).sum())
        rows.append(dict(omit='none' if omit<0 else people[omit]['id'],erfurt=len(observed),
                         others=len(comp),sites=len({people[j]['site'] for j in comp}),
                         opportunities=n,hits=k,expected=round(scale,6),per_10000=round(k/n*10000,4),
                         expected_per_10000=round(scale/n*10000,4),others_n=den[comp].sum(),
                         others_hits=num[comp].sum(),ge=at_least,p=(1+at_least)/10000))
    save('erfurt',rows)


def comparisons(people,seeds):
    labels = read(HERE.parent/'03_blind'/'outputs'/'labels.tsv')
    def label(k):
        return 'Bray' if k[0]=='B' else labels[int(k[1:])]['population']
    by_seed = {r['seed']:r for r in seeds}
    by_id = {r['id']:r for r in people}
    counts = Counter()
    for r in table('hits'):
        rec = by_id[r['id']]
        s = by_seed[r['seed']]
        x,y = sorted((label(s['a']),label(s['b'])))
        counts[rec['period'],rec['role'],s['grid'],x,y]+=1
    save('panel_counts',[dict(period=k[0],role=k[1],grid=k[2],panel_a=k[3],panel_b=k[4],matches=v)
                         for k,v in sorted(counts.items())])


def old_windows(cache,people,seeds):
    packed,q,tv,cm = data(cache)
    by_seed = {r['seed']:r for r in seeds}
    by_id = {r['id']:r for r in people}
    old = HERE.parent/'03_blind'/'outputs'
    leads = {r['test'] for r in read(old/'compatibility.tsv') if r['verdict']=='compatible'}
    require(len(leads)==4,'Earlier windows')
    windows = [r for r in read(old/'windows.tsv') if r['test'] in leads]
    members = defaultdict(list)
    for r in read(old/'matches.tsv'):
        if r['array']=='Bray':
            members[r['test']].append(int(r['row']))
    loc,g,_ = modern_data()['BB']
    # Recover physical coordinates on the full reference grid.
    matrix, = [r['source'] for r in table('inputs') if r['key']=='matrix']
    with np.load(cache/matrix) as z:
        bp = z['bp37'][loc]
        chrom = z['chrom'][loc]
    overlaps=[]
    for r in table('hits'):
        s=by_seed[r['seed']]
        rec=by_id[r['id']]
        if rec['role']=='BG_HISTORICAL' or s['grid']!='BB':
            continue
        for t in windows:
            l=max(int(s['start_bp']),int(t['start_bp']))
            h=min(int(s['end_bp']),int(t['end_bp']))
            if s['chrom']!=t['chrom'] or h<l:
                continue
            ix = np.flatnonzero((bp>=l)&(bp<=h)&(chrom==int(s['chrom'])))
            prior = members[t['test']]
            new = [int(s[k][1:]) for k in ('a','b')]
            everyone = sorted(set(prior+new))
            y = g[everyone][:,ix]
            use = (y<3).all(0)
            bad = use&(y==0).any(0)&(y==2).any(0)
            v = tv[loc[ix]]
            n,b,tv_n,bv = [int(a.sum()) for a in (use,bad,use&v,bad&v)]
            earlier=g[prior][:,ix]
            force = (earlier<3).all(0)&((earlier==0).any(0)^(earlier==2).any(0))
            allele = (earlier==2).any(0).astype(float)
            obs = fraction(raw(packed,np.array([int(rec['idx'])]),loc[ix])[0])
            mask = force&np.isfinite(obs)
            matches = 1-np.abs(obs-allele)
            verdict = 'insufficient' if n<50 or tv_n<10 else 'compatible' if b*100<=n and bv<=1 else 'conflicting'
            overlaps.append(dict(prior=t['test'],seed=s['seed'],id=r['id'],chrom=s['chrom'],
                start_bp=l,end_bp=h,people=len(everyone),reused=len(set(prior)&set(new)),
                n=n,conflicts=b,tv=tv_n,tv_conflicts=bv,outcome=verdict,raw_n=mask.sum(),
                agree=matches[mask].sum(),raw_tv=(mask&v).sum(),agree_tv=matches[mask&v].sum()))
    save('overlap',overlaps)


def main(cache=None):
    lock()
    prior_check()
    people,seeds = eligible(),table('seeds')
    masks = arrays()
    erfurt(people,seeds,masks)
    comparisons(people,seeds)
    if cache:
        old_windows(cache,people,seeds)
    controls(people,seeds,masks)


if __name__=='__main__':
    main(Path(sys.argv[1]))
