"""Post-reveal tests specified in FOLLOWUP.md. No changes to the original scores."""
from collections import Counter, defaultdict
from pathlib import Path
import sys
import numpy as np
from records import HERE, WORK, save, table, require, ARRAYS, roster, sources
sys.path.insert(0,str(HERE))
from blind import score, background, average_calls
from search import template, evidence, Template
from summarize import unpack, exchange, averaged, bootstrap, N
from reveal import locked


def halves(panel,t,middle):
    items = []
    for sel in (middle,~middle):
        cut = Template(t.allele[sel],t.joint,t.bad)
        items.append(evidence(panel.subset(sel),cut))
    return items


def joint(pair,i,j,t,held):
    l,r = pair
    n = l.n[i]+r.n[j]
    bad = l.value[i]+r.value[j]
    expected = l.expected[i]+r.expected[j]
    passed = (n>=32)&(bad<=np.maximum(1,.025*n))&(expected>=4)&t.ok
    if held:
        passed &= (l.tv_n[i]+r.tv_n[j]>=6)&(l.tv_value[i]+r.tv_value[j]<l.tv_expected[i]+r.tv_expected[j])
    return passed


def reassemble(people,templates,parts,p,original):
    # A necessary left-half condition reduces the number of combinations.
    d,h = parts
    dt,ht = templates
    actual = np.arange(len(people))
    recovered = joint(d,actual,actual,dt,False)&joint(h,actual,actual,ht,True)
    require(np.array_equal(recovered,original),'Identity reassembly')
    left = np.flatnonzero((d[0].value<=max(1,.025*dt.n))&(h[0].value<=max(1,.025*ht.n)))
    other = p[:,left]
    passed = joint(d,left,other,dt,False)&joint(h,left,other,ht,True)
    trial,i = np.nonzero(passed)
    return trial,left[i]


def centered(g,selected,pool,labels):
    out = np.full((len(selected),g.shape[1]),np.nan)
    for i,idx in enumerate(selected):
        peers = pool[labels[pool]==labels[idx]]
        mean,n = average_calls(g[peers])
        use = (n>=2)&(g[idx]<3)
        out[i,use] = g[idx,use]*.5-mean[use]
    count = np.isfinite(out).sum(0)
    return np.nansum(out,axis=0)/np.maximum(1,count),count>0


def direct(info,query,ds,dt,dm,hs,ht,hm,raw,partners,groups,labels,old):
    eligible = hm.enough & (hm.tv_n>=6) & (hm.n>=.90*ht.n)
    metrics = []
    for who in ([0,1],[0],[1]):
        t = template(query,who)
        m = evidence(ds,t)
        eligible &= m.enough & (m.n>=.9*t.n)
        metrics.append(m)
    pool = np.flatnonzero(eligible)
    require(len(pool)==int(old['pool']),'Rank denominator')
    if len(pool)<100:
        return []
    y,ny = average_calls(raw[partners])
    use = ny>0
    contrasts = []
    for name,m in zip(('pair','a','b'),metrics):
        rank = (m.value[pool]+.5)/m.expected[pool]
        top = pool[np.argsort(rank,kind='stable')[:len(pool)//100]]
        check = (1-hm.value[top]/hm.expected[top]).mean()
        require(abs(check-float(old[name+'_all']))<1e-8,'Reproduce discovery selection')
        x,valid = centered(hs.dip,top,pool,labels)
        use &= valid
        contrasts.append(x)
    advantage = contrasts[0]-.5*(contrasts[1]+contrasts[2])
    countries = []
    for (kind,name),ix in groups.items():
        if kind not in ('country','cemeteries'):
            continue
        mean,n = average_calls(raw[[i for i in ix if i not in partners]])
        if kind=='country':
            countries.append(np.where(n>=2,mean,np.nan))
        else:
            cemetery = np.where(n>=2,mean,np.nan)
    countries = np.stack(countries)
    den = np.isfinite(countries).sum(0)
    region = np.nansum(countries,axis=0)/np.where(den,den,np.nan)
    out = []
    for name,z in [('regional',region),('cemeteries',cemetery)]:
        valid = use & np.isfinite(z)
        for markers,sites,need in [('all',valid,30),('tv',valid&hs.tv,6)]:
            values = {}
            for label,x in [('paired',contrasts[0]),('increment',advantage)]:
                v = 200*x[sites]*(y[sites]-z[sites])
                values[label+'_pp'] = round(float(v.mean()),8) if len(v)>=need else 'NA'
            out.append(dict(**info,comparison=name,markers=markers,sites=sites.sum(),**values))
    return out


def half_summary(outcomes,sizes,array):
    n = len(sizes)
    rows = []
    hist = []
    def summarize(scope,name,selected,large=False):
        observed = np.unique(np.concatenate([a[2] for a in selected]))
        data = np.unique(np.concatenate([a[3] for a in selected]))
        if large:
            observed = observed[sizes[observed%n]>=10]
            data = data[sizes[data%n]>=10]
        counts = np.bincount(data//(40*n),minlength=999)
        require(len(counts)==999,'Half simulations')
        rows.append(dict(array=array,scope=scope,omitted=name,observed=len(observed),
                         mean=round(float(counts.mean()),4),low=int(counts.min()),high=int(counts.max()),
                         p=(1+int((counts>=len(observed)).sum()))/1000))
        if scope=='all':
            hist.extend(dict(array=array,matches=k,draws=v) for k,v in sorted(Counter(counts).items()))
    summarize('all','NA',outcomes)
    if array=='Behar':
        summarize('groups_ge10','NA',outcomes,True)
    for col,label in enumerate(('chromosome','family')):
        for omit in sorted({a[col] for a in outcomes}):
            summarize(label,omit,[a for a in outcomes if a[col]!=omit])
    return rows,hist


def follow(cache):
    locked()
    t,_ = sources(cache)
    names = roster(t)
    groups = background(table('quality'))
    with np.load(WORK/'ancient.npz') as z:
        pos,cm,tv = (z[k][z['covered']] for k in ('keys','cm','tv'))
        ancient,raw = z['imp'],z['raw']
    controls,distribution,direct_rows = [],[],[]
    for array in ARRAYS:
        n = N[array]
        labels = [(r['broad'],r['population']) for r in table('labels')] if array=='Behar' else [('Bray','Ashkenazi')]*n
        p,sizes = exchange(labels)
        numeric = {l:i for i,l in enumerate(sorted(set(labels)))}
        groups_in_array = np.array([numeric[k] for k in labels])
        with np.load(WORK/(array+'.npz')) as z:
            modern = dict(z)
        loc = modern['loc']
        modern['tv'] = tv[loc]
        data = dict(imp=ancient[:,loc])
        coords = pos[loc]
        ranked = {r['test']:r for r in table('prediction') if r['array']==array}
        scores = {r['test']:r for r in table('screens') if r['array']==array}
        outcomes = []
        for r in table('windows'):
            if r['segment'].startswith('P'):
                continue
            key = r['test']
            off = int(r['chrom'])*10**9
            l,h = np.searchsorted(coords,[off+int(r['start_bp']),off+int(r['end_bp'])+1])
            ix = np.arange(l,h)
            di,hi = ix[modern['disc'][ix]],ix[~modern['disc'][ix]]
            pair = [names.index(r[k]) for k in ('a','b')]
            d,ds,dt,dm = score(data,modern,di,pair)
            _,hs,ht,hm = score(data,modern,hi,pair)
            if r['kind']=='full':
                direct_rows.extend(direct(dict(array=array,test=key),d,ds,dt,dm,hs,ht,hm,raw[:,loc[hi]],
                                          pair,groups,groups_in_array,ranked[key]))
                continue
            mid = (float(r['start_cm'])+float(r['end_cm']))/2
            parts = (halves(ds,dt,cm[loc[di]]<mid),halves(hs,ht,cm[loc[hi]]<mid))
            original = (unpack([scores[key]],'discovery',n)&unpack([scores[key]],'check',n))[0]
            trial,i = reassemble(modern['g'],(dt,ht),parts,p,original)
            base = int(r['region'][1:])*n
            outcomes.append((int(r['chrom']),r['a']+'+'+r['b'],base+np.flatnonzero(original),
                             trial*40*n+base+i))
        a,b = half_summary(outcomes,sizes,array)
        controls.extend(a)
        distribution.extend(b)
        print(array,a[0],flush=True)
    save('halves',controls)
    save('half_null',distribution)
    save('centered',direct_rows)
    summarize_direct()


def summarize_direct():
    w = {r['test']:r for r in table('windows')}
    cells = defaultdict(list)
    for r in table('centered'):
        if r['paired_pp']!='NA':
            cells[r['array'],r['comparison'],r['markers']].append(r)
    rows = []
    for (array,panel,markers),cell in sorted(cells.items()):
        for label in ('paired','increment'):
            grouped = averaged(cell,[float(x[label+'_pp']) for x in cell],w)
            values = list(grouped.values())
            low,high = bootstrap(values)
            rows.append(dict(array=array,comparison=panel,markers=markers,measure=label,
                             intervals=len(cell),chromosomes=len(values),positive=sum(x>0 for x in values),
                             effect_pp=round(float(np.mean(values)),6),low_pp=low,high_pp=high))
    save('direct_gain',rows)


if __name__=='__main__':
    follow(Path(sys.argv[1]))
