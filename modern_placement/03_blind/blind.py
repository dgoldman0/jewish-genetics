"""Score frozen intervals by array order, without the Behar annotation table."""
from hashlib import sha256
from pathlib import Path
import sys
import numpy as np

from records import OUT, WORK, ARRAYS, COUNTRIES, table, save, roster, sources, require
from search import Panel, evidence, mask, template


def score(ancient, modern, ix, partners):
    pair = Panel(ancient['imp'][partners][:,ix],None,modern['freq'][ix],modern['tv'][ix])
    people = Panel(modern['g'][:,ix],np.empty((0,len(ix)),'u1'),pair.freq,pair.tv)
    shared = template(pair,[0,1])
    return pair,people,shared,evidence(people,shared)


def average_calls(matrix):
    called = matrix<3
    n = called.sum(0)
    return np.where(called,matrix,0).sum(0)/(2*np.maximum(n,1)),n


def background(quality):
    groups = {}
    for i,r in enumerate(quality):
        if any(k in r['review'] for k in ('x_upper','mt_lower','GC_skew')):
            continue
        if i<31:
            groups.setdefault(('cemeteries','both'),[]).append(i)
            groups.setdefault(('cemetery',r['country']),[]).append(i)
        else:
            require(r['country'] in COUNTRIES,'Regional country')
            groups.setdefault(('country',r['country']),[]).append(i)
            groups.setdefault(('assay',r['assay']),[]).append(i)
    return groups


def contrast(raw,tv,g,partners,groups,selected,pool,info):
    # All held calls, including positions at which the diploid model was
    # unresolved. Neither the imputation nor the modern check score enters y.
    y,ny = average_calls(raw[partners])
    x,nx = average_calls(g[selected])
    z,nz = average_calls(g[pool])
    rows = []
    for (kind,group),indices in groups.items():
        peers = [i for i in indices if i not in partners]
        c,nc = average_calls(raw[peers])
        valid = (ny>0)&(nx>0)&(nz>0)&(nc>=2)
        difference = 200*(x-z)*(y-c)
        record = dict(**info,kind=kind,comparison=group,peers=len(peers))
        for key,m,needed in [('all',valid,30),('tv',valid & tv,6)]:
            record[key+'_sites'] = m.sum()
            record[key+'_pp'] = round(float(difference[m].mean()),8) if m.sum()>=needed else 'NA'
        rows.append(record)
    return rows


def prediction(info,d,sub,dt,dm,h,ht,hm,raw,partners,groups):
    # Discovery score only. Use identical opportunity and paired evaluation
    # positions in all three rankings.
    eligible = hm.enough & (hm.tv_n>=6) & (hm.n>=.9*ht.n)
    queries = [('pair',dt,dm)]
    for i,key in enumerate(('a','b')):
        t = template(d,[i])
        queries.append((key,t,evidence(sub,t)))
    for _,t,m in queries:
        eligible &= m.enough & (m.n>=.9*t.n)
    pool = np.flatnonzero(eligible)
    item = dict(**info,pool=len(pool),top=len(pool)//100)
    contrasts = []
    top = {}
    for label,t,m in queries:
        item[label+'_forced'] = t.n
        if len(pool)>=100:
            score = (m.value[pool]+.5)/m.expected[pool]
            chosen = pool[np.argsort(score,kind='stable')[:len(pool)//100]]
            top[label] = set(chosen)
            item[label+'_all'] = round(float((1-hm.value[chosen]/hm.expected[chosen]).mean()),9)
            item[label+'_tv'] = round(float((1-hm.tv_value[chosen]/hm.tv_expected[chosen]).mean()),9)
            if label=='pair':
                contrasts = contrast(raw,h.tv,h.dip,partners,groups,chosen,pool,info)
        else:
            item[label+'_all'] = item[label+'_tv'] = 'NA'
    for label in ('a','b'):
        item['overlap_'+label] = len(top['pair']&top[label]) if top else 'NA'
    return item,contrasts


def scan(label,t,names,groups,hist):
    with np.load(WORK/(label+'.npz')) as z:
        modern = dict(z)
    loc = modern['loc']
    ancient = {k:hist[k][:,loc] for k in ('imp','raw')}
    coord = hist['keys'][loc]
    modern['tv'] = hist['tv'][loc]
    mapping = hist['cm'][loc]
    original = modern['g']
    outputs = {k:[] for k in ('screens','metrics','prediction','comparisons','recovery')}
    for r in table('windows'):
        key = r['test']
        prev = key.startswith('P')
        if prev and label!='Behar':
            continue
        modern['g'] = modern['pilot'] if prev else original
        info = dict(array=label,test=key)
        partners = [names.index(r[k]) for k in ('a','b')]
        offset = int(r['chrom'])*10**9
        lo,hi = np.searchsorted(coord,[offset+int(r['start_bp']),offset+int(r['end_bp'])+1])
        ix = np.arange(lo,hi)
        d_ix,h_ix = ix[modern['disc'][ix]],ix[~modern['disc'][ix]]
        d,ds,dt,dm = score(ancient,modern,d_ix,partners)
        _,hs,ht,hm = score(ancient,modern,h_ix,partners)
        hit = dm.screen & hm.replicate
        if prev:
            i = int(t['overlaps'][int(key[1:])-1]['index'])
            outputs['recovery'].append(dict(**info,original_index=i,d=int(dm.screen[i]),
                                            h=int(hm.replicate[i]),passed=int(hit[i]),
                                            **dm.detail(i,'d_'),**hm.detail(i,'h_')))
            continue
        middle = (float(r['start_cm'])+float(r['end_cm']))/2
        left = mapping[h_ix]<middle
        continuity = hit.copy()
        halves = {}
        for name,select in [('left',left),('right',~left)]:
            # Subset the existing template, using the descriptive half gates.
            half = type(ht)(ht.allele[select],ht.joint,ht.bad)
            m = evidence(hs.subset(select),half)
            continuity &= (m.n>=12)&(m.value<m.expected)
            halves[name] = m
        possible = dm.enough & hm.enough & (hm.tv_n>=6)
        outputs['screens'].append(dict(**info,d_sites=len(d_ix),d_joint=dt.joint,d_bad=dt.bad,
            d_forced=dt.n,h_sites=len(h_ix),h_joint=ht.joint,h_bad=ht.bad,h_forced=ht.n,
            usable=int(dt.ok and ht.ok),testable=possible.sum(),discovered=dm.screen.sum(),
            checked=hm.replicate.sum(),passed=hit.sum(),continuous=continuity.sum(),
            opportunity=mask(possible),discovery=mask(dm.screen),check=mask(hm.replicate)))
        for i in np.flatnonzero(dm.screen):
            row = dict(**info,row=i,passed=int(hit[i]),continuous=int(continuity[i]),
                       **dm.detail(i,'d_'),**hm.detail(i,'h_'))
            for name,m in halves.items():
                row.update({name+'_n':m.n[i],name+'_bad':m.value[i],
                            name+'_expected':round(float(m.expected[i]),6)})
            outputs['metrics'].append(row)
        if r['kind']=='full':
            item,checks = prediction(info,d,ds,dt,dm,hs,ht,hm,ancient['raw'][:,h_ix],partners,groups)
            outputs['prediction'].append(item)
            outputs['comparisons'].extend(checks)
    return outputs


def blind(cache):
    t,_ = sources(cache)
    names = roster(t)
    quality = table('quality')
    require(names==[r['id'] for r in quality],'Historical order')
    groups = background(quality)
    with np.load(WORK/'ancient.npz') as z:
        hist = {k:z[k][z['covered']] for k in ('keys','tv','cm')}
        hist.update({k:z[k] for k in ('imp','raw')})
    windows = {r['test']:r for r in table('windows')}
    for r in table('frozen'):
        w = windows[r['segment']]
        off = int(w['chrom'])*10**9
        l,h = np.searchsorted(hist['keys'],[off+int(w['start_bp']),off+int(w['end_bp'])+1])
        x = template(Panel(hist['imp'][:,l:h],None,None,None),[names.index(w[k]) for k in ('a','b')])
        sig = sha256(hist['keys'][l:h].astype('<i8').tobytes()+x.allele.astype('u1').tobytes())
        require(sig.hexdigest()==r['sha256'],r['segment'])
    results = [scan(k,t,names,groups,hist) for k in ARRAYS]
    for name in results[0]:
        save(name,[r for data in results for r in data[name]])
    print('Selected recoveries',sum(r['passed'] for r in results[0]['recovery']))
    for data in results:
        for kind in ('full','window'):
            rows = [r for r in data['screens'] if windows[r['test']]['kind']==kind]
            print(rows[0]['array'],kind,{k:int(sum(r[k] for r in rows)) for k in
                                      ('usable','testable','discovered','passed','continuous')})


if __name__=='__main__':
    blind(Path(sys.argv[1]))
