"""Post-selection diagnostics at the grave 45 lead and direct-call inheritance check."""
import sys

import numpy as np
from stage import HERE, REF, WORK, GIRL, SON, MOM, TYPES, check, digest, read, save
from prepare import validate, classify
from contacts import targets
from regions import blocks, load
from rotations import contrasts

PLAN = '77c4e0fa2ff0dc21da08ebb901e80cec76bd5239fe93041ef44cd80b4c79d1b2'
LEAD = 'I13867.AG'
WINS = ('W0007','W0006')


def direct_subset(z,dest):
    # z.usable is a validity mask for all three family transmission classes.
    mask = z['usable']&(z['direct_mother']==z['mother'])
    mask &= (z['son']==1)|(z['direct_son']==z['son'])
    rows = list(blocks(dict(z,usable=mask),4,.99))
    save(dest/'observed_blocks.tsv',rows)
    save(dest/'observed_regions.tsv',contrasts(rows))


def load_grid(files,ids):
    sys.path.insert(0,str(REF))
    import sources as old
    old.PEOPLE = (SON,MOM,GIRL,*ids)
    old.IMPUTED = (SON,MOM,*ids)
    indices = {r['id']:int(r['idx']) for r in read(REF/'quality')}
    tables = {k:read(files[k]) for k in ('partition','replay','map')}
    return old,old.load_panel(files,tables,indices)


def withheld(old,x,files,ids):
    pieces = []
    phase = None
    for c in range(1,23):
        d = old.align(c,files['h5_'+str(c)],x)
        if c==1:
            phase = d
        sel = d['keep']&(d['obs'][GIRL]<3)&((d['prob'][MOM]<.99)|(d['dose'][MOM]==1))
        if c==6:
            sel &= (d['bp']<25000000)|(d['bp']>35000000)
        if c==8:
            sel &= (d['bp']<7000000)|(d['bp']>13000000)
        idx = np.flatnonzero(x['ch']==c)
        pos = d['bp'][sel]
        loc = idx[np.searchsorted(x['bp'][idx],pos)]
        check(np.array_equal(x['bp'][loc],pos),'withheld coordinates')
        values = dict(loc=loc,tv=d['tv'][sel],queries=np.stack([d['obs'][p][sel] for p in (GIRL,SON,MOM)],1),
                      direct=np.stack([d['obs'][p][sel] for p in ids],1),
                      imputed=np.stack([np.where(d['prob'][p][sel]>=.99,d['dose'][p][sel],3) for p in ids],1))
        pieces.append(values)
    return {k:np.concatenate([d[k] for d in pieces]) for k in pieces[0]},phase


def summarize(z,d,windows,j):
    # Separate the two shared windows into three nonoverlapping parts.
    a,b = windows[5:7]
    check((a['window'],b['window'])==WINS[::-1],'W0006 and W0007')
    lo,left,right,hi = int(a['left']),int(b['left']),int(a['right']),int(b['right'])
    slices = [('W0006',lo,right),('W0007',left,hi),('early',lo,left),
              ('overlap',left,right),('late',right,hi)]
    for tag,l,h in slices:
        local = (z['loc']>=l)&(z['loc']<h)
        for strict in (False,True):
            groups,assigned = classify(z,.999 if strict else .99)
            if strict:
                # Drop contradictions, retaining missing direct calls.
                local &= (z['direct_mother']==3)|(z['direct_mother']==z['mother'])
                local &= ~groups['different']|(z['direct_son']==3)|(z['direct_son']==z['son'])
            for markers,mask in [('all',True),('tv',z['tv'])]:
                for kind in TYPES[:3]:
                    use = local&assigned&groups[kind]&mask
                    i = np.searchsorted(d['bp'],z['bp'][use])
                    check(np.array_equal(d['bp'][i],z['bp'][use]),'phase map')
                    allele = z['daughter'][use]//2
                    g = z['imputed'][use,j]
                    if strict:
                        g = np.where(d['prob'][LEAD][i]>=.999,g,3)
                    direct = z['observed'][use,j]
                    called = g<3
                    hap = d['hap'][LEAD][i][called]
                    check(np.array_equal(hap.sum(1),g[called]),'phase genotype')
                    mismatch = hap!=allele[called,None]
                    mom = (z['mother']==z['direct_mother'])&use
                    both = mom&(z['son']==z['direct_son'])&(kind=='different')
                    yield dict(span=tag,strict=int(strict),markers=markers,kind=kind,
                               assigned=len(i),mother_supported=int(mom.sum()),both_supported=int(both.sum()),
                               direct=int((direct<3).sum()),direct_agree=int((direct==2*allele).sum()),
                               imputed=int(called.sum()),exclude=int((g==2-2*allele).sum()),
                               heterozygous=int((g==1).sum()),copy1_diff=int(mismatch[:,0].sum()),
                               copy2_diff=int(mismatch[:,1].sum()))


def compare(v,windows,ids):
    bounds = np.array([[int(w[k]) for k in ('left','right')] for w in windows])
    start,stop = np.searchsorted(v['loc'],bounds).T
    def sums(values):
        cum = np.r_[0,np.cumsum(values)]
        inside = cum[stop]-cum[start]
        return inside,cum[-1]-inside
    for j,who in enumerate(ids):
        for method in ('direct','imputed'):
            g = v[method][:,j]
            for col,q in enumerate((GIRL,SON,MOM)):
                if who!=LEAD and q!=GIRL:
                    continue
                y = v['queries'][:,col]
                for kind,mask in [('all',True),('tv',v['tv'])]:
                    shared = (y<3)&(g<3)&mask
                    check(np.isin(y[shared],[0,2]).all(),'single query call')
                    n,out = sums(shared)
                    m,bg = sums(shared&(y==2-g))
                    # Compare all windows to the same person's remainder. Only rank
                    # windows with at least as many observations as the selected one.
                    contrast = m/np.maximum(n,1)-bg/out
                    for w,k in enumerate(windows[:7]):
                        if k['window'] not in WINS:
                            continue
                        enough = n>=n[w]
                        yield dict(window=k['window'],id=who,query=q,method=method,markers=kind,
                                   inside=int(n[w]),different=int(m[w]),outside=int(out[w]),
                                   outside_different=int(bg[w]),difference=round(float(contrast[w]),7) if n[w] else 'NA',
                                   windows_at_least_n=int(enough.sum()) if n[w] else 0,
                                   windows_as_low=int((enough&(contrast<=contrast[w]+1e-12)).sum()) if n[w] else 0)


def context(rows):
    # Counts here describe the previously selected windows, including overlaps.
    for name in ('additional','repeat'):
        subset = [r for r in rows if r['query']==name]
        for n in (1,5,9):
            ok = [r for r in subset if int(r['observed'])>=n]
            match = [r for r in ok if r['observed']==r['observed_same']]
            yield dict(query=name,minimum=n,windows=len(ok),agree=len(match),
                       people=len({r['id'] for r in match}),tv_two=sum(int(r['observed_tv'])>=2 for r in match))


def main(src,results,dest):
    check(digest(HERE/'DIAGNOSTICS.md')==PLAN and
          digest(results/'ranked.tsv')=='b27fcd5cc6f958f1554155911c11774e1574b3bb70d6c7ade879462477bc23cd',
          'diagnostic plan and original nominations')
    files = validate()
    z = load(src)
    ids = [r['id'] for r in targets(src)]
    dest.mkdir()
    direct_subset(z,dest)
    old,x = load_grid(files,ids)
    data,d = withheld(old,x,files,ids)
    check(not np.intersect1d(data['loc'],z['loc']).size,'excluded evidence')
    windows = read(REF/'windows')
    save(dest/'lead.tsv',summarize(z,d,windows,ids.index(LEAD)))
    save(dest/'withheld.tsv',compare(data,windows,ids))
    save(dest/'context.tsv',context(read(results/'ranked.tsv')))


if __name__=='__main__':
    main(*(WORK/x for x in sys.argv[1:]))
