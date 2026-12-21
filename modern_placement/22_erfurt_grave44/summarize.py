"""Reduce the compact per-site ledgers. No genotype imputation or new candidate selection."""
from collections import Counter
from stage import OUT,S,G,W,read,save,check


def table(k):
    return read(OUT/(k+'.tsv'))


def state(r,minimum):
    n = int(r['templates'])
    if n<minimum:
        return 'missing'
    if int(r['first_count'])==n:
        return 'first'
    if int(r['second_count'])==n:
        return 'second'
    return 'other'


def readings():
    tips = {r['id']:r['terminal'] for r in table('people')}
    parents = {r['node']:r['parent'] for r in table('tree')}
    paths = {}
    data = {}
    for p in (S,G):
        k = tips[p]
        nodes = set()
        while k:
            nodes.add(k)
            k = parents[k]
        paths[p] = nodes
        data[p] = {(r['chrom'],r['bp']):r for r in table(p+'_reads')}
    check(data[S].keys()==data[G].keys(),'matching read positions')
    shared = paths[S]&paths[G]
    summaries,pairs = [],[]
    for minimum in (1,2):
        for markers in ('all','tv'):
            grid = [k for k,r in data[S].items() if markers=='all' or r['tv']=='1']
            for chrom in ('Y','5'):
                for strict in (('0','1') if chrom=='5' else ('0',)):
                    keys = [k for k in grid if k[0]==chrom and (strict=='0' or data[S][k]['strict']=='1')]
                    record = dict(chrom=chrom,min_templates=minimum,markers=markers,strict=strict,sites=len(keys))
                    tally = Counter()
                    for k in keys:
                        u,v = state(data[S][k],minimum),state(data[G][k],minimum)
                        if u in ('first','second') and v in ('first','second'):
                            tally['both'] += 1
                            if chrom=='5':
                                tally['opposed_supported'] += (u,v)==('first','second')
                            else:
                                node = data[S][k]['branch']
                                tally['path_differences'] += (
                                    node in paths[S]-shared and (u,v)==('second','first') or
                                    node in paths[G]-shared and (u,v)==('first','second'))
                    pairs.append(dict(**record,both=tally['both'],opposed_supported=tally['opposed_supported'],
                                      path_differences=tally['path_differences']))
                    for person,other in ((S,G),(G,S)):
                        if chrom=='5':
                            grids = {'opposed':keys}
                        else:
                            grids = {label:[k for k in keys if data[person][k]['branch'] in nodes]
                                     for label,nodes in [('shared',shared),('own',paths[person]-shared),
                                                         ('alternative',paths[other]-shared),('tip',{tips[person]})]}
                        for label,subset in grids.items():
                            c = Counter(state(data[person][k],minimum) for k in subset)
                            expected = 'second' if (chrom=='Y' and label!='alternative' or chrom=='5' and person==G) else 'first'
                            summaries.append(dict(**record,id=person,subset=label,subset_n=len(subset),
                                                  matches=c[expected],contrary=c['first' if expected=='second' else 'second'],
                                                  mixed_or_other=c['other'],unobserved=c['missing']))
    return summaries,pairs


def controls():
    rows = table('controls')
    for gp in ('0.99','0.999'):
        for tag in ('all','tv'):
            use = [r for r in rows if r['gp']==gp and r['markers']==tag]
            for score in ('opposed','phase','boy_opposed'):
                diffs = [int(r['peer_'+score])-int(r['man_'+score]) for r in use]
                yield dict(gp=gp,markers=tag,measure=score,comparisons=len(use),peer_better=sum(d<0 for d in diffs),
                           tie=diffs.count(0),man_better=sum(d>0 for d in diffs))


def decisions():
    for r in table('phase'):
        if r['region']!='overlap':
            continue
        direct = [x for x in table('direct') if x['region']=='overlap' and x['a'] in (S,W)]
        check(len(direct)==6,'direct pairs')
        passes = sum(x['result']=='pass' for x in direct)
        yield dict(gp=r['gp'],markers=r['markers'],positions=r['sites'],opposed=r['opposed'],
                   same_copy_disagreements=r['same_min'],separate_copy_disagreements=r['separate_min'],
                   direct_pass_of6=passes,continuous=int(int(r['same_min'])==int(r['opposed'])==0 and passes==6))


def derived():
    a,b = readings()
    return dict(read_checks=a,paired_reads=b,control_counts=list(controls()),assessment=list(decisions()))


if __name__=='__main__':
    for k,rows in derived().items():
        p = OUT/(k+'.tsv')
        if not p.exists():
            save(p,rows)
        check(table(k)==[{a:str(b) for a,b in r.items()} for r in rows],k)
        print(k,len(rows))
