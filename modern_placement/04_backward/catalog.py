"""Connect second-step evidence to the originating intervals and burial records."""
from collections import Counter,defaultdict
from common import HERE,read,table,save
from history import eligible


def main():
    rows=table('paths')
    modern={r['seed']:r for r in table('seeds')}
    people={r['id']:r for r in eligible()}
    labels=read(HERE.parent/'03_blind'/'outputs'/'labels.tsv')
    def panel(k):
        return 'Bray' if k[0]=='B' else labels[int(k[1:])]['population']
    def focal(x):
        return people[x]['role']!='BG_HISTORICAL'
    groups=defaultdict(list)
    annotated=[]
    for r in rows:
        key=r['seed']
        s=modern[key]
        x,y=r['recent'],r['earlier']
        priority=focal(x) or focal(y)
        for group in ['all',s['grid'],*(['focal'] if priority else [])]:
            groups[group,r['already']].append(r)
        if priority:
            entry={k:s[k] for k in ('grid','chrom','start_bp','end_bp','prior_spans')}
            entry.update(panel_a=panel(s['a']),panel_b=panel(s['b']))
            for name in ('recent','earlier'):
                rec=people[r[name]]
                for k in ('country','site','full_date','assay','review'):
                    entry[name+'_'+k]=rec[k]
            annotated.append(dict(**entry,**r))
    save('focal_paths',annotated)
    out=[]
    for (group,old),paths in sorted(groups.items()):
        out.append(dict(group=group,already=old,paths=len(paths),starts=len({r['seed'] for r in paths}),
                    recent=len({r['recent'] for r in paths}),earlier=len({r['earlier'] for r in paths}),
                    earlier_by_start=len({(r['seed'],r['earlier']) for r in paths}),
                    comparisons=sum(r['status']=='compared' for r in paths)))
    save('routes',out)


if __name__=='__main__':
    main()
