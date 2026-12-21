"""Use Discovery 0.8 with separate source releases for coarse labels and terminal assignments."""
from stage import OUT,REF,TREE,YSHA,S,M,D,W,G,H,check,read,save,digest
from genetic_network.model import Panel
from genetic_network.lineages import report,read as decode


def results():
    people = read(OUT/'people.tsv')
    panel = Panel.read(REF/'panel')
    records = decode(REF/'births')
    eligible = [r for r in people if r['panel']=='1']
    check(len(eligible)==22 and all(r['id'] not in panel.reserved for r in eligible),'Erfurt subset')
    h = {r['key']:r['sha256'] for r in read(OUT/'inputs.tsv')}
    queries,comparisons,models,paths = [],[],[],[]
    for source in ('publication','automatic','terminal','mapped'):
        tree = source=='mapped'
        calls = [dict(kind='lineages',schema=1,release=panel.digest)]
        meta = dict(tree='YFull',version='14.08.00') if tree else dict(tree=None,version=None)
        if tree:
            calls.append(dict(kind='tree',system='Y',**meta,aliases={},source=TREE,source_sha256=YSHA,
                              parents={r['node']:r['parent'] or None for r in read(OUT/'tree.tsv')}))
        for r in eligible:
            p = r['id']
            check(panel.people[p]['assay']==r['assay'],'assay')
            for system in ('Y','mt'):
                if system=='Y' and r['sex']!='M' or system=='mt' and source!='publication':
                    continue
                if source=='publication':
                    label = r[source+'_'+system]
                    citation,key = 'Waldman et al. doi:10.1016/j.cell.2022.11.002, register','archaeology'
                else:
                    label = r['terminal' if tree else source]
                    citation,key = 'AADR v66.p1, YFull 12.03, doi:10.7910/DVN/FFIDCW','annotation'
                if label.startswith('n/a') or label in ('..','-',''):
                    continue
                calls.append(dict(kind='observation',person=p,system=system,assay=r['assay'],id=p+'_'+system,
                                  source=citation,source_sha256=h[key],method='archive',branch=label,
                                  resolution=source,**meta,support='reported',flags=[]))
        tests = [('boy_Y',dict(start=S,system='Y'))]
        if source=='publication':
            tests += [('boy_mt',dict(start=S,system='mt')),('woman_mt',dict(start=W,system='mt')),
                      ('known',dict(trio=(S,M,D))),('overlap',dict(trio=(G,S,W)))]
        elif tree:
            tests += [('man_Y',dict(start=G,system='Y')),('overlap',dict(trio=(G,S,W)))]
        for test,opts in tests:
            tables = report(panel,calls,records=records,**opts)
            for name,sink in [('summary',queries),('comparisons',comparisons),('models',models),('transmissions',paths)]:
                for item in tables.get(name,([],None))[0]:
                    row = dict(source=source,test=test,**item)
                    if name=='summary':
                        for k in ('models','open_models','challenged_models'):
                            row.setdefault(k,'NA')
                    sink.append(row)
    return dict(searches=queries,lineages=comparisons,trios=models,paths=paths)


if __name__=='__main__':
    for name,rows in results().items():
        p = OUT/(name+'.tsv')
        if not p.exists():
            save(p,rows)
        check(read(p)==[{k:'' if v is None else str(v) for k,v in r.items()} for r in rows],name)
        print(name,len(rows))
