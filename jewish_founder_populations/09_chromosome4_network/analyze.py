"""Summaries of blinded controls, compatibility and third-person matches."""
from collections import defaultdict
import numpy as np
from locus import HERE,OUT,MED,PAIR,read,dump

def table(k):
    return read(OUT/(k+'.tsv'))

def share(r):
    return r['passes']=='True'

def network():
    book=read(MED/'outputs/people.tsv')
    select=lambda k:[int(r['index']) for r in book if r['panel']==k]
    graph=defaultdict(lambda:defaultdict(list))
    for r in table('edges'):
        u,v=int(r['i']),int(r['j'])
        edge=(int(r['chrom']),float(r['start_cm']),float(r['end_cm']))
        graph[u][v].append(edge)
        graph[v][u].append(edge)
    def restrict(i,j,avoid):
        return {k:[edge for edge in edges if edge[0] not in avoid] for k,edges in graph[i].items()
                if k!=j and any(c not in avoid for c,_,_ in edges)}
    def overlap(a,b):
        return max([0.]+[min(r,y)-max(l,x) for c,l,r in a for d,x,y in b if c==d])
    pairs=[]
    detail=[]
    direct=graph[PAIR[0]][PAIR[1]]
    assert len(direct)==1 and direct[0][0]==4
    locus=direct[0]
    for i in select('Italy'):
        for j in select('Ashkenazi'):
            matches=graph[i].get(j,[])
            for label,avoid in [('chr4',{4}),('own',{4}|{z[0] for z in matches})]:
                a,b=restrict(i,j,avoid),restrict(j,i,avoid)
                shared=sorted(a.keys()&b.keys())
                hits=[overlap(a[k],b[k]) for k in shared]
                pairs.append(dict(omit=label,italian=i,ashkenazi=j,segments=len(matches),
                                  remaining=sum(c not in avoid for c,_,_ in matches),
                                  i_degree=len(a),a_degree=len(b),common=len(shared),
                                  overlapping=sum(y>=4 for y in hits),max_cm=max([0.]+hits)))
                if (i,j)!=PAIR or label!='chr4':
                    continue
                for k in sorted(set(graph[i])&set(graph[j])-{i,j}):
                    def core(t):
                        return [(c,max(l,locus[1]),min(r,locus[2])) for c,l,r in graph[t][k]
                                if c==4 and l<locus[2] and r>locus[1]]
                    ia,aa=core(i),core(j)
                    def lengths(seq):
                        return sum(r-l for c,l,r in seq)
                    detail.append(dict(index=k,panel=book[k]['panel'],i_chr4_cm=lengths(ia),
                                       a_chr4_cm=lengths(aa),joint_chr4_cm=overlap(ia,aa),
                                       i_outside=len(a.get(k,[])),a_outside=len(b.get(k,[])),
                                       common_outside=k in shared,overlap_outside_cm=overlap(a.get(k,[]),b.get(k,[]))))
    ranks=[]
    for label in ('chr4','own'):
        subset=[r for r in pairs if r['omit']==label]
        ref,=[r for r in subset if (r['italian'],r['ashkenazi'])==PAIR]
        for group in ('all','matched'):
            others=[r for r in subset if r!=ref and (group=='all' or r['segments']>0)]
            for metric in ('common','overlapping','i_degree','a_degree'):
                values=np.array([r[metric] for r in others])
                high=(values>=ref[metric]).sum()
                ranks.append(dict(omit=label,comparison=group,metric=metric,value=ref[metric],
                                  others=len(values),median=np.median(values),at_least=high,
                                  greater=(values>ref[metric]).sum(),upper_fraction=(high+1)/(len(values)+1)))
    return dict(pairs=pairs,neighbors=detail,ranks=ranks)

def calculate():
    copy=table('copies')
    summary=[]
    for kind in ('observed','full','switch','unrelated'):
        z=[r for r in copy if r['kind']==kind]
        ids={r['trial'] for r in z}
        trials=sum(all(share(r) for r in z if r['trial']==t) for t in ids)
        summary.append(dict(kind=kind,trials=len(ids),passes=trials,rate=trials/len(ids),
                            **{k:np.median([float(r[k]) for r in z]) for k in ('match','min_switch','tv','additional')}))
    data=table('carriers')
    trials=table('trials')
    phased=table('third')
    groups=[]
    controls=[]
    gates=[]
    def rule(test,value,passes):
        gates.append(dict(test=test,value=value,passes=bool(passes)))
    rule('full_positive',summary[1]['rate'],summary[1]['rate']>=.80)
    for r in summary[2:]:
        rule('full_'+r['kind'],r['rate'],r['rate']<=.05)
    rule('original_pair',summary[0]['passes'],summary[0]['passes']==1)
    for array in ('Behar','Bray'):
        sub=[r for r in data if r['array']==array]
        for panel in sorted({r['panel'] for r in sub})+['all']:
            z=[r for r in sub if panel=='all' or r['panel']==panel]
            people={r['index'] for r in z}
            for scope in ('full','half','window'):
                k=[r for r in z if r['scope']==scope]
                groups.append(dict(array=array,panel=panel,scope=scope,n=len(people),
                                   tested=sum(r['covered']=='True' for r in k),passed=sum(map(share,k))))
        for scope in ('full','half','window','phased_window'):
            rates=[]
            for kind in ('carrier','unrelated'):
                z=[r for r in (phased if scope=='phased_window' else trials)
                   if r['array']==array and r['kind']==kind and r.get('scope',scope)==scope]
                assert len(z)==192
                rates.append(sum(map(share,z))/len(z))
                controls.append(dict(array=array,test=scope,kind=kind,trials=len(z),
                                     passed=sum(map(share,z)),rate=rates[-1]))
            rule(array+'_'+scope+'_calibration',rates[0],rates[0]>=.80 and rates[1]<=.05)
    net=network()
    core=[r for r in net['neighbors'] if r['joint_chr4_cm']>=4]
    rule('common_4cm',len(core),len(core)>0)
    for r in net['ranks']:
        if r['metric']=='common':
            rule('network_'+r['omit']+'_'+r['comparison'],r['upper_fraction'],r['upper_fraction']<=.05)
    return dict(phase_summary=summary,panels=groups,controls=controls,decisions=gates,**net)

def chart(results):
    from charts import panels,bars,finish,INK,TEAL,STEEL,COPPER
    a,b=panels('How much of the chromosome 4 match might other people carry?',
               'Selected eight-centimorgan windows','Other chromosomes',
               'The pale band marks the original match. The six darker green windows share a three-centimorgan interval marked in blue.')
    a.figure.subplots_adjust(left=.131,right=.954,wspace=.63)
    grid,=table('grid')
    a.axvspan(float(grid['start_cm']),float(grid['end_cm']),color='#edf3f4')
    core=table('unused')[0]
    a.axvspan(float(core['start_cm']),float(core['end_cm']),color='#c3d8f2')
    selected=sorted([r for r in table('third') if r['kind']=='observed'],
                    key=lambda r:(r['array'],float(r['start_cm'])))
    for i,r in enumerate(selected):
        a.plot([float(r['start_cm']),float(r['end_cm'])],[i,i],lw=5,solid_capstyle='butt',
               color=COPPER if r['array']=='Behar' else TEAL if share(r) else '#7aa89d')
    a.set_yticks([0,6],['Romanian Jewish','Ashkenazi'])
    a.set_xticks(range(155,176,5))
    a.set_ylim(len(selected)-.3,-.7)
    a.set_xlabel('Chromosome 4 position (centimorgans)',labelpad=8)
    rows=[r for r in results['pairs'] if r['omit']=='chr4']
    counts=np.bincount([r['common'] for r in rows])
    focus,=[r['common'] for r in rows if (r['italian'],r['ashkenazi'])==PAIR]
    b.grid(axis='x',visible=False)
    b.grid(axis='y',color='#e1e8eb',lw=.8)
    b.bar(range(len(counts)),counts,color=[COPPER if i==focus else STEEL for i in range(len(counts))])
    b.set_xlabel('People matching both partners',labelpad=8)
    b.set_ylabel('Italian Jewish–Ashkenazi pairs',labelpad=9)
    b.set_ylim(0,max(counts)*1.19)
    b.set_xticks(range(len(counts)))
    b.text(focus,counts[focus]+.03*max(counts),'Focal pair',fontsize=9,ha='center',color=COPPER)
    finish(HERE)

if __name__=='__main__':
    results=calculate()
    for k,v in results.items():
        dump(OUT/(k+'.tsv'),v)
    chart(results)
