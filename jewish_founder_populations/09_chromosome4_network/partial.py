"""Challenge the selected eight-centimorgan windows with fixed phased copies."""
import numpy as np
from locus import WORK,OUT,read,digest,resume
from markers import forced
from carriers import search,windows
from third import sources,SEEDS

def run():
    d=dict(np.load(WORK/'data.npz'))
    e=resume()
    e.bind(WORK/'conditional.tsv','Implied alleles at public markers')
    required=forced(*d['gt'][d['ids']])[0]
    s,x,y,z=d['truth'].transpose(1,0,2)
    known=forced(np.where(d['inputs'][0,0]==3,3,s+x),np.where(d['inputs'][1,0]==3,3,s+y))[0]
    spans=dict(windows(d))
    rows=[]
    trace=[]
    for source,ids,grid,gt in sources(d):
        phased=[]
        for seed in SEEDS:
            path=WORK/f'third_{source}_{seed}.npy'
            rec,=[r for r in read(OUT/'third_phase.tsv') if r['array']==source and int(r['seed'])==seed]
            assert digest(path)==rec['calls_sha256']
            phased.append(np.load(path))
        phase=np.stack(phased,axis=1)
        for kind,allele,g,h in [('observed',required,gt[:len(ids)],phase[:len(ids)]),
                                   ('carrier',known,gt[len(ids):],phase[len(ids):]),
                                   ('unrelated',known,np.roll(gt[len(ids):],1,axis=0),
                                    np.roll(phase[len(ids):],1,axis=0))]:
            for i,q in enumerate(r for r in search(d,grid,allele,g) if r['scope']=='window'):
                if not q['passes'] and kind=='observed':
                    continue
                key=q['best']
                a=allele if kind=='observed' else allele[i]
                index=ids[i] if kind=='observed' else i
                start=float(key[3:])
                valid=(a>=0)&(g[i]<3)&spans[key]
                assert valid.sum()==q['typed']
                disc=valid&d['search']
                hold=valid&~d['search']
                same=h[i]==a
                def match(mask):
                    return same[:,:,mask].mean(2) if mask.any() else np.zeros((3,2))
                choice=match(disc).argmax(1)
                ix=np.arange(3)
                left=d['cm']<start+4
                check=match(hold)
                scores=check[ix,choice]
                delta=scores-check[ix,1-choice]
                halves=np.minimum(match(valid&left),match(valid&~left))[ix,choice]
                passes=(scores>=.95)&(delta>0)&(halves>=.9)&disc.any()
                rows.append(dict(array=source,kind=kind,index=index,start_cm=start,end_cm=start+8,
                                 genotype=q['passes'],screened=q['tested'],n_check=hold.sum(),
                                 lowest=scores.min(),highest=scores.max(),minimum_half=halves.min(),
                                 seed_passes=passes.sum(),passes=q['passes'] and passes.all()))
                if kind=='observed':
                    for win,mask in spans.items():
                        if not win.startswith('win'):
                            continue
                        m=mask&(a>=0)&(g[i]<3)
                        bad=m&(g[i]==2*(1-a))
                        tv=m&d['tv']
                        aux=m&~d['search']
                        if (m.sum()>=80 and m.sum()*100>=95*(mask&grid&(a>=0)).sum()
                            and 100*bad.sum()<=m.sum() and tv.sum()>=10 and (bad&tv).sum()<=1
                            and aux.sum()>=25 and 100*(bad&aux).sum()<=2*aux.sum()):
                            trace.append(dict(array=source,index=index,start_cm=float(win[3:]),
                                              end_cm=float(win[3:])+8,n=m.sum(),conflict=bad.sum(),chosen=win==key))
    e.save('third',rows)
    e.save('windows',trace)
    e.close()
    for source in ('Behar','Bray'):
        for k in ('observed','carrier','unrelated'):
            a=[r for r in rows if r['kind']==k and r['array']==source]
            print(source,k,len(a),sum(r['genotype'] for r in a),sum(r['passes'] for r in a))

if __name__=='__main__':
    run()
