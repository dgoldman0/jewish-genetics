"""Rebuild chromosome 7 from the unphased public array and align control chromosomes."""
import subprocess
from quartet import *
from prepare import modern,orient,PAIRS

def run():
    WORK.mkdir(exist_ok=True)
    e=Evidence(HERE)
    e.bind(WORK/'BeharEtAl2013-HumBiol.pdf','Behar et al. 2013, Figure 3, doi:10.3378/027.085.0604',
           '92f6af39b991903cafe46b0668838f896f6f11a92df01f5543dda865f60712fe')
    e.table(PREV,'inputs',BEHAR+', '+BRAY+', '+KG)
    for p in [SIX/'prepare.py',SIX/'config.py',TRACK/'public.py',TRACK/'medieval.py',JAR]:
        bind(e,p)
    e.bind(TRACK/'matches.py','Public diploid detector interface')
    e.table(NINE,'edges',BEHAR)
    q,=[r for r in e.table(PREV,'tests',BEHAR) if r['test']=='26']
    assert (int(q['start']),int(q['end']),int(q['region']))==(LO,HI,16)
    x,=[r for r in e.table(PREV,'extensions',BEHAR+', '+BRAY) if r['n']=='4']
    assert textids(FOCUS)==x['indices'] and int(x['chrom'])==7
    fam,bim,packed=modern(e)
    names=read(bind(e,SHARED/'khazar3_public_samples.tsv'))
    assert [r['orig_id'] for r in names]==fam
    book=people(e)
    labels=[dict(index=i,group=GROUPS[r['group']],panel=r['panel'],source=names[int(r['row'])]['broad_group'],
                 focus=i in FOCUS) for i,r in enumerate(book) if r['group'] in GROUPS]
    assert [r['group'] for r in labels if r['focus']]==list('WWIF')
    assert all(r['source']=='Ashkenazi_French_Jewish' for r in labels if r['group']=='F')
    assert [sum(r['group']==k for r in labels) for k in 'IWFE']==[10,9,6,9]
    save('participants',labels)
    focal=np.array([int(book[i]['row']) for i in FOCUS])
    rfile=bind(e,PREV/'work/r16.npz')
    with np.load(rfile) as f:
        prev=dict(f)
    assert (prev['book'][list(FOCUS)]==focal).all()
    path=bind(e,REF/'ALL.chr7.biallelic_snps.bcf')
    bind(e,path.with_suffix('.bcf.csi'))
    mapfile=bind(e,REF/'gmaps/chr7.b37.gmap.gz')
    ref=read(bind(e,SIX/'work/integrated_call_samples_v3.20130502.ALL.panel'))
    donors=[r['sample'] for r in ref if r['pop'] in ('CEU','GBR','TSI','IBS')]
    assert len(set(donors))==404
    tool=bind(e,ROOT/'tools/mamba_bio/bin/bcftools')
    ids=[l.split()[1] for l in next(SHARED.glob('khazar3*.bim')).open()]
    allpos=sorted(p for c,p in bim if c==7)
    raw_pos=[p for p in allpos if LO<=p<=HI]
    eligible=[p for p in allpos if bim[7,p] and bim[7,p][1] in PAIRS]
    wanted=WORK/'positions.tsv'
    wanted.write_text(''.join(f'7\t{p}\n' for p in eligible))
    data=subprocess.check_output([tool,'query','-R',wanted,'-s',','.join(donors),
                                  '-f',r'%POS\t%ID\t%REF\t%ALT[\t%GT]\n',path])
    variants={}
    for line in data.splitlines():
        p,rs,r,a,g=line.split(b'\t',4)
        p=int(p)
        idx,pair=bim[7,p]
        ab=(a+r).decode()
        flip=orient(pair,ab)
        if flip is None or ids[idx]!=rs.decode():
            continue
        v=np.frombuffer(g+b'\t','u1').reshape(-1,4)
        assert len(v)==404 and (v[:,1]==124).all()
        variants[p]=None if p in variants else (idx,ab,flip,v[:,::2].flatten()-48)
    bp=np.array(sorted(p for p,v in variants.items() if v))
    idx,ab,flip,hap=zip(*(variants[p] for p in bp))
    truth=np.array(hap,'i1').T.reshape(404,2,-1)
    assert np.isin(truth,[0,1]).all()
    def get(markers,j):
        code=(packed[markers][:,j//4] >> ((2*(j%4)).astype('u1')))&3
        return np.array([2,3,1,0],dtype='i1')[code.T]
    gt=get(list(idx),np.arange(len(fam)))
    rev=np.array(flip,bool)
    gt[:,rev]=np.array([2,1,0,3],'i1')[gt[:,rev]]
    b,_,m=np.loadtxt(mapfile,skiprows=1,unpack=True)
    cm=np.interp(bp,b,m)
    assert (np.diff(cm)>=0).all()
    sel=core(bp)
    older=core(prev['bp'])
    assert np.array_equal(prev['bp'][older],bp[sel])
    assert np.array_equal(truth[:,:,sel].reshape(808,-1),prev['truth'][:,older])
    assert np.array_equal(gt[:,sel],prev['gt'][:,older])
    assert np.allclose(cm[sel],prev['cm'][older],rtol=0,atol=1e-7)
    ch,pos,_,x,key,tv,h,search=arrays(e)
    grid=7*10**9+bp
    disc=np.isin(grid,search)
    check=np.isin(grid,key)
    for u in ('search','check','tv'):
        arr={'search':disc,'check':check,'tv':np.isin(ab,['AC','CA','GT','TG'])}[u]
        assert np.array_equal(arr[sel],prev[u][older])
    included=set(bp.tolist())
    rows=[]
    for p in raw_pos:
        marker=bim[7,p]
        assert marker
        a=get([marker[0]],focal)[:,0]
        rows.append(dict(bp=p,aligned=p in included,complete=(a<3).all(),
                      conflict=(a==0).any() and (a==2).any(),forced=(a<3).all() and ((a==0).any()!=(a==2).any())))
    save('original',rows)
    aux=~np.isin(np.arange(len(gt)),focal)
    assert aux.sum()==1770
    path=WORK/'panel.npz'
    np.savez(path,bp=bp,cm=cm,ab=ab,gt=gt[focal],background=gt[aux],truth=truth,disc=disc,check=check,
             tv=np.isin(ab,['AC','CA','GT','TG']))
    e.bind(path,BEHAR+', '+KG)
    save('grid',[dict(raw=len(allpos),aligned=len(bp),raw_inside=len(rows),aligned_inside=sel.sum(),
                   first=cm[sel][0],last=cm[sel][-1],search=(disc&sel).sum(),check=(check&sel).sum(),
                   new=(sel&~(disc|check)).sum(),transversions=(sel&np.isin(ab,['AC','CA','GT','TG'])).sum())])
    e.close()
    print(table('grid'),flush=True)

if __name__=='__main__':
    run()
