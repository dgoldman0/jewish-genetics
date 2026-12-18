"""Public rosters, quality checks and common GRCh37 coordinates."""
from hashlib import sha256
import numpy as np
from public import MED,ITA,EAST,DEM,TS,SHARED,BEHAR,SITES,AADR

TAR=['ROQ2','ROQ3','ROQ13','ROQ1','ROQ4','ROQ5','ROQ7']
NETWORK=MED.parents[1]/'jewish_founder_populations/02_medieval_networks'
CORE='Erfurt_ME'
EASTERN='Erfurt_EU'
SIDES=['Western_Ashkenazi','Eastern_Ashkenazi']
CROSS=['Italy','Turkey','Morocco']
ASH='Ashkenazi'

def people(e):
    rows=e.table(MED,'people',BEHAR)
    assert [int(r['index']) for r in rows]==list(range(325))
    return rows

def quality(e):
    rows=e.table(EAST,'aadr',AADR)
    bur=e.table(MED,'burials',SITES)
    roster=e.table(MED.parent/'01_sepharad_diaspora','burials',SITES)
    out=[]
    for i,r in enumerate(rows):
        if r['group'] not in (CORE,EASTERN):
            continue
        assert r['assessment']=='Pass' and r['assay'] in ('1240k','1240k,Twist1.4M')
        assert r['date'].endswith('CE') and r['damage'] and r['mt_match']
        out.append(dict(id=r['id'],group=r['group'],row=i,date=r['date'],assay=r['assay'],
                        damage=r['damage'],mt=r['mt_match'],x=r['angsd_x'],hapcon=r['hapcon_x'],
                        kin=r['family']!='..',warning=r['warnings'],sites=r['sites']))
    assert len(out)==23 and sum(r['kin'] for r in out)==4
    for b in bur:
        assert b['build']=='GRCh37' and b['source_pass']=='YES' and b['date']=='July 1348 CE'
        r=next(r for r in roster if r['person']==b['person'])
        assert r['year_ce']=='1348' and r['sites']==b['sites'] and r['grave']==b['grave']
        assert 0<float(b['capture_ct_pct'])<100 and float(b['mt_low'])>.9
        out.append(dict(id=b['person'],group='Tarrega_'+b['group'],row=TAR.index(b['person']),date=b['date'],
                        assay='capture + shotgun',damage=b['read_ct_pct']+'%',mt=b['mt_match'],
                        x='NA',hapcon='NA',kin=b['person'] in ('ROQ2','ROQ13'),
                        warning='NA',sites=b['sites']))
    assert len({r['id'] for r in out})==30
    return {r['id']:r for r in out}

def prior(e,name):
    checks={r['source'].split('/')[-1]:r['sha256'] for r in e.table(ITA,'search_inputs',BEHAR)}
    return e.bind(SHARED/name if name.endswith('.fam') else MED/'work'/name,
                  BEHAR+(', '+SITES if name=='observed.npz' else ''),checks[name])

def arrays(e):
    with np.load(prior(e,'discovery.npz')) as f:
        ch,bp,cm,x=(f[k] for k in ('chrom','bp','cm','modern'))
    with np.load(prior(e,'observed.npz')) as f:
        c,pos,tv,g=(f[k] for k in ('chrom','bp','tv','modern'))
    key=c.astype('i8')*10**9+pos
    main=ch.astype('i8')*10**9+bp
    assert (np.diff(key)>0).all() and (np.diff(main)>0).all() and not np.intersect1d(key,main).size
    assert x.shape==(325,94891) and g.shape==(325,97897) and tv.sum()==17148
    return ch,bp,cm,x,key,tv,g,main

def extract(e,name):
    checks={r['source']:r['sha256'] for r in e.table(EAST,'inputs',AADR+', '+SITES+', '+BEHAR)}
    return np.load(e.bind(EAST/'work'/name,{'aadr.npy':AADR+', '+SITES,'modern.npy':BEHAR,
        'grid.npz':AADR+', '+BEHAR,'tarrega.npy':SITES}[name],checks[name]),mmap_mode='r')

def map37(e):
    checks={r['source']:r['sha256'] for r in e.table(DEM,'map_inputs',AADR)}
    path=e.bind(TS/'work/eig_mod2c/mod2c_all.snp',AADR)
    ch,bp=np.loadtxt(path,usecols=(1,3),dtype='i8',unpack=True)
    with extract(e,'grid.npz') as f:
        tv,at=f['tv'],f['array']
    for tag,arr in [('chrom_i1',ch.astype('i1')),('bp37_i4',bp.astype('<i4')),('transversion_bool',tv.astype(bool))]:
        assert sha256(arr.tobytes()).hexdigest()==checks[tag],tag
    return ch,bp,tv,at

def load_ancient(e,q):
    erf=extract(e,'aadr.npy')
    tar=extract(e,'tarrega.npy')
    roster=e.table(EAST,'tarrega',SITES)
    a={}
    for k,r in q.items():
        if k in TAR:
            for suffix in ('','_capture'):
                j=next(i for i,v in enumerate(roster) if v['id']==k+suffix)
                assert int(roster[j]['sites'])==(tar[j]<3).sum()
                a[k+suffix]=tar[j]
        else:
            a[k]=erf[r['row']]
        assert (a[k]<3).sum()==int(r['sites']),k
    return a

def medieval(e,book,q):
    fam=[line.split()[1] for line in prior(e,next(SHARED.glob('khazar3*.fam')).name).open()]
    ids={fam[int(r['row'])]:i for i,r in enumerate(book)}
    assert len(ids)==325
    out=[]
    for r in e.table(TS,'diaspora_ibd_top_tracts',SITES+', '+BEHAR):
        k=r['med_id']
        if k=='I14852.AG.TW':
            continue
        i=ids[r['mod_iid']]
        assert r['target_group']==book[i]['group'] and float(r['len_cm'])>=8
        out.append(dict(person=k,index=i,panel=book[i]['panel'],group=q[k]['group'],chrom=int(r['ch']),
                        start_bp=int(r['start_bp']),end_bp=int(r['end_bp']),start_cm=float(r['start_cm']),
                        end_cm=float(r['end_cm']),cm=float(r['len_cm'])))
    def key(r):
        return tuple(str(r[k]) for k in ('person','index','chrom','start_bp','end_bp'))
    assert len(set(map(key,out)))==802
    for file,groups in [('erfurt',[CORE]),('replay',['Tarrega_western','Tarrega_Iberian'])]:
        old=e.table(MED,file,SITES+', '+BEHAR)
        assert set(map(key,old))=={key(r) for r in out if r['group'] in groups}
    return out
