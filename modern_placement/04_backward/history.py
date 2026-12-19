"""Audit the public historical roster and count alleles directly from the 2M calls."""
from collections import Counter
from pathlib import Path
import csv
import sys
import numpy as np
from common import OUT, HERE, WORK, PERIOD, require, save, table, sources, digest, grid

FROZEN = 'f61459db5e7675d4678888e496396eadcedf667fcf889f872dc1607f29e417be'


def lock():
    require(digest(OUT/'frozen.tsv')==FROZEN,'Frozen list')
    for r in table('frozen'):
        require(digest(HERE/r['path'])==r['sha256'],r['path'])


def unpack(z,idx):
    return (z[:,idx//4] >> (6-2*(idx%4)).astype('u1'))&3


def period(year):
    return PERIOD[0 if year>=1400 else 1 if year>850 else 2 if year>500 else 3]


def stratum(r):
    return r['period'],r['country'],r['assay'],r['coverage']


def limits(text):
    if not text.startswith('['):
        return None
    vals = text.strip('[]').split(',')
    if len(vals)!=2:
        return None
    try:
        return [float(x) for x in vals]
    except ValueError:
        return None


def quality(t,files,packed,ch,bp,tv,f):
    from data import snp_bases
    burials = {r['person']:r for r in t['burials']}
    roster = [r for r in t['roster'] if r['role'] in {'FOCAL_ERFURT','FOCAL_NORWICH','BG_HISTORICAL'}
              or r['genetic_id'] in burials]
    names = {r['genetic_id'] for r in roster}
    require(len(roster)==len(names)==len({r['master_id'] for r in roster})==5922,'Unique roster')
    with files['anno'].open(encoding='utf-8-sig',errors='replace') as fp:
        ann = {r[0].strip():[x.strip() for x in r] for r in csv.reader(fp,delimiter='\t') if r[0].strip() in names}
    require(names==set(ann)|set(burials),'Missing dates')
    bases = snp_bases(files['snp'],ch,bp,tv)
    mid = (f>=.4)&(f<=.6)&tv
    checks = []
    for letter,alleles in [('C', ('AC','CA')), ('G', ('GT','TG'))]:
        at = np.flatnonzero(mid & np.isin(bases,alleles))
        expected = np.where(np.char.startswith(bases[at],letter),2,0).astype('u1')
        num,den = [],[]
        for k in range(0,len(packed),128):
            v = unpack(packed[k:k+128],at)
            num.extend((v==expected).sum(1))
            den.extend((v<3).sum(1))
        checks.append((np.array(num),np.array(den)))
    prior = {r['genetic_id']:float(r['mean_GC_over_AT']) for r in t['audit']}
    out = []
    for r in roster:
        k = r['genetic_id']
        i = int(r['idx'])
        snps = int(r['snps_1240k'])
        year = float(r['date_ce'])
        lab = r['data_type']
        if k in burials:
            b = burials[k]
            require(b['date']=='July 1348 CE' and year==1348 and b['build']=='GRCh37' and
                    b['source_pass']=='YES' and int(b['sites'])==snps and lab=='TW_WGS',k)
            x,hap,warning,source = 'NA','NA','NA','PRJEB107193'
            mt,damage = f"[{b['mt_low']},{b['mt_high']}]",float(b['read_ct_pct'])/100
        else:
            a = ann[k]
            require(a[2]==r['master_id'] and a[12]==r['full_date'] and a[12] not in ('..','') and
                    round(1950-float(a[10]),1)==year and a[21]==lab and int(a[26])==snps and
                    a[47]==r['assessment'],('Source fields',k))
            require(k.endswith('.SG') if 'Shotgun' in lab else k.endswith('.TW') if 'Twist' in lab
                    else k.endswith('.AG'),('Assay',k))
            mt,damage,x,hap,warning,source = [a[j] for j in (39,40,42,43,48,7)]
        counts = [int(n[i]) for _,n in checks]
        skew = np.mean([v[i]/n[i] if n[i] else 0 for v,n in checks])
        if k in prior:
            require(abs(skew-prior[k])<.00006,('GC check',k,skew,prior[k]))
        exclude,review = [],[]
        if r['assessment'].lower()!='pass':
            exclude.append('release')
        if min(counts)==0 or skew>=.55 or skew<.45:
            exclude.append('GC')
        if limits(mt) and limits(mt)[0]<.90:
            exclude.append('mt')
        if any(limits(val) and limits(val)[1]>.05 for val in (x,hap)):
            exclude.append('X')
        if not limits(mt):
            review.append('mt_unknown')
        if r['sex']=='M' and not (limits(x) or limits(hap)):
            review.append('X_unknown')
        if damage in ('..','n/a','NA',''):
            review.append('damage_unknown')
        if warning not in ('NA','..',''):
            review.append('warning')
        coverage = 'low' if snps<200000 else 'middle' if snps<600000 else 'high'
        out.append(dict(idx=i,id=k,role=r['role'],country=r['country'],site=r['locality'],
            period=period(year),mean_ce=year,full_date=r['full_date'],source=source,build='GRCh37',
            assay=lab,snps1240k=snps,coverage=coverage,release=r['assessment'],damage=damage,mt=mt,
            x=x,hapcon=hap,warning=warning,gc=round(skew,6),ac=counts[0],gt=counts[1],
            review=','.join(review) or 'none',exclude=','.join(exclude) or 'none'))
    save('quality',out)
    print('Historical records:',len(out),Counter(r['exclude'] for r in out),flush=True)
    return out


def eligible():
    return [r for r in table('quality') if r['exclude']=='none']


def prepare_history(cache):
    lock()
    t,files = sources(cache)
    ch,bp,tv,cm,f = grid(files,t)
    with np.load(files['matrix']) as z:
        packed = z['packed_mat']
    quality(t,files,packed,ch,bp,tv,f)
    people = eligible()
    ix = np.array([int(r['idx']) for r in people if r['role']=='BG_HISTORICAL'])
    require(len(ix)>2000,'Historical frequency reference')
    # Tabulate per packed byte in chunks. The final padding is outside the map.
    totals = np.zeros((4,packed.shape[1]),'i8')
    typed = np.zeros_like(totals)
    for k in range(0,len(ix),128):
        chunk = packed[ix[k:k+128]]
        for j in range(4):
            x = (chunk>>(6-2*j))&3
            known = x<3
            typed[j] += known.sum(0)
            x[~known]=0
            totals[j] += x.sum(0,dtype='i8')
    q = (totals/np.maximum(1,2*typed)).T.ravel()[:len(ch)]
    np.savez(WORK/'map.npz',q=q,cm=cm,tv=tv)
    print('Eligible by period:',Counter(r['period'] for r in people),flush=True)


if __name__=='__main__':
    prepare_history(Path(sys.argv[1]))
