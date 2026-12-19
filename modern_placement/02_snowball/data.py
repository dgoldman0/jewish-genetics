"""Align public genotypes by physical position and strand before any search."""
import csv
from hashlib import sha256
import h5py
import numpy as np

from study import require, save

PAIRS = {'AC','CA','GT','TG','AG','GA','TC','CT'}
COMPLEMENT = str.maketrans('ACGT','TGCA')
FLIP = np.array([2,1,0,3], np.uint8)


def orientation(derived, reference):
    if derived not in PAIRS or reference not in PAIRS:
        return -1
    if derived in (reference, reference.translate(COMPLEMENT)):
        return 0
    if derived[::-1] in (reference, reference.translate(COMPLEMENT)):
        return 1
    return -1


def audit_people(t, files, ids, raw, tv, freq, bases):
    """Verify every historical row with the actual annotation or burial record."""
    roster = {r['genetic_id']:r for r in t['roster']}
    with files['anno'].open(encoding='utf-8-sig', errors='replace') as fp:
        wanted = set(ids[325:])
        ann = {r[0]:r for r in csv.reader(fp, delimiter='\t') if r[0] in wanted}
    burials = {r['person']:r for r in t['burials']}
    pilot = {r['recipient']:r for r in t['recipients']}
    require(wanted == set(ann) | set(burials), 'Annotation coverage')
    mid = (freq>=.4)&(freq<=.6)&tv
    gc = []
    for letter, alleles in [('C', ('AC','CA')), ('G', ('GT','TG'))]:
        at = np.flatnonzero(mid & np.isin(bases, alleles))
        v = raw[:,at]
        expected = np.where(np.char.startswith(bases[at],letter), 2, 0)
        gc.append((v==expected).sum(1)/np.maximum(1,(v<3).sum(1)))
    skew = np.mean(gc,axis=0)
    prior = {r['genetic_id']:float(r['mean_GC_over_AT']) for r in t['audit']}
    records = []
    for i,k in enumerate(ids[325:]):
        r = roster[k]
        if k in prior:
            require(abs(skew[i]-prior[k])<.00006, f'G/C polarity {k}')
        if k in burials:
            b = burials[k]
            check = b['date']=='July 1348 CE' and b['build']=='GRCh37' and b['source_pass']=='YES'
            require(check and float(b['mt_low'])>.90 and float(b['read_ct_pct'])>0
                    and int(b['sites'])==(raw[i]<3).sum(), k)
            lab = 'capture + shotgun'
            damage, mt = float(b['read_ct_pct'])/100, f"[{b['mt_low']},{b['mt_high']}]"
            x, hap, warn, doi = 'NA','NA','NA','PRJEB107193'
        else:
            a = ann[k]
            lab = a[21].strip()
            require(lab == r['data_type'] and a[12].strip()==r['full_date']
                    and r['full_date'] not in ('..','') and a[47].strip() == r['assessment']
                    and a[2].strip()==r['master_id'] and int(a[26])==int(r['snps_1240k'])
                    and round(1950-float(a[10]),1)==float(r['date_ce']), k)
            require(lab in {'AG':['1240k'], 'TW':['1240k,Twist1.4M','Twist1.4M'],
                            'SG':['Shotgun']}[k.split('.')[-1]], k)
            mt,damage,x,hap,warn,doi = [a[j].strip() for j in (39,40,42,43,48,7)]
        if k in pilot:
            require(lab==pilot[k]['assay'] and pilot[k]['build']=='GRCh37', k)
        flags = []
        if r['assessment'].lower()!='pass':
            flags.append('provisional')
        if damage in ('..','n/a',''):
            flags.append('damage_missing')
        if not mt.startswith('['):
            flags.append('mt_missing')
        elif float(mt[1:].split(',')[0]) < .90:
            flags.append('mt_lower_under_90pct')
        for est in [x,hap]:
            if est.startswith('[') and float(est.split(',')[1].strip('] '))>.05:
                flags.append('x_upper_over_5pct')
                break
        if skew[i] >= .55 or skew[i] < .45:
            flags.append('GC_skew')
        if warn not in ('..','NA',''):
            flags.append('release_warning')
        records.append(dict(id=k, series='medieval' if i<31 else 'later', mean_ce=r['date_ce'],
                            full_date=r['full_date'], country=r['country'], site=r['locality'],
                            source=doi, build='GRCh37', assay=lab, release=r['assessment'],
                            snps1240k=r['snps_1240k'], damage=damage, mt=mt, x=x, hapcon=hap,
                            warning=warn, mid_gc=round(skew[i],5), review=','.join(flags) or 'none'))
    save('quality', records)
    return records


def snp_bases(path, chrom, bp, tv):
    """Verify order, allele pairs and transversion flags on the 2M subset."""
    out = []
    with path.open() as fp:
        for line in fp:
            _, c, _, p, a, b = line.split()
            j = len(out)
            if j<len(bp) and c==str(chrom[j]) and int(p)==bp[j] and a+b in PAIRS:
                out.append(a+b)
    require(len(out)==len(bp), 'SNP position or strand')
    out = np.asarray(out)
    require(np.array_equal(np.isin(out,['AC','CA','TG','GT']),tv), 'Transversions')
    return out


def genotypes(t, files, ids):
    roster = t['roster']
    order = {r['genetic_id']:int(r['idx']) for r in roster}
    with np.load(files['matrix']) as z:
        require(list(z['genetic_id'])==[r['genetic_id'] for r in roster], 'Historical matrix order')
        packed = z['packed_mat'][[order[k] for k in ids[325:]]]
        ch,bp,tv,freq = (z[k] for k in ('chrom','bp37','is_tv','af_eur'))
    for item,x in zip(t['map'][:3], (ch,bp,tv), strict=True):
        require(sha256(x.tobytes()).hexdigest()==item['sha256'],item['source'])
    raw = np.empty((len(packed),packed.shape[1]*4),np.uint8)
    for j in range(4):
        raw[:,j::4] = (packed >> (6-2*j)) & 3
    raw = raw[:,:len(ch)]
    del packed
    bases = snp_bases(files['snp'],ch,bp,tv)
    quality = audit_people(t,files,ids,raw,tv,freq,bases)
    keys = ch.astype('i8')*10**9 + bp
    require((np.diff(keys)>0).all(), 'Unique historical keys')
    # Rebuild all markers including those removed from the original search.
    # The historical dosage counts allele one, the imputation dosage counts ALT.
    names = [line.split()[1] for line in files['fam'].read_text().splitlines()]
    rows = np.array([int(r['row']) for r in t['people']])
    require(len(set(names[i] for i in rows))==325, 'Behar sample order')
    with files['tsv'].open() as fp:
        fine = {r['orig_id']:r['fine_pop'] for r in csv.DictReader(fp,delimiter='\t')}
    require(all(fine[names[i]]==p['fine'] for i,p in zip(rows,t['people'])), 'Panel labels')
    loci = {}
    with files['bim'].open() as fp:
        for i,line in enumerate(fp):
            c,_,_,p,a,b = line.split()
            k = int(c)*10**9+int(p)
            loci[k] = (i,a+b) if k not in loci else None
    matched = []
    for j,k in enumerate(keys):
        pair = loci.get(k)
        if pair:
            flip = orientation(pair[1], bases[j])
            if flip>=0:
                matched.append((j,pair[0],flip))
    common,ix,flips = np.array(matched).T
    require(len(common)==155282 and flips.sum()==112334, 'Strand alignment')
    bed = np.memmap(files['bed'],dtype='u1',mode='r')
    require(list(bed[:3])==[108,27,1], 'Behar PLINK layout')
    g = bed[3:].reshape(-1, (len(names)+3)//4)[ix]
    codes = (g[:,rows//4] >> ((rows%4)*2).astype('u1')) & 3
    current = np.array([2,3,1,0],dtype='u1')[codes.T]
    reverse = flips.astype(bool)
    current[:,reverse] = FLIP[current[:,reverse]]
    with np.load(files['discovery']) as z:
        search = z['chrom'].astype('i8')*10**9 + z['bp']
    disc = np.isin(keys[common],search)
    require(disc.sum()==57385, 'Discovery intersection')
    with np.load(files['observed']) as z:
        require(np.array_equal(keys[common[~disc]],z['chrom'].astype('i8')*10**9 + z['bp'])
                and np.array_equal(current[:,~disc],z['modern'])
                and np.array_equal(tv[common[~disc]],z['tv']), 'Direct marker replay')
    f = np.where(current<3,current*.5,0.).sum(0)/np.maximum(1,(current<3).sum(0))
    valid = np.isfinite(freq[common]) & (freq[common]>=0) & (freq[common]<=1)
    corr = np.corrcoef(freq[common][valid],f[valid])[0,1]
    print('Frequency alignment',corr,flush=True)
    require(corr>.9, 'Reference allele orientation')
    imp = np.full((31,len(ch)),3,np.uint8)
    for c in range(1,23):
        with h5py.File(files['ch'+str(c)]) as h:
            who = h['samples'][:].astype('U').tolist()
            idx = [who.index(k) for k in ids[325:356]]
            pos = h['variants/POS'][:]
            ref = h['variants/REF'][:].astype('U').reshape(-1)
            alt = h['variants/ALT'][:].astype('U').reshape(-1)
            require((np.diff(pos)>0).all() and len(pos)==len(alt)==len(ref), f'Imputed {c}')
            _, target, source = np.intersect1d(keys, c*10**9+pos.astype('i8'), return_indices=True,
                                              assume_unique=True)
            orient = np.array([orientation(alt[i]+ref[i],bases[j]) for i,j in zip(source,target)])
            select = orient>=0
            source,target,orient = source[select],target[select],orient[select]
            post = h['calldata/GP'][:][source][:,idx]
            calls = post.argmax(2).astype('u1')
            calls[orient==1] = 2-calls[orient==1]
            calls[~(post.max(2)>=.90)] = 3
            imp[:,target] = calls.T
    alignment = []
    for i,k in enumerate(ids[325:356]):
        keep = ((imp[i]==0)|(imp[i]==2)) & (raw[i]<3)
        rate = (imp[i,keep]==raw[i,keep]).mean()
        require(rate>.90 and keep.sum()>200, f'Observed vs imputed {k} {rate}')
        alignment.append(dict(id=k, homozygotes=keep.sum(), agreement=round(rate,6),
                              frequency_r=round(corr,6), shared=len(common), discovery=disc.sum(),
                              check=(~disc).sum(), check_tv=tv[common[~disc]].sum()))
    save('alignment',alignment)
    keep = ~(((ch==6)&(bp>=25000000)&(bp<=35000000))|((ch==8)&(bp>=7000000)&(bp<=13000000)))
    return dict(keys=keys, raw=raw, imp=imp, tv=tv, freq=freq, mask=keep, modern=current,
                common=common, disc=disc, f=f, quality=quality)


if __name__ == '__main__':
    import study
    import sys
    from pathlib import Path
    t, files = study.inputs(Path(sys.argv[1]))
    starts, ids, prior = study.design(t)
    d = genotypes(t, files, ids)
    print('Aligned', len(d['quality']), 'ancient profiles')
