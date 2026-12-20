"""Count chromosome 3 reads, check sample identity and retain sparse public counts."""
import ctypes as ct
import argparse
import hashlib
import subprocess
from tempfile import TemporaryDirectory
from pathlib import Path
import numpy as np
import pysam
from archive import HERE, WORK, OUT, rows, require, save

LEN = 198022430
BASES = 'ACGT'


def sha(path):
    with path.open('rb') as fp:
        return hashlib.file_digest(fp, 'sha256').hexdigest()


def valid(path, expected):
    require(sha(path) == expected, path.name)
    return path


def count(path, panel):
    ct.CDLL(pysam.libchtslib.__file__, mode=ct.RTLD_GLOBAL)
    with TemporaryDirectory(dir=WORK) as tmp:
        so = Path(tmp)/'count.so'
        subprocess.run(['g++','-Wall','-Wextra','-O3','-std=c++17','-shared','-fPIC',
                        '-I'+pysam.get_include()[1], str(HERE/'counter.cpp'),'-o',str(so)], check=True)
        fun = ct.CDLL(str(so)).count3
        fun.argtypes = [ct.c_char_p, ct.c_int, ct.c_int,
                        *(np.ctypeslib.ndpointer(t,flags='C_CONTIGUOUS')
                          for t in (np.uint8, np.uint16, np.uint64))]
        fun.restype = ct.c_int
        mat = np.zeros((LEN,3,4),'u2')
        totals = np.zeros(7,'u8')
        rc = fun(bytes(path),2,LEN,panel,mat,totals)
        require(rc==0, ('count3', rc))
    return mat, totals


def recount(bam, start, panel, mat):
    stop = start+250000
    manual = np.zeros_like(mat[start:stop])
    for read in bam.fetch('3', start, stop):
        if read.flag & (4|256|512|1024|2048) or not 30 <= read.mapping_quality < 255:
            continue
        if read.query_qualities is None:
            continue
        bare = not panel[read.reference_start:read.reference_end].any()
        seq, qual = read.query_sequence, read.query_qualities
        for j, pos in read.get_aligned_pairs(matches_only=True):
            if not start <= pos < stop or seq[j] not in BASES or not 30 <= qual[j] < 255:
                continue
            gap = min(j, len(seq)-1-j)
            if gap >= 5:
                k = BASES.index(seq[j])
                manual[pos-start,0,k] += 1
                manual[pos-start,1,k] += int(read.mapping_quality >= 35 and gap >= 8)
                manual[pos-start,2,k] += int(bare)
    require(manual.sum()>0 and np.array_equal(manual,mat[start:stop]), ('Recount',start))


def identity(path, m, mat):
    valid(path,'419a668a8aa15879454541b8c6f4c6951aee1b0e36b679f166a63116fac06bf7')
    with np.load(path) as z:
        ids, packed = z['genetic_id'].astype(str).tolist(), z['packed_mat']
    ix = m['take']
    eligible = (m['chrom'][ix]==3) & ((m['cm'][ix]<57)|(m['cm'][ix]>=73))
    off = np.flatnonzero(eligible)
    loc = ix[off]
    gt = {}
    for name in ('QED-7.SG','QED-2.SG','QED-4.SG','QED-12.SG'):
        p = packed[ids.index(name)]
        gt[name] = (p[off//4] >> (6-2*(off%4)).astype('u1')) & 3
        require(not (gt[name]==1).any(), name)
    depth = mat[m['bp'][loc]-1,0,:]
    common = np.logical_and.reduce([g!=3 for g in gt.values()])
    results = []
    for label, mask in [('all', np.ones(len(loc),bool)),('common',common),('common_tv',common & m['tv'][loc])]:
        for name,g in gt.items():
            alt = np.where(g==2, m['first'][loc], m['second'][loc])
            j = np.searchsorted(np.frombuffer(b'ACGT',dtype='u1'),alt)
            use = mask & (g!=3)
            n = int(depth[use].sum())
            match = int(depth[np.arange(len(loc)),j][use].sum())
            require(n>0, (label,name))
            results.append(dict(subset=label, id=name, observations=n, matches=match,
                                agreement=round(match/n,8)))
    save(OUT/'identity.tsv', results)
    require(results[4]['agreement'] > max(r['agreement'] for r in results[5:8]), results[4:8])


def extract(name, old, wide):
    qed = name == 'QED-7'
    path = WORK/('align.bam' if qed else 'I14741.AG.TW.bam')
    if not qed:
        for r in rows(OUT/'I14741_verified.tsv'):
            valid(WORK/Path(r['url']).name, r['sha256'])
    with np.load(valid(old/'map.npz','e686b86dbc25d98085f5db10b14ca08a4c272c2fa5901966a044e731d54da6af')) as z:
        m = dict(z)
    ix = np.flatnonzero(m['chrom']==3)
    panel = np.zeros(LEN,'u1')
    panel[m['bp'][ix]-1] = 1
    with pysam.AlignmentFile(str(path),'rb') as bam:
        h = bam.header.to_dict()
        require(h['HD']['SO']=='coordinate' and bam.references[2]=='3' and bam.lengths[2]==LEN
                and bam.lengths[0]==249250621 and bam.lengths[18]==59128983, 'Build')
        sm = 'QED-7' if qed else 'I14741_v56.0'
        expected = {'NT1254809F'} if qed else {f'S14741.Y1.E{i}.L1' for i in range(1,5)}
        require({g['SM'] for g in h['RG']}=={sm} and {g['LB'] for g in h['RG']}==expected, 'Libraries')
        mat, totals = count(path, panel)
        require(totals[0]==bam.get_index_statistics()[2].mapped, 'Mapped reads')
        for start in (40000000,53000000,190000000):
            recount(bam, start, panel, mat)
    if qed:
        identity(wide/'panel.npz',m,mat)
    else:
        original = np.load(valid(old/'I14741.npy','1c034fab32d5ed4177d04c82e4d93266ab1c91f25e8cb3fa17996b72449991aa'))
        for j,k in enumerate(('first','second')):
            actual = mat[m['bp'][ix]-1,0,np.searchsorted(np.frombuffer(b'ACGT',dtype='u1'),m[k][ix])]
            require(np.array_equal(actual,original[ix,0,j]), ('Erfurt prior counts',k))
    pos = np.flatnonzero(mat[:,0].any(axis=1)).astype('i4')
    data = mat[pos]
    require(np.array_equal(data.sum((0,2)),totals[4:]),'Read totals')
    file = WORK/(name+'.npz')
    np.savez_compressed(file, bp=pos+1, reads=data)
    with np.load(file) as z:
        require(np.array_equal(z['bp'],pos+1) and np.array_equal(z['reads'],data),'Saved reads')
    audit = dict(id=name, mapped=totals[0], passed=totals[1], bases=totals[4],
                 strict_bases=totals[5], separate_bases=totals[6], positions=len(pos),
                 panel_sites=len(ix), bam_bytes=path.stat().st_size, bam_sha256=sha(path),
                 counts_bytes=file.stat().st_size, counts_sha256=sha(file))
    save(OUT/(name+'_counts.tsv'),[audit])
    print(audit, flush=True)


if __name__=='__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('person',choices=('QED-7','I14741'))
    ap.add_argument('prior', type=Path)
    ap.add_argument('wide', type=Path)
    args = ap.parse_args()
    extract(args.person,args.prior,args.wide)
