"""Direct evidence from original public alignments at the previously selected sites."""
from bisect import bisect_left
from collections import Counter,defaultdict
import sys
import numpy as np
import h5py
import pysam
from download import transfer
from stage import WORK,OUT,S,G,W,check,read,save,digest
from interval import bounds
from prepare import PUB


def sites(prep):
    # Use one allele change per physical coordinate. Combine synonyms only.
    variants = defaultdict(set)
    paths = {r['node'] for r in read(OUT/'tree.tsv')}
    with (WORK/'new_positions.txt').open() as f:
        for line in f:
            _,name,branch,x,change,a,d = line.rstrip().split('\t')
            if 2649521<=int(x)<=59034049:
                variants[int(x)].add((branch,a,d,change))
    result = {'Y':{},'5':{}}
    for bp,changes in sorted(variants.items()):
        if len(changes)!=1:
            continue
        (branch,a,d,change), = changes
        if branch in paths and {a,d}<=set('ACGT') and a!=d and change==a+'->'+d:
            result['Y'][bp] = (branch,a,d,0)
    a,b,_,_ = bounds()['overlap']
    with np.load(prep/'family.npz',allow_pickle=False) as z:
        ix = [z['ids'].tolist().index(p) for p in (S,W,G)]
        dose = z['dose'][ix]
        min_gp = z['prob'][ix].min(axis=0)
        include = (z['bp']>=a)&(z['bp']<=b)&z['keep']&(min_gp>=.99)&(np.abs(dose[0]-dose[2])==2)
        bp = z['bp'][include]
        high = min_gp[include]>=.999
        first = dose[0,include]//2
    check(len(bp)==26 and high.sum()==17,'selected positions')
    info, = [r for r in read(OUT/'inputs.tsv') if r['key']=='h5_5']
    f = PUB/info['source']
    check(digest(f)==info['sha256'],'HDF5 digest')
    with h5py.File(f) as h:
        i = np.searchsorted(h['variants/POS'][:],bp)
        check(np.array_equal(h['variants/POS'][:][i],bp),'chromosome 5 coordinates')
        alleles = np.column_stack([h['variants/'+k][:][i] for k in ('REF','ALT')])
    for pos,label,who,strict in zip(bp,alleles,first,high,strict=True):
        result['5'][int(pos)] = ('opposed',label[who].decode(),label[1-who].decode(),int(strict))
    return result


def extract(path,person,points):
    rows = []
    with pysam.AlignmentFile(path,'rb') as bam:
        check(bam.get_reference_length('5')==180915260 and bam.get_reference_length('Y')==59373566,
              'GRCh37 contigs')
        samples = {r['SM'].split('.')[0] for r in bam.header.to_dict().get('RG',[]) if 'SM' in r}
        check(not samples or samples=={person.split('.')[0]},('read group',samples))
        for chrom,by_pos in points.items():
            offsets = sorted(k-1 for k in by_pos)
            calls = defaultdict(lambda:defaultdict(set))
            for record in bam.fetch(chrom,offsets[0],offsets[-1]+1):
                if record.flag & 0xF04 or record.mapping_quality<30 or record.mapping_quality==255:
                    continue
                i = bisect_left(offsets,record.reference_start)
                if i==len(offsets) or record.reference_end is None or offsets[i]>=record.reference_end:
                    continue
                seq,qs = record.query_sequence,record.query_qualities
                if not seq or qs is None:
                    continue
                key = (record.get_tag('RG') if record.has_tag('RG') else '',record.query_name)
                for q,pos in record.get_aligned_pairs(matches_only=True):
                    if pos+1 in by_pos and 3<=q<len(seq)-3 and qs[q]>=30 and seq[q] in 'ACGT':
                        calls[pos+1][key].add(seq[q])
            for bp,(branch,a,b,strict) in by_pos.items():
                bases = Counter(next(iter(s)) for s in calls[bp].values() if len(s)==1)
                n = sum(bases.values())
                others = n-bases[a]-bases[b]
                rows.append(dict(id=person,chrom=chrom,bp=bp,branch=branch,first=a,second=b,strict=strict,
                                 tv=int(''.join(sorted((a,b))) not in ('AG','CT')),templates=n,
                                 first_count=bases[a],second_count=bases[b],other=others,
                                 discordant_templates=sum(len(s)>1 for s in calls[bp].values())))
    return rows


def main(person,prep,dest):
    check(person in (S,G),'registered pair')
    dest.mkdir()
    path,meta = transfer(person)
    entries = [r for r in read(OUT/'inputs.tsv') if r['key']=='bam_'+person]
    if entries:
        check(len(entries)==1 and entries[0]['sha256']==meta['sha256'],'published replay digest')
    check(path==WORK/(person.split('.')[0]+'.bam'),'single owned path')
    index = path.with_suffix('.bam.bai')
    if not index.exists():
        pysam.index(str(path))
    points = sites(prep)
    rows = extract(path,person,points)
    check(rows==extract(path,person,points),'independent re-extraction')
    for chrom in ['Y','5']:
        data = [r for r in rows if r['chrom']==chrom]
        print(person,chrom,len(data),sum(r['templates']>0 for r in data))
    save(dest/(person+'_reads.tsv'),rows)
    save(dest/(person+'_file.tsv'),[dict(**meta,sites_sha256=digest(dest/(person+'_reads.tsv')))])
    check(digest(path)==meta['sha256'] and not (path.with_name(path.name+'.part.aria2')).exists(),'verified')
    # Remove only this completed public alignment and its generated index after the verified replay.
    index.unlink()
    path.unlink()


if __name__=='__main__':
    main(sys.argv[1],WORK/sys.argv[2],WORK/sys.argv[3])
