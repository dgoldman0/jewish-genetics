"""Standard-library checks on the public ledgers and optional pinned source replay."""
import argparse
from collections import Counter
from hashlib import sha256
from math import isclose
from stage import (HERE,OUT,WORK,IDS,S,G,W,M,D,H,TRAIN,HOLD,PLAN,YCHECK,check,digest,stage)
from summarize import table,derived
from download import FILES

BUNDLE = 'e0e2d4903f6fb42a8b77ff605964551e4642761a5c2ebb8dac9322b23b277e76'
MAPS = ('all','tv')


def key(name,*fields):
    rows = table(name)
    d = {tuple(r[k] for k in fields):r for r in rows}
    check(len(rows)==len(d),name+' duplicates')
    return d


def strings(data):
    return [{k:'' if v is None else str(v) for k,v in r.items()} for r in data]


def close(a,b):
    return isclose(float(a),float(b),rel_tol=0,abs_tol=1e-6)


def identity(sources):
    hashes = ''.join(f'{digest(p)}  outputs/{p.name}\n' for p in sorted(OUT.glob('*.tsv')))
    check(sha256(hashes.encode()).hexdigest()==BUNDLE,'bundle')
    for file,h in [('DESIGN.md',PLAN),('Y_CHECK.md',YCHECK),
                   ('READ_CHECK.md','b6aa087e5a6d38b8624d01c326189b4b06bc4a4f57d4f9d5d540b5cc275d5504'),
                   ('HISTORIES.md','512299ab349c921226b9fbee0e86a6791dfd5da651c2fee70f135791cb62eee8')]:
        check(digest(HERE/file)==h,file)
    people = key('people','id')
    check(len(people)==33 and [people[p,]['grave'] for p in IDS]==['50','19','51','45','44'],'roles')
    check(all(people[p,]['assay']=='1240k' and people[p,]['exclude']=='none' and
              people[p,]['build']=='GRCh37' and people[p,]['release']=='Pass' for p in IDS),'quality')
    check(sum(r['panel']=='1' for r in people.values())==22 and
          sum(r['imputed']=='1' for r in people.values())==20,'denominators')
    check({p for (p,),r in people.items() if r['publication_Y']=='R1b1a1b1b'}=={S,G,H},'coarse label')
    check([people[p,]['terminal'] for p in (S,G,H)]==['R-FGC14608','R-Y19847','R-Y35893'],'tips')
    from figure import figure
    check((HERE/'overlap.svg').read_text()==figure(),'figure data')
    if sources:
        check(stage()==table('inputs'),'manifest')
        from families import catalogue
        from lineages import results
        from branches import extract
        if (WORK/'ytree.html').exists():
            check(extract()==table('tree'),'tree extraction')
        check(strings(catalogue())==table('histories'),'pedigree definitions')
        for name,r in results().items():
            check(strings(r)==table(name),name)
    summary = key('searches','source','test')
    check([summary[s,t]['matched_people'] for s,t in (('publication','boy_Y'),('terminal','boy_Y'),
           ('publication','boy_mt'),('publication','woman_mt'))]==['2','0','2','6'],'search')
    check(len(table('trios'))==210 and len(table('paths'))==1260 and
          {r['model'] for r in table('trios') if r['test']=='known' and r['status']=='open'}==
          {'branches_1_1','parent_siblings'},'trio templates')
    row, = [x for x in table('lineages') if x['source']=='mapped' and x['test']=='boy_Y' and x['b']==G]
    check(row['finding']=='unresolved' and row['shared']=='R-M12149','tree comparison')


def y_check():
    check(len(table('y_sites'))==9,'named Y positions')
    for r in table('range_audit'):
        check(int(r['start_byte'])==48+308254*int(r['row_index']) and
              int(r['end_byte'])-int(r['start_byte'])==308253 and
              int(r['autosomal_joint'])>=300000 and int(r['autosomal_conflicts'])==0 and
              sum(int(r[k]) for k in ('y_called','y_mixed','y_missing'))==int(r['y_sites'])==32670,'Y row')
    for r in table('y_branches'):
        sites = [q for q in table('y_sites') if q['branch']==r['branch'] and
                 (r['markers']=='all' or q['tv']=='1')]
        check(len(sites)==int(r['sites']) and all(sum(x[r['id']]==x[k] for x in sites)==int(r[k])
              for k in ('derived','ancestral')),'Y states')
    for p in (S,G):
        row, = table(p+'_file')
        check((row['run'],int(row['bytes']),row['md5'])==FILES[p] and len(row['sha256'])==64 and
              row['sites_sha256']==digest(OUT/(p+'_reads.tsv')),'ENA evidence')
        manifest, = [r for r in table('inputs') if r['key']=='bam_'+p]
        check(manifest['sha256']==row['sha256'] and manifest['size_bytes']==row['bytes'],'alignment digest')
        rows = key(p+'_reads','chrom','bp')
        check(Counter(k[0] for k in rows)=={'5':26,'Y':57},'sites')
        for r in rows.values():
            check(int(r['templates'])==sum(int(r[k]) for k in ('first_count','second_count','other')),
                  'read counts')


def overlap():
    spans = {r['region']:r for r in table('intervals')}
    x,y,z = (spans[k] for k in ('boy_woman','man_woman','overlap'))
    check(z['start_bp']==x['start_bp'] and z['end_bp']==y['end_bp'] and
          close(float(y['right_cm'])-float(x['left_cm']),z['cm']) and close(z['cm'],9.3531),'overlap')
    check(len(table('coverage'))==40 and all(int(r['gt_conflicts'])==0 for r in table('coverage')),'GT vs GP')
    phases = key('phase','region','gp','markers')
    pairs = key('pairs','region','gp','markers','a','b')
    copies = key('copy_checks','gp','markers','target')
    for r in copies.values():
        check(sum(int(r[k]) for k in ('direct_agrees_query','direct_other_allele','direct_missing'))==
              int(r['informative']),'direct allele total')
    check([copies['0.99','all',W][k] for k in ('direct_agrees_query','direct_other_allele')]==['11','5'],
          'grave 45 direct alleles')
    for k,r in phases.items():
        check(int(r['same_min'])==min(int(v) for t,v in r.items() if t.startswith('copy_')),'fixed strings')
        check(sum(int(pairs[k+ab]['common_opposed']) for ab in ((S,W),(S,G),(W,G)))>=int(r['opposed']),
              'opposing homozygotes')
        if k[0]=='overlap':
            c = copies[k[1:]+(W,)]
            check(pairs[k+(S,G)]['common_opposed']==r['opposed']==c['informative'] and
                  int(c['copy0'])+int(c['copy1'])==int(r['opposed']) and
                  all(int(pairs[k+ab]['opposed'])==0 for ab in ((S,W),(W,G))),'opposite copies')
    check(len(phases)==20 and len(pairs)==60 and len(table('direct'))==54 and len(table('votes'))==160,'counts')
    for r in table('direct'):
        n,t,m,d,u,v,a,b = [int(r[f'{prefix}_{k}']) for prefix in ('in','out') for k in ('n','tv','diff','diff_tv')]
        expected = 'sparse' if n<30 or t<6 or u<300 or v<60 or min(a,b)==0 else (
            'pass' if m/n<.9*a/u and d/t<b/v else 'fail')
        check(expected==r['result'],'direct gate')
    for p in (S,G):
        d = {(r['markers'],r['min_templates']):r for r in table('read_checks')
             if r['chrom']=='Y' and r['id']==p and r['subset']=='tip'}
        for limit in ('1','2'):
            a,t = d['all',limit],d['tv',limit]
            supported = int(a['matches'])>=2 and int(t['matches'])>=1 and int(a['contrary'])==0
            check(supported==(p==G and limit=='1'),'branch support')
    pair = key('paired_reads','chrom','min_templates','markers','strict')
    check(pair['Y','1','all','0']['path_differences']=='1' and
          pair['Y','1','tv','0']['path_differences']=='0','direct Y test')
    check(pair['5','1','all','0']['opposed_supported']=='4' and
          pair['5','2','tv','1']['opposed_supported']=='1','opposition support')
    for name,rows in derived().items():
        check(strings(rows)==table(name),name)


def joint():
    models = [x['model'] for x in table('histories')]
    check(len(set(models))==25 and all(int(r['states'])<=4096 for r in table('batches')),'batch limits')
    scores = key('chromosomes','markers','chrom')
    fits = key('fits','markers','scope')
    drops = key('omissions','markers','scope','omit')
    check(len(scores)==44 and len(drops)==88 and len(fits)==6,'five-person tables')
    for mode in MAPS:
        for tag,chrom in [('other14',TRAIN),('reserved8',HOLD),('all22',range(1,23))]:
            for omit in (None,*chrom):
                r = fits[mode,tag] if omit is None else drops[mode,tag,str(omit)]
                sums = {k:sum(float(scores[mode,str(c)][k]) for c in chrom if c!=omit) for k in models}
                high = max(sums.values())
                check(all(close(r[k],v) for k,v in sums.items()) and close(r['lead_log'],high),'sum')
                for field,margin in [('best',1e-5),('retained',2)]:
                    check(r[field].split(',')==[k for k,v in sums.items() if high-v<=margin],field)
                check('outside' in r['retained'].split(',') and r['outside_retained']=='1','outside')
    check(all(x['continuous']=='0' for x in table('assessment')),'no continuous copy')


if __name__=='__main__':
    p = argparse.ArgumentParser()
    p.add_argument('--sources',action='store_true')
    identity(p.parse_args().sources)
    y_check()
    overlap()
    joint()
    print('Verified the lineage searches, three array rows, two read checks, 54 direct tests, '
          '25 five-person histories and 88 omissions. No continuous three-person match.')
