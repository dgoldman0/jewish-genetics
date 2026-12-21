"""Standard-library audit of the compact Erfurt daughter study."""
from argparse import ArgumentParser
from collections import Counter
import csv
from hashlib import sha256
from io import StringIO
import subprocess

from stage import BASE, HERE, OUT, PLAN, REF, ROOT, MOM, GIRL, SON, TYPES, check, digest, read, stage
from rotations import contrasts
from counting import exact
from figure import draw

BUNDLE = '857feabc904c9dc9a192ab1f57dd62988f036a5dcb935fba502e890875850f9e'
PLANS = dict(DESIGN=PLAN,DIAGNOSTICS='77c4e0fa2ff0dc21da08ebb901e80cec76bd5239fe93041ef44cd80b4c79d1b2',
             CONTROL='74b5c7f1b24ac5697390031886ef22409db80f35b091bd7e379d65ef49c7f250',
             FAMILY='6e275c9ce9479bc97c70bccedb64ec974cde17a4761fffdba84ce5c54aaf50d7')


def table(name):
    return read(OUT/(name+'.tsv'))


def index(name,*fields):
    rows = table(name)
    db = {tuple(r[k] for k in fields):r for r in rows}
    check(len(rows)==len(db),name+' duplicates')
    return db


def cols(row,*keys):
    return tuple(int(row[k]) for k in keys)


def previous(path,expected):
    raw = subprocess.check_output(['git','-C',ROOT,'show',BASE+':modern_placement/'+path+'.tsv'])
    check(sha256(raw).hexdigest()==expected,path)
    return list(csv.DictReader(StringIO(raw.decode()),delimiter='\t'))


def sources():
    check(stage()==table('inputs'),'source ledger')
    old = previous('16_erfurt_search/outputs/alignment',
                   'fcde0821e0a8d90d8b71cc4197070ba29a5e533b7e1a7db19616608fee6b6b6c')
    check(sum(int(r['unmasked']) for r in old)==427569 and
          [r['resolved'] for r in old]==[r['resolved'] for r in table('alignment')],'boy')
    older = previous('16_erfurt_search/outputs/boundary_pairs',
                     '67296acf24244c9192f6a31c67c42bb5e50f518e879c2216e6573b0a377a0863')
    checks = index('family','query','source','partition','exclude_assigned')
    comparisons = [r for r in older if r['source']=='old_365']
    check(len(comparisons)==4,'prior checks')
    for r in comparisons:
        row = checks[r['against'],'old_365',r['partition'],'0']
        check(r['result']==row['result'] and all(float(r[k])==float(row[k]) for k in r
              if k.startswith(('in_','out_'))),'chromosome 5 direct checks')
    phase = previous('17_erfurt_phase/outputs/modern_phase',
                     '5313f99e50a9150e4799aa6bbe43cab2ff516957b19ee1a46216e9ed281e84d1')
    check([(r['span'],r['distinct']) for r in phase if r['person']=='B0014' and r['panel']=='all'
          and r['seed']=='17101' and r['grid']=='combined' and r['chrom']=='6']==
          [('full','37'),('left','29'),('right','8')],'array comparison')
    old = read(REF/'sister')
    totals = index('transmissions','gp','mask','markers','kind')
    for tag in ('all','tv'):
        sample = [r for r in old if r['span']=='chromosome' and r['sites']==tag]
        check(len(sample)==22,'original autosomes')
        for kind,k,n in [('repeat','distinct_seen','other_than_mother'),
                         ('different','equal_hom_seen','opposite')]:
            check(cols(totals['0.99','0',tag,kind],'eligible','assigned')==
                  tuple(sum(int(r[f]) for r in sample) for f in (k,n)),'sister counts')


def inheritance():
    people = table('people')
    check(len({r['master'] for r in people})==len(people)==18 and
          all(r['build']=='GRCh37' and r['release'].lower()=='pass' and r['exclude']=='none' and
              r['assay'] in ('1240k,Twist1.4M','1240k') and (r['id']==GIRL or
              (float(r['gp99'])>=.65 and r['id']==r['capture'])) for r in people),'sample checks')
    check([(r['id'],r['grave'],r['date'].split()[0]) for r in people[:3]]==
          [(SON,'50','1288-1389'),(MOM,'19','1297-1395'),(GIRL,'51','1282-1389')],'family')
    inputs = index('inputs','key')
    grid = table('alignment')
    check(len(inputs)==68 and [int(r['chrom']) for r in grid]==list(range(1,23)) and
          all(inputs['A_%02d.npy'%int(r['chrom']),]['sha256']==r['product_sha256'] for r in grid),
          'archived products')
    check(tuple(sum(int(r[k]) for r in grid) for k in ('archived','resolved','girl'))==
          (470134,432709,66831),'grid totals')
    rows = index('transmissions','gp','mask','markers','kind')
    check(len(rows)==24,'transmissions')
    for key,r in rows.items():
        e,m,a = cols(r,'eligible','matched_mother','assigned')
        seen,bad,ok = cols(r,'mother_seen','mother_conflict','mother_supported')
        check(e==m+a and seen==bad+ok and 0<=int(r['both_hom_supported'])<=ok<=a,'transmission counts')
        if r['markers']=='tv':
            check(a<=int(rows[key[0],key[1],'all',key[3]]['assigned']),'transversions')
    for tag,expected in [('all',(1182,772,629,1)),('tv',(188,126,123,0))]:
        check(tuple(int(rows['0.99','1',tag,k]['assigned']) for k in TYPES)==expected,tag)
    products = table('products')
    check(len(products)==24 and sum(int(r['rows']) for r in products if r['file'].startswith('daughter_'))
          ==1182+772+629,'usable files')
    return rows


def regional_checks(transmissions):
    blocks = table('blocks')
    summary = index('regions','gp','width','kind')
    for g in ('0.99','0.999'):
        for width in ('4','8'):
            selected = [r for r in blocks if r['gp']==g and r['width']==width]
            flags = [r for r in selected if int(r['train_different'])]
            replicated = [r for r in flags if int(r['other_tv'])]
            for result in contrasts(selected):
                row = summary[g,width,result['kind']]
                check(cols(row,'bins','flagged','replicated','chromosomes')==
                      (len(selected),len(flags),len(replicated),len({r['chrom'] for r in replicated})),
                      'bin totals')
                check(all(str(v)==row[k] for k,v in result.items()),'spatial control')
                check((result['flagged_hits']+result['other_hits'],result['flagged_n']+result['other_n'])==
                      cols(transmissions[g,'1','tv',result['kind']],'assigned','eligible'),'held out counts')
                check(result['least_omission']>0 and (g!='0.99' or result['tail']<=.025),'direction')
    raw = table('observed_blocks')
    check(sum(int(r['train_different'])+int(r['other_tv']) for r in raw)==331,'direct support')
    actual = [{k:str(v) for k,v in r.items()} for r in contrasts(raw)]
    check(actual==table('observed_regions'),'restricted comparison')


def direct(r):
    n,t,m,d,a,b,c,e = cols(r,'in_n','in_tv','in_diff','in_diff_tv','out_n','out_tv','out_diff','out_diff_tv')
    check(0<=d<=min(m,t)<=n and 0<=e<=min(c,b)<=a,'counts')
    if n<30 or t<6 or a<300 or b<60 or min(c,e)==0:
        return 'sparse'
    return 'pass' if m/n<.9*c/a-1e-12 and d/t<e/b-1e-12 else 'fail'


def search():
    for name in ('window_checks','family','fixed_checks'):
        check(all(r['result']==direct(r) for r in table(name)),name)
    tests = index('window_checks','query','rank','partition')
    check(len(tests)==2146,'window check count')
    draws = table('permutations')
    check([{k:r[k] for k in ('query','draw','maximum','compatible')} for r in draws]==table('draws'),'draws')
    for r in table('screen'):
        name = r['query']
        trials = [x for x in draws if x['query']==name]
        ranks = [x for x in table('ranked') if x['query']==name]
        check(len(trials)==199 and len(ranks)==int(r['compatible']) and r['best']==ranks[0]['score']
              and r['tail']==ranks[0]['tail'] and cols(r,'people','windows')==(15,813),'search')
        check([float(x['score']) for x in ranks]==sorted((float(x['score']) for x in ranks),reverse=True),'order')
        for i,x in enumerate(ranks,1):
            check(i==int(x['rank']) and min(cols(x,'left','right'))>0,'coverage')
            for part,key in [('check','first'),('audit','second')]:
                t = tests[name,str(i),part]
                check((t['result'],t['source'],t['id'])==(x[key],x['window'],x['id']),'direct checks')
            tail = (1+sum(float(t['maximum'])>=float(x['score']) for t in trials))/200
            qualifies = tail<=.05 and int(x['tv_n'])>0 and int(x['tv_opposite'])==0 and x['first']==x['second']=='pass'
            check(float(x['tail'])==tail and int(x['prioritize'])==int(qualifies)==0,'threshold')
        pairs = [x for x in table('pairings') if x['query']==name]
        check(len(pairs)==9**2+6**2 and sum(int(x['compatible']) for x in pairs if x['left']==x['right'])
              ==len(ranks),'pair counts')
        expected = exact(pairs,float(r['best']))
        stored = index('exact','query')[name,]
        check(all(stored[k]==str(v) for k,v in expected.items()),'exact tail')
        if name=='additional':
            check(all(t['kept']==t['tie'] and t['above']=='0' for t in trials) and
                  sum(int(t['tie']) for t in trials)==18 and expected['ties']*9==expected['total'],'ties')
            passing = [v['window'] for v in ranks if v['first']==v['second']=='pass']
            check(passing==['W0200'] and ranks[0]['id']==ranks[1]['id']=='I13867.AG','contacts')


def comparisons():
    prior = index('prior','source','id','span','markers','kind','method')
    check(len(prior)==192,'contact rows')
    for key,r in prior.items():
        check(sum(cols(r,'same','opposite','either'))==int(r['n'])<=int(r['assigned'])<=int(r['eligible']),
              'contact totals')
        if r['method']=='array':
            check(r['n']=='0','no array overlap')
        if key[0]=='six' and key[2]=='whole':
            for label in ('n','assigned','eligible','opposite'):
                check(int(r[label])==sum(int(prior[key[:2]+(side,)+key[3:]][label]) for side in ('left','right')),
                      'chromosome 6')
    lead = index('lead','span','strict','markers','kind')
    for key,r in lead.items():
        check(int(r['copy1_diff'])+int(r['copy2_diff'])==int(r['heterozygous'])+2*int(r['exclude']),'phase')
        if key[0] in ('W0006','W0007'):
            pieces = ['early','overlap'] if key[0]=='W0006' else ['overlap','late']
            for label in list(r)[4:]:
                check(int(r[label])==sum(int(lead[(p,*key[1:])][label]) for p in pieces),'flanks')
    check(cols(lead['W0007','0','all','different'],'assigned','direct_agree','imputed','copy1_diff','copy2_diff')
          ==(10,8,8,3,2),'second allele')
    for r in table('withheld'):
        n,x,a,b = cols(r,'inside','different','outside','outside_different')
        check(n==0 or abs(x/n-b/a-float(r['difference']))<1e-7,'withheld')
    for r in table('family_sites'):
        check(int(r['n'])==sum(cols(r,'same','either','opposite'))<=int(r['assigned']),'family totals')
        if r['source']=='old_365':
            a = prior[r['source'],'I13867.AG','whole',r['markers'],r['kind'],
                      'direct' if r['method']=='observed' else 'imputed']
            check(all(r[k]==a[k] for k in ('assigned','same','either','opposite')),'earlier interval')


if __name__=='__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--sources',action='store_true',help='rebuild the local Git input ledger')
    for name,expected in PLANS.items():
        check(digest(HERE/(name+'.md'))==expected,name)
    hashes = ''.join(f'{digest(p)}  outputs/{p.name}\n' for p in sorted(OUT.glob('*.tsv')))
    check(sha256(hashes.encode()).hexdigest()==BUNDLE,'tables')
    if parser.parse_args().sources:
        sources()
    regional_checks(inheritance())
    search()
    comparisons()
    check((HERE/'figures/paternal_differences.svg').read_text(encoding='utf8')==draw(),'figure')
    print('Verified the 22 autosomes, 2,583 paternal observations, withheld-marker tests, '
          '1,073 compatible windows, exact exchanges and follow-up comparisons.')
