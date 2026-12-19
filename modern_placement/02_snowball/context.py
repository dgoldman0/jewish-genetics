"""Keep subsequent archive comparisons and maternal summaries outside the search."""
from collections import defaultdict
from study import OUT, ROOT, modern, digest, read, require, save


def context():
    manifest = read(OUT/'context_inputs.tsv')
    extra = {}
    for r in manifest:
        path = ROOT/r['source']
        require(digest(path)==r['sha256'] and path.stat().st_size==int(r['size_bytes']),path)
        extra[r['key']] = read(path)
    return extra


def maternal(t, ids, extra):
    roster = {r['genetic_id']:r['mt_haplo'] for r in t['roster']}
    a = {r['roq_id']:r['mtdna_haplogroup'] for r in extra['graves']
         if r['sequenced_clean']=='True' and r['grave_fs'].isdigit()}
    require(len(a)==10 and all(roster[k]==v for k,v in a.items()),'Tàrrega graves')
    b = {k:roster[k] for k in ids[325:356] if not k.startswith('ROQ')}
    require(len(b)==24 and all(v not in ('..','') for v in b.values()),'Erfurt labels')
    rows = []
    for r in extra['maternal']:
        for burial, entries in [('Tàrrega',a),('Erfurt',b)]:
            branch = r['branch']
            exact = [k for k,v in entries.items() if v==branch]
            sub = [k for k,v in entries.items() if v.startswith(branch) and v!=branch]
            rows.append(dict(community=r['community'],branch=branch,n=r['n'],carriers=r['carriers'],
                             burial=burial,examined=len(entries),exact=len(exact),
                             exact_ids=','.join(exact) or 'NA',longer_labels=','.join(sub) or 'NA'))
    save('maternal',rows)


def archive(t, extra):
    """Find older calls from a starting member to the candidate at this locus."""
    rows = defaultdict(list)
    def key(s):
        return modern(s) if s.isdigit() else s
    def add(row, a, b, desc):
        lo = int(row.get('start_bp',row.get('start')))
        hi = int(row.get('end_bp',row.get('end')))
        for u,v in ((a,b),(b,a)):
            rows[key(u),key(v),int(row['chrom'])].append((lo,hi,desc))
    for name in ('exchange','east','italy','quartet_segments','diaspora'):
        for r in t.get(name,extra.get(name)):
            status = {'True':'pass','False':'failed'}.get(r.get('passes'),'listed')
            add(r, r.get('left',r.get('i')),r.get('right',r.get('j')),name+'_'+status)
    calls = {r['call']:r for r in extra['calls']}
    for r in extra['ancient'] + extra['candidates']:
        if 'roster' in r and (r['array']!='Behar' or int(r['roster'])<0):
            continue
        q = calls[r['call']]
        for k in ('italian','ashkenazi'):
            add(q,q[k],r.get('roster',r.get('id')),'carrier_'+r['scope'])
    def annotations(start, target):
        return ','.join(sorted({desc for k in start.members for lo,hi,desc in
                                rows[k,target,start.chrom] if hi>=start.left and lo<=start.right})) or 'NA'
    return annotations

def old_comparisons(rows, extra):
    """Keep earlier direct observations and their study's selection criteria."""
    history = []
    for r in rows:
        if r['arm']!='modern' or r['series']!='medieval':
            continue
        for c in extra['calls']:
            if (r['members']!=modern(c['italian'])+','+modern(c['ashkenazi'])
                    or (r['chrom'],r['start_bp'],r['end_bp'])!=tuple(int(c[k]) for k in ('chrom','start','end'))):
                continue
            match = dict(call=c['call'],scope='full')
            a, = [v for v in extra['ancient_search'] if match.items()<=v.items()]
            b, = [v for v in extra['medieval'] if match.items()<=v.items() and v['id']==r['target']]
            history.append(dict(seed=r['seed'],target=r['target'],cm=c['cm'],**b,
                                old_recovered=a['detected'],old_trials=a['n'],old_calibrated=a['calibrated']))
    save('previous_checks',history)
