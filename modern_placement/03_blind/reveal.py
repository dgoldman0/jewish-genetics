"""Attach the public study labels after verifying the pre-reveal lock."""
from collections import Counter
from pathlib import Path
import sys
from records import HERE, OUT, sources, read, table, digest, save, require

LOCK = '37ec74e186691ebd3239eedf194a24f49ed7f7f44b3e60e8c39498c2c8147f09'


def locked():
    require(digest(OUT/'locked.tsv')==LOCK,'Lock manifest')
    for r in table('locked'):
        p = HERE/r['file']
        require(p.stat().st_size==int(r['size']) and digest(p)==r['sha256'],p)


def labels(cache):
    locked()
    t,files = sources(cache)
    ids = [line.split()[1] for line in files['fam'].read_text().splitlines()]
    rows = read(files['tsv'])
    require(len(rows)==len(ids)==1774,'Source array')
    names = {r['orig_id']:r for r in rows}
    require(len(names)==len(set(ids))==1774 and set(names)==set(ids),'Public IDs')
    pilot = {int(r['row']):r for r in t['people']}
    require(all(names[ids[i]]['fine_pop']==r['fine'] for i,r in pilot.items()),'Original labels')
    out = []
    for i,k in enumerate(ids):
        if i not in pilot:
            r = names[k]
            out.append(dict(row=len(out),broad=r['broad_group'],population=r['fine_pop']))
    require(len(out)==1449,'Roster')
    save('labels',out)
    print('Release groups',Counter(x['broad'] for x in out))
    print('Detail groups',len({(x['broad'],x['population']) for x in out}))


if __name__=='__main__':
    labels(Path(sys.argv[1]))
