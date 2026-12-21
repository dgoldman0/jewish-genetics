"""Extract only named branches ancestral to the three archive assignments."""
from html.parser import HTMLParser
import re
from stage import OUT,WORK,YSHA,read,save,check,digest

TIPS = ('R-FGC14608','R-Y19847','R-Y35893')


class Extract(HTMLParser):
    def __init__(self):
        super().__init__()
        self.stack = []
        self.paths = {}

    def handle_starttag(self,tag,attrs):
        if tag=='li':
            self.stack.append(dict(attrs).get('id','').removeprefix('l'))
        if tag=='a' and self.stack and self.stack[-1] in TIPS:
            k = self.stack[-1]
            if dict(attrs).get('href')=='/tree/'+k+'/':
                check(k not in self.paths,'duplicate')
                self.paths[k] = tuple(self.stack)

    def handle_endtag(self,tag):
        if tag=='li':
            self.stack.pop()


def extract():
    p = WORK/'ytree.html'
    check(digest(p)==YSHA,'tree source')
    html = p.read_text()
    check('YTree v14.08.00' in html,'tree version')
    parser = Extract()
    parser.feed(html)
    rows = {}
    for tip in TIPS:
        path = parser.paths[tip]
        check(path[0]=='R-Z2103' and path[-1]==tip and all(k.startswith('R-') for k in path),path)
        for i,k in enumerate(path):
            entry = dict(node=k,parent=path[i-1] if i else '',version='14.08.00')
            check(rows.setdefault(k,entry)==entry,k)
    return list(rows.values())


if __name__=='__main__':
    p = OUT/'tree.tsv'
    result = extract()
    if not p.exists():
        save(p,result)
    check(read(p)==result,'tree')
    print(len(result),digest(p))
