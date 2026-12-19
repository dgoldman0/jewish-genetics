"""Count direct observations inside an interval and outside a same-pair union."""
import numpy as np

from inputs import FIELDS, VOTES, pair, require


def decode_counts(count):
    n,d,t,v=(int(x) for x in count)
    return (n,t,d/2,v/2)


class Counter:
    def __init__(self, chrom, bp, tv, partition, calls):
        self.calls=calls
        self.partition=partition
        self.tv=tv
        self.coords=chrom.astype("i8")*1_000_000_000+bp
        require(np.all(self.coords[1:]>=self.coords[:-1]), "Public map order")
        self.totals={}

    def indices(self,r):
        base=int(r["chrom"])*1_000_000_000
        start,end=self.coords.searchsorted([base+int(r["start_bp"]),base+int(r["end_bp"])+1])
        return np.arange(start,end)

    def count(self,a,b,index):
        x,y=self.calls[a][index],self.calls[b][index]
        use=(x<3)&(y<3)
        twice=1-(x.astype("i2")-1)*(y.astype("i2")-1)
        parts,tv=self.partition[index],self.tv[index]
        rows=[]
        for k in (1,2):
            mask=use&(parts==k)
            sub=mask&tv
            rows.append((mask.sum(),twice[mask].sum(),sub.sum(),twice[sub].sum()))
        return np.array(rows,dtype="i8")

    def measure(self,a,b,spans,selected=None):
        """All spans set the outside. Only selected references need inside counts."""
        if not spans:
            return
        key=pair(a,b)
        if key not in self.totals:
            self.totals[key]=self.count(a,b,slice(None))
        indices=[self.indices(r) for r in spans]
        union=np.unique(np.concatenate(indices))
        outside=self.totals[key]-self.count(a,b,union)
        for r,index in zip(spans,indices,strict=True):
            if selected is not None and r["ref"] not in selected:
                continue
            inside=self.count(a,b,index)
            yield r,{role:dict(zip(FIELDS,decode_counts(inside[j])+decode_counts(outside[j]),strict=True))
                     for j,role in enumerate(VOTES)}
