"""Independently count the primary comparison from the saved family record."""
from math import isclose
from fractions import Fraction
import numpy as np
from sources import BP, TARGET, PEERS, require


def recount(d,tables,dest):
    product=np.load(dest/"A_11.npy",allow_pickle=False)
    locus={int(bp):i for i,bp in enumerate(d["bp"])}
    totals=[]
    for mode in ("imputed","direct"):
        for subset in ("all","tv"):
            matches=[0,0]
            backed=[0,0]
            qualified=0
            expected=Fraction()
            conflicts=[0,0]
            for s in product:
                if s["bp37"]<BP[0] or s["bp37"]>BP[1] or (subset=="tv" and not s["tv"]):
                    continue
                if s["state"]<2:
                    continue
                j=locus[int(s["bp37"])]
                def allele(who):
                    if mode=="direct":
                        v=int(d["obs"][who][j])
                    elif d["prob"][who][j]>=.99:
                        v=int(d["dose"][who][j])
                    else:
                        return None
                    return {0:0,2:1}.get(v)
                y=allele(TARGET)
                if y is None:
                    continue
                qualified+=1
                for side,key in enumerate(("mother","father")):
                    conflicts[side]+=int(y!=s[key])
                if s["mother"]==s["father"]:
                    continue
                side=int(y!=s["mother"])
                matches[side]+=1
                refs=[a for p in PEERS if (a:=allele(p)) is not None]
                if len(refs)>=2:
                    backed[side]+=1
                    expected+=Fraction(refs.count(int(s["mother"])),len(refs))
            row,=[r for r in tables["direction"] if r["gp"]==.99 and r["span"]=="whole"
                  and r["sites"]==subset and r["mode"]==mode]
            values=[qualified,*conflicts,*matches,*backed]
            fields="comparable opposite_maternal opposite_paternal raw_maternal raw_paternal maternal paternal"
            require(values==[int(row[k]) for k in fields.split()] and
                    isclose(float(expected),float(row["expected_maternal"]),abs_tol=1e-8),
                    ("marker recount",mode,subset))
            totals.append(dict(mode=mode,sites=subset,**dict(zip(fields.split(),values)),
                               expected_numerator=expected.numerator,expected_denominator=expected.denominator))
    tables["recount"].extend(totals)
