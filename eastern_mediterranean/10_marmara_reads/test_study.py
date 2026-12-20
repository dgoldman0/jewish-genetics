"""Offline tests of the reuse of previous hashes, read pairs, depth bins and control decisions."""
import hashlib
from itertools import permutations, product
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

import numpy as np

from decisions import outcomes
from differences import rates, totals, compare, controls
import fetch


class StudyTests(unittest.TestCase):
    def test_reuse_hash(self):
        p = fetch.register()
        data = b"cached"
        with TemporaryDirectory() as d:
            folder = Path(d)
            with (patch.object(fetch,"WORK",folder), patch.object(p,"WORK",folder),
                  patch.object(fetch,"OUT",folder), patch.object(p.subprocess,"run") as proc):
                entries = []
                for name in ("I14820.bam","I14820.bam.bai"):
                    (folder/name).write_bytes(data)
                    entries.append(dict(url="https://ftp.sra.ebi.ac.uk/vol1/run/"+name,
                        size_bytes=len(data),md5=hashlib.md5(data).hexdigest(),
                        sha256=hashlib.sha256(data).hexdigest()))
                with patch.object(p,"rows",return_value=entries):
                    fetch.download("I14820")
                    entries[0]["sha256"] = "bad"
                    with self.assertRaises(ValueError):
                        fetch.download("I14820")
                proc.assert_not_called()

    def test_pairs(self):
        a = ["AA","CGT","TTTT","GA","AAGGCC","GTAAA","A"]
        b = ["AG","TTA","GGGG","CT","ATGCCT","TCGCA","C"]
        def counts(z):
            return np.array([[s.count(c) for c in "ACGT"] for s in z],dtype=np.uint16)
        def difference(pairs):
            pairs = list(pairs)
            return [sum(x!=y for x,y in pairs)/len(pairs),
                    sum((x in "AG")!=(y in "AG") for x,y in pairs)/len(pairs)]
        expected = [difference(product(x,y))+difference(permutations(x,2))+difference(permutations(y,2))
                    for x,y in zip(a[:-1],b[:-1])]
        cells,v = rates(counts(a),counts(b),np.arange(1,8))
        np.testing.assert_allclose(np.array(v).T[:-1],expected)
        self.assertEqual(cells[-1],0)
        self.assertEqual(v[0][-1],1)
        self.assertEqual(v[1][-1],1)

    def test_bins(self):
        lens = [1,2,3,5,6,9,10,14,15,30]
        a = np.array([[n,0,0,0] for n in lens])
        cells,_ = rates(a,a[::-1],np.array([1,10,11,30,31,60,61,150,10,10]))
        self.assertEqual(list(cells//24),[0,1,2,2,3,3,4,4,5,5])
        self.assertEqual(list(cells//4%6),list(cells[::-1]//24))
        self.assertEqual(list(cells%4),[0,0,1,1,2,2,3,3,0,0])

    def test_weighting(self):
        x = np.array([[2,0,0,0]]*7)
        y = x.copy()
        y[[0,5]] = [0,2,0,0]
        profile = rates(x,y,np.array([1,2,3,11,32,11,3]))
        target = totals(profile,slice(0,5))
        other = totals(profile,slice(5,7))
        for row in compare(target,other,{}):
            self.assertEqual((row["sites"],row["matched"],row["unmatched"]),(5,4,1))
            self.assertEqual(float(row["raw_between"]),2e5)
            self.assertEqual(float(row["expected_excess"]),2.5e5)
            self.assertEqual(float(row["delta"]),0)

    def test_controls(self):
        for a,b in ((49.,54.25),(51.25,54.25)):
            last = 0
            for s,t in controls(a,b,(0,118.4)):
                self.assertTrue(last<=s<t<=118.4 and (t<=38.5 or s>=70))
                self.assertEqual(t-s,b-a)
                self.assertEqual((s-a)%(b-a),0)
                last = t

    def test_gates(self):
        leads,omit = [],[]
        for name,n in (("first",7),("best",4)):
            for arm in ("primary","strict","far30","separate"):
                for kind in ("all","tv"):
                    v = dict(region=name,arm=arm,kind=kind,matched=45,delta=-3.)
                    leads.append(v)
                    omit.extend(v.copy() for j in range(n))
        def both():
            return [r["lead_passes"] for r in outcomes(leads,omit,leads)][::8]
        self.assertEqual(both(),[1,1])
        omit[7]["delta"] = 0
        self.assertEqual(both(),[0,1])
        leads[11]["delta"] = "NA"
        self.assertEqual(both(),[0,0])


if __name__=="__main__":
    unittest.main()
