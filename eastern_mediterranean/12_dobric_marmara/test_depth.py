"""Independent enumeration of the target read likelihood and basic control checks."""
from itertools import product
from math import log
import unittest
import numpy as np
from depth import ratio
from diagnostics import infer
from model import posterior
from differences import controls,rates,totals,compare


def probability(r,a,p,q):
    total = 0
    for x,y in product(range(2),repeat=2):
        f = (.01,.5,.99)[x+y]
        total += (q if x else 1-q)*(p if y else 1-p)*(1-f)**r*f**a
    return total


class TestDepth(unittest.TestCase):
    def test_diploid(self):
        r = np.array([[6,0,0,0],[0,0,0,6],[5,0,0,5],[3,3,3,0],[5,0,0,0],[0,8,0,0]],dtype="i8")
        np.testing.assert_array_equal(infer(r),[1,8,9,0,0,2])

    def test_read_score(self):
        for p,q,r,a in product((.05,.3,.95),(0.,.23,.5,1.),(0,2,8),(0,3,9)):
            expected = log(probability(r,a,p,q)/probability(r,a,p,p))
            self.assertAlmostEqual(ratio(r,a,p,q),expected,12)
            self.assertAlmostEqual(ratio(a,r,1-p,1-q),expected,12)

    def test_source_orientation(self):
        a,b = np.array([3,8]),np.array([5,1])
        self.assertAlmostEqual(posterior(a,b,.2)+posterior(b,a,.8),1.)
        self.assertAlmostEqual(posterior(np.zeros(2),np.zeros(2),.6),.6)

    def test_distances(self):
        x = np.array([[2,0,0,0],[0,2,0,0],[2,0,0,0]])
        y = np.array([[0,0,2,0],[2,0,0,0],[2,0,0,0]])
        z = rates(x,y,np.array([7,7,7]))
        a,b = compare(totals(z,slice(0,2)),totals(z,slice(2,3)),{})
        self.assertEqual(float(a["delta"]),1e6)
        self.assertEqual(float(b["delta"]),.5e6)
        for lo,hi in controls(52.75,54.25,(1,100)):
            self.assertTrue(hi<=38.5 or lo>=70)
            self.assertEqual(hi-lo,1.5)


if __name__=="__main__":
    unittest.main()
