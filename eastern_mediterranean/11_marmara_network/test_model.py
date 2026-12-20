"""Small independent checks on the conditional model and coverage rules."""
from itertools import product
from math import exp
import unittest
import numpy as np

from model import enough, observed, posterior, weights
from predictions import fixed


def mass(x,p):
    return p if x else 1-p


def emitted(x):
    return .99 if x else .01


def chance(dosage,q,p,single):
    out = 0
    for a,b in product(range(2),repeat=2):
        prior = mass(a,q)*mass(b,p)
        if single:
            out += prior*(mass(dosage,emitted(a))+mass(dosage,emitted(b)))/2
        else:
            for u,v in product(range(2),repeat=2):
                if u+v==dosage:
                    out += prior*mass(u,emitted(a))*mass(v,emitted(b))
    return out


class ConditionalModel(unittest.TestCase):
    def test_source(self):
        for p in (.05,.2,.5,.9,.95):
            for r,s in [((7,6),(0,0)),((0,7),(7,0)),((1,1),(1,2)),((3,2),(3,9)),((0,0),(0,0))]:
                terms = [0.,0.]
                for a,b,c in product(range(2),repeat=3):
                    v = mass(a,p)*mass(b,p)*mass(c,p)
                    for other,n,m in zip((b,c),r,s):
                        prob = (emitted(a)+emitted(other))/2
                        v *= (1-prob)**n*prob**m
                    terms[a] += v
                got = posterior(np.array(r),np.array(s),p)
                self.assertAlmostEqual(got,terms[1]/sum(terms),places=12)

    def test_target(self):
        for p,q,single in product((.05,.2,.5,.95),(0,.2,.75,1),(True,False)):
            w = weights(q,p,single)
            for i,val in enumerate(w):
                self.assertAlmostEqual(exp(val),chance(i,q,p,single)/chance(i,p,p,single),places=12)
            self.assertEqual(observed(np.array([3]),w)[0],0)

    def test_predictions(self):
        one,zero,het,other,low = [8,0,0],[0,8,0],[6,6,0],[8,0,1],[5,0,0]
        a = np.array([one,zero,het,one,het,other,low])
        b = np.array([het,het,one,zero,het,one,one])
        np.testing.assert_array_equal(fixed(a,b),[1,0,1,-1,-1,-1,-1])
        self.assertTrue(enough(40,10,8))
        for t in ((39,10,8),(40,9,8),(40,31,8),(40,10,7)):
            self.assertFalse(enough(*t))


if __name__=="__main__":
    unittest.main()
