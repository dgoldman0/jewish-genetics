"""Numerical controls independent of the pilot scores. Run on the compute host."""
import itertools
import unittest
import numpy as np
from score import log_ratio, simulate


class ReadModels(unittest.TestCase):
    def test_integral(self):
        # Enumerate diploid pairs explicitly, including uneven depths and monomorphic reads.
        for p in (.05, .37, .5, .84, .95):
            for n,k,m,l in [(1,0,1,0),(1,0,1,1),(4,1,3,2),(7,7,2,0),(0,0,2,1)]:
                like = np.zeros(2)
                for hap in itertools.product((0,1), repeat=4):
                    a,b,c,d = hap
                    prior = p**sum(hap)*(1-p)**(4-sum(hap))
                    x = .01+.49*(a+b)
                    for state, second in enumerate((c,a)):
                        y = .01+.49*(second+d)
                        like[state] += prior*x**k*(1-x)**(n-k)*y**l*(1-y)**(m-l)
                dep = np.array([[n],[m]])
                alt = np.array([[k],[l]])
                value, = log_ratio(dep,alt,np.array([p]))
                self.assertAlmostEqual(value, np.log(like[1]/like[0]), places=11)
                self.assertAlmostEqual(value, log_ratio(dep[::-1],alt[::-1],np.array([p]))[0])
                self.assertAlmostEqual(value, log_ratio(dep,dep-alt,np.array([1-p]))[0])

    def test_linked_chromosomes(self):
        rng = np.random.default_rng(14741)
        h = rng.integers(2,size=(1006,96))
        copies = np.repeat(h,2,axis=1)
        dep = np.ones((2,copies.shape[1]),'i4')
        p = copies.mean(0)
        null, one = simulate(copies,dep,p,123,512)
        self.assertTrue(np.median(null)<0<np.median(one))
        self.assertTrue(np.mean(one>np.quantile(null,.95))>.60)
        self.assertTrue(np.array_equal([null,one],simulate(copies,dep,p,123,512)))

    def test_order(self):
        # Independent read retrieval by site for both people and every filter.
        dat = np.random.default_rng(18).integers(0,9,(2,17,3,4))
        i = np.arange(17)
        idx = np.array([i%4, (i+1)%4])
        sample = np.stack([dat[:,i,:,x] for x in idx],axis=-1).transpose(1,0,2,3)
        manual = np.array([[[[dat[k,j,u,v] for v in idx[:,j]]
                             for u in range(3)] for j in i] for k in (0,1)])
        self.assertTrue(np.array_equal(sample,manual))


if __name__=='__main__':
    unittest.main()
