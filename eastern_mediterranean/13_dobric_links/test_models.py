"""Numerical checks on synthetic data. Run after preparing the frozen sources."""
import unittest
from itertools import product

import numpy as np
from evidence import draw, likelihood, posterior
from selection import batchscore
from model import observed, weights
from sharing import MODELS, joint, marginal


class Tests(unittest.TestCase):
    def test_raw(self):
        for n,x,p,q in product(range(3),range(3),(.1,.6),(.1,.2,.9)):
            def exact(freq):
                return sum((freq if i else 1-freq)*(p if j else 1-p)*
                           (.01+.49*(i+j))**x*(.99-.49*(i+j))**n
                           for i,j in product(range(2),repeat=2))
            self.assertAlmostEqual(likelihood(n,x,p,q),np.log(exact(q)/exact(p)))

    def test_triples(self):
        p = np.array([.1,.2,.5,.8])
        prior = np.stack([joint(p,v) for v in MODELS.values()],axis=-1)
        ref = np.array([[3,0,2,9],[4,4,0,3],[0,2,0,1]])
        alt = np.array([[1,1,3,0],[0,1,0,4],[2,1,5,4]])
        z = marginal(ref,alt,prior)
        for k,pair in enumerate(("ID","ZD","ZI")):
            q = posterior(np.delete(ref,k,axis=0),np.delete(alt,k,axis=0),p)
            direct = likelihood(ref[k],alt[k],p,q)
            np.testing.assert_allclose(z[:,0]-z[:,list(MODELS).index(pair)],direct,atol=1e-12)
        self.assertTrue(np.all(prior[:,2,0]==0))  # 00,00,11
        self.assertTrue(np.all(prior[:,2,1]>0))
        np.testing.assert_allclose(prior.sum(1),1,atol=1e-12)
        np.testing.assert_allclose(marginal(ref*0,alt*0,prior),0,atol=1e-12)

    def test_linked(self):
        rng = np.random.default_rng(99)
        h = np.repeat(np.arange(32)[:,None],7,axis=1)
        v = draw(rng,h,900,6)
        self.assertTrue((np.diff(np.sort(v[:,:,0]//2,axis=0),axis=0)>0).all())
        self.assertTrue((v==v[:,:,:1]).all())

    def test_masks(self):
        g = np.array([[0,1,3],[3,3,3]])
        q = np.array([[.33,.1,.3],[.1,.5,.4]])
        p = np.array([.2,.66,.8])
        for single in (True,False):
            z = batchscore(g,p,q,single)
            for i in range(2):
                np.testing.assert_allclose(z[i],observed(g,weights(q[i],p,single)).sum(1))
            self.assertTrue((z[:,1]==0).all())


if __name__=="__main__":
    unittest.main()
