import unittest,sys
from pathlib import Path
root=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(root/'.deps'),str(root/'src')]
from vb import *
class VBChecks(unittest.TestCase):
    def test_matches_library_and_adjacent_marginals(self):
        x=np.random.default_rng(2).normal(size=(42,3)); lens=[14,1,27]
        m,h,_=train(x,lens,3,7,6,0)
        np.testing.assert_allclose(emission(m,x),m._compute_subnorm_log_likelihood(x),atol=1e-10)
        obj,g,s,t,path,xi=infer(m,x,lens,True)
        lib,ref=m._do_estep(x,lens)
        np.testing.assert_allclose(obj,ref)
        for name,val in stats(x,g,s,t).items(): np.testing.assert_allclose(val,lib[name],atol=1e-8)
        np.testing.assert_array_equal(xi[[13,14,41]],0)
        ix=np.r_[0:13,15:41]
        np.testing.assert_allclose(xi[ix].sum(2),g[ix],atol=1e-8)
        np.testing.assert_allclose(xi[ix].sum(1),g[ix+1],atol=1e-8)
        self.assertAlmostEqual(loglik(m,x,lens),m.score(x,lens),places=8)
