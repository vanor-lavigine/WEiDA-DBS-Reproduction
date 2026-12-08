import sys, unittest
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'src'))
from features import embed, orient


class Checks(unittest.TestCase):
    def test_boundaries(self):
        a=np.arange(10.)[:,None]
        a[4]=np.nan
        x,lengths,m=embed([a,a],1)
        np.testing.assert_array_equal(lengths,[2,3,2,3])
        np.testing.assert_array_equal(m[:5,1],[1,2,6,7,8])
        np.testing.assert_array_equal(x[:,1],m[:,1])
        self.assertEqual(embed([a],2)[2].tolist(),[[0,7]])

    def test_independent_flips(self):
        v=np.broadcast_to(np.array([[.8,.6],[.6,-.8]]),(5,2,2)).copy()
        w=v.copy()
        w[::2,:,0]*=-1
        w[1::2,:,1]*=-1
        np.testing.assert_allclose(orient(v,np.ones(5,bool),0),orient(w,np.ones(5,bool),0))

    def test_cos_rank(self):
        a=np.linspace(-2,2,78)
        c=np.cos(a[:,None]-a)
        self.assertLess(np.max(abs(np.linalg.eigvalsh(c)[:-2])),1e-12)
        np.testing.assert_allclose(c,np.outer(np.cos(a),np.cos(a))+np.outer(np.sin(a),np.sin(a)),atol=1e-14)
