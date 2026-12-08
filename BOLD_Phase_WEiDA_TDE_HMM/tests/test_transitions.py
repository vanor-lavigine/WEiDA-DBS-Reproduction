import sys,unittest
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
from outcomes import metrics,normalize
import numpy as np
class TransitionChecks(unittest.TestCase):
    def test_gaps_empty_rows_and_visits(self):
        p=np.array([0,1,-1,0,0,1,0]);valid=p>=0;k=3
        g=np.zeros((7,k));g[valid]=np.eye(k)[p[valid]]
        xi=np.zeros((7,k,k))
        for i in np.flatnonzero(valid[:-1]&valid[1:]):xi[i,p[i],p[i+1]]=1
        states,soft,hard=metrics(p,g,xi,valid)
        np.testing.assert_array_equal(soft,hard)
        np.testing.assert_array_equal(hard,[[1,2,0],[1,0,0],[0,0,0]])
        self.assertTrue(np.isnan(normalize(hard)[2]).all())
        self.assertAlmostEqual(states[0][3],2.1)
        self.assertTrue(np.isnan(states[1][3]))
