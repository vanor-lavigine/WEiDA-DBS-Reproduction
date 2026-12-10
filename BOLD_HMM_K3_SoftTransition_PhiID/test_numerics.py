"""Independent path enumeration and reference integration against the CUDA estimator."""
import itertools
import unittest
import numpy as np
from scipy.special import logsumexp
from scipy.stats import multivariate_normal
from common import CFG, HIST, PRIVATE, OUT
import vb
from information import (components, prepare, integrate, invert, nodes, observations,
                         hard_weights, historical_lattice, summarize, discrete, batch)
from transition import weights
from test_math import Math as LegacyMath


class SoftMath(unittest.TestCase):
    def setUp(self):
        rng = np.random.default_rng(90210)
        self.z = rng.normal(size=(1,110,4))
        self.z[:,:,2:] += self.z[:,:,:2]*0.6
        self.prob = rng.dirichlet(np.ones(9),110)
        w,self.r = weights(np.log(self.prob))
        self.pi = w/len(self.prob)

    def test_xi_enumeration(self):
        x = np.random.default_rng(14).normal(size=(7,2))
        lengths = np.array([4,1,2])
        m,_,_ = vb.train(x,lengths,3,260812,8,.0001)
        _,g,_,_,v,xi = vb.infer(m,x,lengths,detail=True)
        emission = vb.emission(m,x)
        start,trans = np.log(m.startprob_subnorm_),np.log(m.transmat_subnorm_)
        pos = 0
        for n in lengths:
            seq = np.array(list(itertools.product(range(3),repeat=n)))
            logp = start[seq[:,0]]+emission[pos+np.arange(n),seq].sum(1)
            logp += trans[seq[:,:-1],seq[:,1:]].sum(1)
            prob = np.exp(logp-logsumexp(logp))
            np.testing.assert_array_equal(seq[logp.argmax()],v[pos:pos+n])
            for t in range(n):
                np.testing.assert_allclose(np.bincount(seq[:,t],prob,minlength=3),g[pos+t],atol=1e-12)
                if t+1<n:
                    pair = np.bincount(seq[:,t]*3+seq[:,t+1],prob,minlength=9)
                    np.testing.assert_allclose(pair,xi[pos+t].ravel(),atol=1e-12)
            assert not xi[pos+n-1].any()
            pos += n

    def test_one_hot_direct_groups(self):
        labels = np.r_[np.arange(7),np.zeros(103,dtype=int)]
        r,pi = hard_weights({"hard_edge":labels})
        active,mu,cov,_,_ = components(self.z,r,pi,.1)
        direct = [self.z[0,labels==k] for k in active]
        centers = np.array([a.mean(0) for a in direct])
        scatter = np.array([(a-m).T@(a-m)/len(a) for a,m in zip(direct,centers)])
        pool = np.einsum("n,nij->ij",pi[active],scatter)
        expected = .9*scatter+.1*pool+1e-6*np.diag(self.z[0].var(axis=0))
        np.testing.assert_allclose(mu[0],centers,atol=1e-13)
        np.testing.assert_allclose(cov[0],expected,atol=1e-13)
        with np.errstate(divide="ignore"):
            w,post = weights(np.log(np.eye(9)[labels]))
        np.testing.assert_allclose(w/len(labels),pi)
        small = batch(self.z,post,pi,.1,True)
        regular = batch(self.z,r,pi,.1,True)
        np.testing.assert_allclose(small["value"],regular["value"],atol=1e-12)
        assert np.isnan(small["min_eig"][:,7:]).all()

    def test_cpu_density_and_marginals(self):
        # Independently evaluate each marginal from the 4-D Gaussian cells in scipy.
        keys,mu,cov,_,_ = components(self.z,self.r,self.pi,.1)
        model = prepare(mu,cov,self.pi)
        n = 1024
        gpu = integrate(model,keys,self.pi,n)[0,0]
        answer = np.zeros((3,3))
        for k in keys:
            draw = mu[0,k]+nodes(n)[0,k]@np.linalg.cholesky(cov[0,k]).T
            cache = {}
            def expectation(dims,source,target):
                use = [l for l in keys if (not source or l//3==k//3) and (not target or l%3==k%3)]
                if not dims:
                    return np.log(self.pi[use].sum())
                if dims not in cache:
                    mat = np.array([multivariate_normal.logpdf(draw[:,dims],mu[0,l,list(dims)],
                                    cov[0,l][np.ix_(dims,dims)])+np.log(self.pi[l]) for l in keys])
                    exact = np.log(self.pi[k])-multivariate_normal.entropy(cov=cov[0,k][np.ix_(dims,dims)])
                    cache[dims] = (mat,exact)
                mat,exact = cache[dims]
                return np.mean(logsumexp(mat[use],axis=0)-mat[k])+exact
            for i,(dx,s) in enumerate([((0,1),False),((),True),((0,1),True)]):
                for j,(dy,t) in enumerate([((2,3),False),((),True),((2,3),True)]):
                    answer[i,j] += self.pi[k]*(expectation(dx+dy,s,t)-expectation(dx,s,False)-expectation(dy,False,t))
        np.testing.assert_allclose(answer,gpu,atol=1e-11,rtol=0)
        np.testing.assert_allclose(gpu[1,1],discrete(self.pi)[-1],atol=1e-12)

    def test_permutations_and_signed_inversion(self):
        data = {"x":self.z[0,:,:2],"y":self.z[0,:,2:]}
        a = observations(data,[(0,1)])
        b = observations(data,[(1,0)])
        np.testing.assert_array_equal(a,b)
        keys,means,covs,_,_ = components(a,self.r,self.pi,.1)
        base = integrate(prepare(means,covs,self.pi),keys,self.pi,4096)
        transposed = np.array([2,0,1])
        ordering = (transposed[:,None]*3+transposed[None,:]).ravel()
        reordered = self.pi[ordering]
        k,m,c,_,_ = components(b,self.r[:,ordering],reordered,.1)
        other = integrate(prepare(m,c,reordered),k,reordered,4096,streams=ordering)
        np.testing.assert_allclose(base,other,atol=1e-11)
        v,se,error,ratio,loss,ok = summarize(base)
        assert ok.all() and (loss<=1).all() and error.max()<1e-12
        np.testing.assert_allclose(v[0,9:].reshape(4,4),historical_lattice(v[0,:9].reshape(3,3))[0],atol=1e-12)
        np.testing.assert_allclose(invert(other)[0],invert(base)[0],atol=1e-12)
        assert (v[0,9:]<0).any()

    def test_constant_state_limit(self):
        pi = np.zeros(9)
        pi[4] = 1.
        r = np.tile(pi,(110,1))/110
        a,mu,cov,_,_ = components(self.z,r,pi,.1)
        v = integrate(prepare(mu,cov,pi[a]),a,pi,1024)
        s = cov[0,0]
        truth = .5*(np.linalg.slogdet(s[:2,:2])[1]+np.linalg.slogdet(s[2:,2:])[1]-np.linalg.slogdet(s)[1])
        expected = np.zeros((4,4))
        expected[1,1] = truth
        np.testing.assert_allclose(invert(v)[0][0,0],expected,atol=1e-12)
        assert np.max(np.abs(v[0,0]-v[0,1]))<1e-13

    def test_degenerate_and_underflow_diagnostics(self):
        with self.assertRaisesRegex(ValueError,"constant_column"):
            components(self.z*0,self.r,self.pi,.1)
        logs = np.log(self.prob)
        logs[:,0] = -1300
        with self.assertRaisesRegex(FloatingPointError,"underflow"):
            weights(logs)


if __name__ == "__main__":
    unittest.main(verbosity=2)
