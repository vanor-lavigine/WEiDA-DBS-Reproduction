"""Full Normal-Wishart VB. hmmlearn 0.3.3 updates, ELBO and log-domain Markov recursions."""
import numpy as np
from scipy.special import digamma, logsumexp
from scipy.linalg import solve_triangular
from hmmlearn import _hmmc
from hmmlearn.vhmm import VariationalGaussianHMM


def emission(model,x,variational=True):
    n,d=x.shape
    out=np.empty((n,model.n_components))
    for k in range(model.n_components):
        cov=model._covars_[k]
        chol=np.linalg.cholesky(cov)
        z=solve_triangular(chol,(x-model.means_posterior_[k]).T,lower=True,check_finite=False)
        nu=model.dof_posterior_[k]
        const=-np.log(chol.diagonal()).sum()
        if variational:
            const+=.5*(digamma((nu-np.arange(d))/2).sum()+d*np.log(2/nu)-d/model.beta_posterior_[k])
        else:
            const-=.5*d*np.log(2*np.pi)
        out[:,k]=const-.5*np.einsum('ij,ij->j',z,z)
    return out


def infer(model,x,lengths,detail=False):
    model._estep_begin()
    start,trans=model.startprob_subnorm_,model.transmat_subnorm_
    logb=emission(model,x)
    k=model.n_components
    gamma=np.zeros_like(logb); transitions=np.zeros((k,k)); starts=np.zeros(k)
    xi=np.zeros((len(x),k,k)) if detail else None
    path=np.full(len(x),-1) if detail else None
    lo=0; objective=0.
    for length in lengths:
        hi=lo+length
        b=np.ascontiguousarray(logb[lo:hi])
        prob,f=_hmmc.forward_log(start,trans,b)
        back=_hmmc.backward_log(start,trans,b)
        g=f+back; g=np.exp(g-logsumexp(g,axis=1,keepdims=True)); gamma[lo:hi]=g
        starts+=g[0]; objective+=prob
        if length>1:
            if detail:
                logjoint=f[:-1,:,None]+np.log(trans)[None]+(b[1:]+back[1:])[:,None,:]
                joint=np.exp(logjoint-logsumexp(logjoint,axis=(1,2),keepdims=True))
                xi[lo:hi-1]=joint; transitions+=joint.sum(0)
            else:
                transitions+=np.exp(_hmmc.compute_log_xi_sum(f,trans,back,b))
        if detail: path[lo:hi]=_hmmc.viterbi(start,trans,b)[1]
        lo=hi
    assert lo==len(x)
    return objective,gamma,starts,transitions,path,xi


def stats(x,g,start,trans):
    return {'start':start,'trans':trans,'post':g.sum(0),'obs':g.T@x,
            'obs*obs.T':np.array([x.T@(x*w[:,None]) for w in g.T])}


def train(x,lengths,k,seed,limit,tol,pooled=True):
    n,d=x.shape; rng=np.random.default_rng(seed)
    model=VariationalGaussianHMM(k,covariance_type='full',random_state=seed,implementation='log')
    model.n_features=d
    model.startprob_prior_=np.ones(k); model.transmat_prior_=np.ones((k,k))
    model.beta_prior_=np.ones(k); model.means_prior_=np.zeros((k,d))
    model.dof_prior_=np.full(k,d+2.)
    target=.975*np.cov(x,rowvar=False)+.025*np.eye(d) if pooled else np.eye(d)
    model.scale_prior_=np.tile((d+2.)*target,(k,1,1))
    # Balanced random projection bins initialize the variational factors only.
    order=np.argsort(x@rng.normal(size=d))
    labels=np.empty(n,int); labels[order]=np.arange(n)*k//n
    g=np.eye(k)[labels]; split=np.r_[0,np.cumsum(lengths)[:-1]]
    same=np.ones(n-1,bool);same[split[1:]-1]=False
    trans=g[:-1][same].T@g[1:][same]
    model._do_mstep(stats(x,g,g[split].sum(0),trans))
    model._check()
    history=[]; converged=False
    for it in range(limit):
        obj,g,s,t,_,_=infer(model,x,lengths)
        bound=float(model._compute_lower_bound(obj)-.5*n*d*np.log(2*np.pi))
        if not np.isfinite(bound): raise FloatingPointError('nonfinite evidence')
        history.append(bound)
        if it and bound-history[-2]<-1e-4: raise ArithmeticError('ELBO decreased')
        if it and bound-history[-2]<=tol*n:
            converged=True;break
        if it+1<limit: model._do_mstep(stats(x,g,s,t))
    return model,history,converged


def loglik(model,x,lengths):
    b=emission(model,x,False); lo=0; total=0.
    for length in lengths:
        total+=_hmmc.forward_log(model.startprob_,model.transmat_,b[lo:lo+length])[0]
        lo+=length
    return total
