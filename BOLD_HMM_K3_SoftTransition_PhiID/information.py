"""Batched full-covariance mixture; all marginals belong to the same joint law."""
import ctypes
from functools import lru_cache
import numpy as np
from scipy.special import ndtri, xlogy
from scipy.stats import qmc

from common import CFG, PRIVATE
from estimate import FAMILY, ZETA, lattice as historical_lattice

MOBIUS = np.array([[1,0,0,0],[-1,1,0,0],[-1,0,1,0],[1,-1,-1,1]],float)
assert np.array_equal(MOBIUS @ ZETA,np.eye(4))
INTEGRATION = CFG["integration"]
PAIR_IDS = np.column_stack(np.triu_indices(78,1))


def components(z, r, pi, lam):
    """z has shape (pairs, time, 4). r contains unit-time-mass columns."""
    if z.ndim != 3 or z.shape[2]!=4 or z.shape[1]==0:
        raise ValueError("no_observations_or_bad_dimension")
    if not np.isfinite(z).all() or not np.isfinite(r).all() or not np.isfinite(pi).all():
        raise ValueError("nonfinite_input")
    active = np.flatnonzero(pi>0)
    if (pi<0).any() or (r<0).any() or abs(pi.sum()-1)>1e-8:
        raise ValueError("invalid_probabilities")
    np.testing.assert_allclose(r[:,active].sum(0),1,atol=1e-10,rtol=0)
    if (np.ptp(z,axis=1)==0).any():
        raise ValueError("constant_column")
    r = r[:,active]
    mu = np.einsum("nc,pnd->pcd", r,z,optimize=True)
    c = np.empty((len(z),len(active),4,4))
    for k in range(len(active)):
        centered = z - mu[:,k,None,:]
        c[:,k] = centered.transpose(0,2,1) @ (centered*r[None,:,k,None])
    pool = (c * pi[None,active,None,None]).sum(axis=1)
    target = np.var(z,axis=1,ddof=0)
    sigma = (1-lam)*c + lam*pool[:,None]
    diag = np.arange(4)
    sigma[:,:,diag,diag] += CFG["estimator"]["ridge_rel"]*target[:,None,:]
    sigma = (sigma+sigma.swapaxes(-1,-2))*.5
    if not np.isfinite(sigma).all() or not np.isfinite(mu).all():
        raise ValueError("nonfinite_parameters")
    eig = np.linalg.eigvalsh(sigma)
    if np.any(eig[:,:,0]<=0):
        raise ValueError("covariance_not_positive_definite")
    return active,mu,sigma,eig[:,:,0],eig[:,:,-1]/eig[:,:,0]


def prepare(mu,sigma,mass):
    """Pack mean, full Cholesky, and the three marginal inverse Cholesky factors."""
    n,k = mu.shape[:2]
    chol = np.linalg.cholesky(sigma)
    arrays = [mu,chol.reshape(n,k,16)]
    log_normal = []
    for sl in [slice(0,2),slice(2,4),slice(0,4)]:
        lower = np.linalg.cholesky(sigma[:,:,sl,sl])
        arrays.append(np.linalg.inv(lower).reshape(n,k,-1))
        half_log_det = np.log(np.diagonal(lower,axis1=-1,axis2=-2)).sum(-1)
        log_normal.append(np.log(mass)[None,:]-half_log_det-lower.shape[-1]*.5*np.log(2*np.pi))
    normal = np.stack(log_normal,-1)
    packed = np.ascontiguousarray(np.concatenate([*arrays,normal],-1))
    assert packed.shape==(n,k,47)
    return packed


@lru_cache(maxsize=4)
def nodes(n):
    result = []
    for seed in INTEGRATION["seeds"]:
        cells = []
        for key in range(9):
            child = int(np.random.SeedSequence([seed,key]).generate_state(1)[0])
            points = qmc.Sobol(4,scramble=True,seed=child).random_base2(int(np.log2(n)))
            cells.append(ndtri(np.clip(points,1e-15,1-1e-15)))
        result.append(cells)
    return np.array(result,dtype=np.float64)


@lru_cache(maxsize=1)
def library():
    lib = ctypes.CDLL(str(PRIVATE/"build/mixture.dll"))
    buf = np.ctypeslib.ndpointer(dtype=np.float64,flags="C_CONTIGUOUS")
    ids = np.ctypeslib.ndpointer(dtype=np.int32,flags="C_CONTIGUOUS")
    lib.evaluate.argtypes = [buf,buf,ids,ctypes.c_int,ctypes.c_int,ctypes.c_int,buf]
    lib.evaluate.restype = ctypes.c_char_p
    return lib


def corrections(packed,active,n,streams=None):
    """Residuals relative to own Gaussian for each stratum, scramble and subset."""
    streams = active if streams is None else streams
    samples = np.ascontiguousarray(nodes(n)[:,streams])
    ids = np.ascontiguousarray(active,dtype=np.int32)
    out = np.empty((len(packed),4,len(active),3,3))
    # Bound the duration of each launch on a shared display GPU.
    capacity = max(1,256*1024//n)
    for lo in range(0,len(out),capacity):
        part = packed[lo:lo+capacity]
        error = library().evaluate(part,samples,ids,len(part),len(ids),n,out[lo:lo+capacity])
        if error:
            raise RuntimeError("CUDA: "+error.decode())
    if not np.isfinite(out).all():
        raise ValueError("nonfinite_integral")
    return out


def discrete(pi):
    p = pi.reshape(3,3)
    joint = xlogy(p,p).sum()
    s = xlogy(p.sum(1),p.sum(1)).sum()
    t = xlogy(p.sum(0),p.sum(0)).sum()
    keep = p>0
    product = p.sum(1)[:,None]*p.sum(0)[None,:]
    exact = (p[keep]*(np.log(p[keep])-np.log(product[keep]))).sum()
    return s,t,joint,exact


def integrate(packed,active,pi,n,streams=None):
    mass = pi[active]
    # E_c log(pi_c f_c) is analytic. Only E_c log(sum pi_d f_d / pi_c f_c)
    # needs Sobol integration. The density ratio is evaluated by max-shifted log-sum-exp.
    self_log = packed[:,:,-3:] - np.array([1.,1.,2.])
    baseline = (self_log*mass[None,:,None]).sum(1)
    residual = corrections(packed,active,n,streams)
    mixture = baseline[:,None,:,None]+(residual*mass[None,None,:,None,None]).sum(2)
    x,xi,xj = np.moveaxis(mixture[:,:,0,:],-1,0)
    y,yi,yj = np.moveaxis(mixture[:,:,1,:],-1,0)
    xy,xyi,xyj = np.moveaxis(mixture[:,:,2,:],-1,0)
    xij,yij,xyij = [baseline[:,None,k] for k in range(3)]
    i,j,ij,exact = discrete(pi)
    mi = np.empty((len(packed),4,3,3))
    mi[:,:,0,0] = xy-x-y
    mi[:,:,0,1] = xj-x-j
    mi[:,:,0,2] = xyj-x-yj
    mi[:,:,1,0] = yi-i-y
    mi[:,:,1,1] = ij-i-j
    mi[:,:,1,2] = yij-i-yj
    mi[:,:,2,0] = xyi-xi-y
    mi[:,:,2,1] = xij-xi-j
    mi[:,:,2,2] = xyij-xi-yj
    np.testing.assert_allclose(mi[:,:,1,1],exact,atol=1e-11,rtol=0)
    return mi


def invert(mi):
    """Use historical antichains and the exact product-lattice Möbius inverse."""
    q = np.empty(mi.shape[:-2]+(4,4))
    for i,a in enumerate(FAMILY):
        for j,b in enumerate(FAMILY):
            q[...,i,j] = np.minimum.reduce([mi[...,u,v] for u in a for v in b])
    atoms = MOBIUS @ q @ MOBIUS.T
    nodes_error = np.max(np.abs(ZETA @ atoms @ ZETA.T - q),axis=(-2,-1))
    sum_error = np.abs(atoms.sum(axis=(-2,-1))-mi[...,2,2])
    error = np.maximum(nodes_error,sum_error)
    if not np.isfinite(error).all() or error.max()>CFG["validation"]["lattice_atol"]:
        raise ArithmeticError("lattice_reconstruction_failed")
    return atoms,error


def tolerance(value):
    return np.maximum(INTEGRATION["abs_tol"],INTEGRATION["rel_tol"]*np.abs(value))


def summarize(rep):
    # Invert mean MIs for the point estimator; independently invert each replicate for SE.
    mi = rep.mean(axis=1)
    atoms,error = invert(mi)
    individual,_ = invert(rep)
    all_runs = np.concatenate([rep.reshape(len(mi),4,9),individual.reshape(len(mi),4,16)],axis=2)
    se = all_runs.std(axis=1,ddof=1)/2
    estimate = np.column_stack((mi.reshape(-1,9),atoms.reshape(-1,16)))
    violations = [-mi.reshape(len(mi),-1)/tolerance(mi).reshape(len(mi),-1)]
    for axis in (1,2):
        part = np.take(mi,[0,1],axis=axis)
        full = np.take(mi,[2],axis=axis)
        bad = (part-full)/np.maximum(tolerance(part),tolerance(full))
        violations.append(bad.reshape(len(mi),-1))
    loss = np.maximum(0,np.concatenate(violations,1).max(1))
    ratio = (se/tolerance(estimate)).max(1)
    accepted = (ratio<=1)&(loss<=1)&np.isfinite(estimate).all(1)
    return estimate,se,error,ratio,loss,accepted


def batch(z,r,pi,lam,pilot=False):
    active,mu,cov,eig,cond = components(z,r,pi,lam)
    model = prepare(mu,cov,pi[active])
    m = len(z)
    out = {"value":np.full((m,25),np.nan),"se":np.full((m,25),np.nan),
           "n_points":np.zeros(m,int),"lattice_error":np.zeros(m),"mi_violation_ratio":np.zeros(m),
           "se_ratio":np.zeros(m),"computed_regularized":np.zeros(m,bool),
           "reason":np.full(m,"",dtype="U48"),"difference":np.full((m,25),np.nan),
           "min_eig":np.full((m,9),np.nan),"condition":np.full((m,9),np.nan)}
    out["min_eig"][:,active] = eig
    out["condition"][:,active] = cond
    if pilot:
        out["initial"] = np.full((m,25),np.nan)
        out["level4096"] = np.full((m,25),np.nan)
        out["initial_se"] = np.full((m,25),np.nan)
    pending = np.arange(m)
    for n in [*INTEGRATION["samples"],INTEGRATION["maximum_refinement"]]:
        if not len(pending):
            break
        runs = integrate(model[pending],active,pi,n)
        val,se,err,ratio,loss,ok = summarize(runs)
        if pilot and n==1024:
            out["initial"][pending] = val
            out["initial_se"][pending] = se
            ok[:] = False
        if pilot and n==4096:
            out["level4096"][pending] = val
        out["difference"][pending] = np.abs(val - out["value"][pending])
        for name,values in zip(("value","se","n_points","lattice_error","se_ratio","mi_violation_ratio",
                                 "computed_regularized"),(val,se,n,err,ratio,loss,ok)):
            out[name][pending] = values
        pending = pending[~ok]
    out["reason"][pending] = np.where(out["se_ratio"][pending]>1,"integration_se","MI_inclusion_or_sign")
    out["value"][pending] = np.nan
    return out


def observations(data,pairs):
    # Canonical order means a,b and b,a use the same Cholesky factor and random streams.
    pairs = np.sort(np.asarray(pairs,dtype=int),axis=1)
    assert (pairs[:,0]<pairs[:,1]).all()
    return np.ascontiguousarray(np.concatenate([data["x"][:,pairs],data["y"][:,pairs]],axis=-1).transpose(1,0,2))


def hard_weights(data):
    hard = np.eye(9)[data["hard_edge"]]
    w = hard.sum(0)
    r = np.divide(hard,w,out=np.zeros_like(hard),where=w>0)
    return r,w/len(hard)
