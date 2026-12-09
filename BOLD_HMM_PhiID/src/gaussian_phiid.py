from common import *
from gaussian_information import principal_entropies
from itertools import combinations
from scipy.special import ndtr

# Rows are r,x,y,s. Joint is the top node; singletons each include r.
M=np.array([[1,0,0,0],[-1,1,0,0],[-1,0,1,0],[1,-1,-1,1]])
def decompose(cov):
    """All principal log determinants; entropy constants cancel in every MI."""
    H=principal_entropies(cov)
    part=np.empty((len(cov),4,4))
    for i,p in enumerate([1,2,3],1):
        for j,q in enumerate([4,8,12],1):
            part[:,i,j]=H[p]+H[q]-H[p|q]
    part[:,0,1:]=part[:,1:3,1:].min(1)
    part[:,:,0]=part[:,:,1:3].min(2)
    atom=(M@part@M.T).reshape(-1,16)
    return np.column_stack([atom,atom[:,0],atom[:,5]+atom[:,10],atom[:,15],atom[:,6]+atom[:,9],part[:,3,3]])
def observations(x,t,i,j):
    return np.stack((x[t-1][:,i],x[t-1][:,j],x[t][:,i],x[t][:,j]),axis=-1).transpose(1,0,2)
def evaluate(x,t,i=I,j=J,diag=True):
    v=observations(x,t,i,j);v-=v.mean(1,keepdims=True)
    n=len(t);cov=v.transpose(0,2,1)@v/(n-1)
    e=np.linalg.eigvalsh(cov)
    cond=e[:,-1]/np.maximum(e[:,0],np.finfo(float).tiny)
    ok=(e[:,0]>0)&(cond<CFG["condition_limit"])
    values=np.full((len(i),len(NAMES)),np.nan)
    values[ok]=decompose(cov[ok])
    err=np.abs(values[:,:16].sum(1)-values[:,-1])
    if np.any(err[ok]>1e-9) or not np.isfinite(values[ok]).all():raise ValueError("PhiID decomposition failed")
    if not diag:return values
    p=np.full(len(i),np.nan)
    if ok.any():
        d2=((v[ok]@np.linalg.inv(cov[ok]))*v[ok]).sum(2)*n/(n-1)
        p[ok]=2*ndtr(-abs((np.mean(d2**2,axis=1)-24)/np.sqrt(192/n)))
    adj=np.diff(t)==1
    ac=np.full((len(i),4),np.nan)
    if sum(adj)>2:
        a=v[:,:-1][:,adj];b=v[:,1:][:,adj]
        a-=a.mean(1,keepdims=True);b-=b.mean(1,keepdims=True)
        ac=(a*b).sum(1)/np.sqrt((a*a).sum(1)*(b*b).sum(1))
    ess=n*(1-ac**2)/(1+ac**2)
    return dict(values=values,cov=cov,eigen_min=e[:,0],eigen_max=e[:,-1],condition=cond,flag=np.where(e[:,0]<=0,1,np.where(ok,0,2)),mardia_kurtosis_p=p,lag1=ac,variance_ess_ar1=ess,reconstruction_error=err)
def validate():
    sys.path.insert(0,str(ROOT/"reference"))
    from phyid.calculate import calc_PhiID
    from phyid.utils import PhiID_atoms_abbr
    assert AT==PhiID_atoms_abbr
    rng=np.random.default_rng(17); worst=0.
    for n in [43,100,210]:
        x=rng.normal(size=(n,2));x[1:,1]+=.7*x[:-1,0]
        ref=calc_PhiID(x[:,0],x[:,1],1)[0]
        res=evaluate(x,np.arange(1,n),[0],[1])["values"][0]
        expected=np.array([ref[a].mean() for a in AT])
        np.testing.assert_allclose(res[:16],expected,atol=1e-10)
        rev=evaluate(x,np.arange(1,n),[1],[0],False)[0]
        np.testing.assert_allclose(res[SWAP],rev,atol=1e-10)
        worst=max(worst,max(abs(res[:16]-expected)))
    log(3,dict(reference=CFG["reference"],max_atom_error=worst))
if __name__=="__main__":validate()
