from common import *
from concurrent.futures import ProcessPoolExecutor
from itertools import product
from scipy.special import logsumexp
from hmmlearn import _hmmc

def scan_metrics(clock,g,path,xi):
    rows=[];k=g.shape[1]
    for s in np.unique(clock[:,0]):
        take=clock[:,0]==s;t=clock[take,1];v=path[take]
        ends=np.r_[0,np.flatnonzero((np.diff(t)!=1)|(np.diff(v)!=0))+1,len(t)]
        dwell=[np.mean(np.diff(ends)[v[ends[:-1]]==i])*2.1 if np.any(v==i) else np.nan for i in range(k)]
        cnt=xi[take].sum(0); assert abs(cnt.sum()-sum(np.diff(t)==1))<1e-6
        prob=np.divide(cnt,cnt.sum(1)[:,None],out=np.full_like(cnt,np.nan),where=cnt.sum(1)[:,None]>0)
        rows.append(np.r_[g[take].mean(0),dwell,prob.ravel()])
    return np.stack(rows)
def task(args):
    m,k,seed,fold=args;p=fitfile(*args)
    if p.exists():return
    a=load(m);x,c,lengths=a["standardized"],a["clock"],a["lengths"]
    raw=a["raw"];mu,sd=a["mean"],a["sd"];test=np.zeros(len(x),bool)
    if fold>=0:
        test=IDX.subject.isin(splits()[fold]).to_numpy()[c[:,0]]
        mu=raw[~test].mean(0);sd=raw[~test].std(0)
        x=(raw-mu)/sd
    segtest=test[np.r_[0,np.cumsum(lengths)[:-1]]]
    assert np.array_equal(np.repeat(segtest,lengths),test)
    archive=MODELS[m]/"private"/f"fit_{seed}.npz"
    if fold==-1 and k==4 and archive.exists():
        f=np.load(archive);record=pd.read_csv(MODELS[m]/"results/Initializations.csv").set_index("seed").loc[seed]
        g,path,xi=f["gamma"],f["path"],f["xi"]
        ll=record.loglik;hist=f["history"];conv=bool(record.converged)
        mean,cov=f["mean"],f["cov"];start,trans=f["start"],f["transition"]
    else:
        train=x[~test];l=lengths[~segtest]
        model,hist,conv=vb.train(train,l,k,seed,150,.0001)
        _,g,_,_,path,xi=vb.infer(model,x,lengths,True)
        ll=vb.loglik(model,train,l)
        mean,cov=model.means_posterior_,model._covars_
        start,trans=model.startprob_,model.transmat_
    metrics=scan_metrics(c,g,path,xi)
    extra={} if fold<0 else dict(test_ll=vb.loglik(model,x[test],lengths[segtest]),test_n=test.sum())
    save(p,mean=mean,cov=cov,start=start,trans=trans,rawmean=mu+mean*sd,fo=g[~test].mean(0),history=hist,converged=conv,ll=ll,metrics=metrics,path=path.astype(np.uint8),**extra)
    print(m,k,seed,fold,len(hist),conv,flush=True)
def main():
    assert (OUT/"Audit.csv").exists()
    jobs=[(m,k,s,-1) for s in range(260801,260821) for k in [3,4,5,6] for m in MODELS]
    jobs +=[(m,k,260801,f) for f in range(5) for k in [3,4,5,6] for m in MODELS]
    with ProcessPoolExecutor(6) as pool:
        for _ in pool.map(task,jobs):pass
if __name__=="__main__":main()
