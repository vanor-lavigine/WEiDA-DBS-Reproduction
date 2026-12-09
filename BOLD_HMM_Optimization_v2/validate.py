from common import *
from clinical import adjust
from scipy.stats import rankdata
from fit import task
from concurrent.futures import ProcessPoolExecutor
import warnings

def valid(f):return bool(f["converged"]) and min(f["fo"])>=.01 and np.isfinite(f["cov"]).all()
def folds(m,k):
    records=[]
    for fold in range(5):
        for seed in range(260801,260806):
            args=(m,k,seed,fold);p=fitfile(*args)
            if not p.exists():task(args)
            with np.load(p) as f:
                if valid(f):break
        else:raise ValueError(f"No eligible fold fit {args}")
        records.append((seed,p))
    return records
def scores(y,decision):
    # Inputs may contain any number of repeated samples, with one y per score.
    positive=y.astype(bool);negative=~positive
    npos=positive.sum(-1);nneg=negative.sum(-1)
    if not np.all(npos*nneg>0):raise ValueError("Empty class in resample")
    rank=rankdata(decision,axis=-1)
    auc=((rank*positive).sum(-1)-npos*(npos+1)/2)/(npos*nneg)
    ba=.5*(((decision>=0)*positive).sum(-1)/npos+((decision<0)*negative).sum(-1)/nneg)
    return auc,ba
def main():
    fsets=splits();subject=IDX.subject.to_numpy();condition=IDX.condition.to_numpy()
    rows=[];allfold=[];outpred=[]
    for m in MODELS:
        for k in range(3,7):
            reps=folds(m,k)
            for fold,(seed,p) in enumerate(reps):
                with np.load(p) as f:
                    allfold.append(dict(model=m,k=k,fold=fold,seed=seed,ll=float(f["test_ll"]),n=int(f["test_n"]),ll_per_frame=float(f["test_ll"]/f["test_n"]),min_train_fo=f["fo"].min(),converged=bool(f["converged"])))
            for c1,c0 in [("ON","OFF"),("OFF","HC")]:
                use=np.flatnonzero(np.isin(condition,[c1,c0]));y=(condition[use]==c1).astype(int);sub=subject[use]
                ss=np.unique(sub);rng=np.random.default_rng(20261209)
                perm=np.tile(y,(1000,1))
                folds_id=np.array([next(i for i in range(5) if s in fsets[i]) for s in sub])
                if c1=="ON":
                    for s in ss:
                        ix=np.flatnonzero(sub==s)
                        perm[1:,ix]^=rng.integers(2,size=(999,1))
                else:
                    for i in range(5):
                        ix=np.flatnonzero(folds_id==i)
                        perm[1:,ix]=y[ix][np.argsort(rng.random((999,len(ix))),axis=1)]
                decision=np.empty_like(perm,dtype=float)
                for fold,(_,p) in enumerate(reps):
                    keep=folds_id!=fold;test=~keep
                    assert not set(sub[test])&set(sub[keep])
                    X=np.load(p)["metrics"][use]
                    with warnings.catch_warnings():
                        warnings.simplefilter("ignore",RuntimeWarning)
                        med=np.nanmedian(X[keep],axis=0)
                    X=np.where(np.isfinite(X),X,np.nan_to_num(med));mu=X[keep].mean(0);sd=X[keep].std(0);X=(X-mu)/np.where(sd>1e-10,sd,1)
                    # Fixed ridge penalty and inverse-frequency targets. No hyperparameter search.
                    tr=X[keep];te=X[test]
                    smoother=te@np.linalg.solve(tr.T@tr+len(tr)*np.eye(tr.shape[1]),tr.T)
                    yy=perm[:,keep];q=yy.mean(1,keepdims=True)
                    target=np.where(yy==1,.5/q,-.5/(1-q))
                    decision[:,test]=target@smoother.T
                auc,ba=scores(perm,decision)
                if c1=="ON":
                    ids=np.stack([np.flatnonzero(sub==s) for s in ss])
                    pick=ids[rng.integers(len(ids),size=(2999,len(ids)))].reshape(2999,-1)
                else:
                    ix=[np.flatnonzero(y==j) for j in [0,1]]
                    pick=np.concatenate([rng.choice(z,(2999,len(z))) for z in ix],axis=1)
                au,bal=scores(y[pick],decision[0,pick]);alo,ahi=np.quantile(au,[.025,.975]);blo,bhi=np.quantile(bal,[.025,.975])
                rows.append(dict(model=m,k=k,contrast=c1+"-"+c0,n_subjects=len(ss),auc=auc[0],auc_lo=alo,auc_hi=ahi,p_auc=(1+sum(auc[1:]>=auc[0]-1e-12))/1000,balanced_accuracy=ba[0],ba_lo=blo,ba_hi=bhi,p_ba=(1+sum(ba[1:]>=ba[0]-1e-12))/1000))
                outpred.extend(dict(model=m,k=k,contrast=c1+"-"+c0,scan=IDX.scan_id.iloc[j],fold=fid,score=sc) for j,fid,sc in zip(use,folds_id,decision[0]))
    df=pd.DataFrame(rows);df["q_auc"]=adjust(df.p_auc);df["q_ba"]=adjust(df.p_ba)
    df.to_csv(OUT/"Generalization.csv",index=False);pd.DataFrame(allfold).to_csv(OUT/"Holdout_likelihood.csv",index=False)
    pd.DataFrame(outpred).to_csv(PR/"out_of_fold_predictions.csv",index=False)
if __name__=="__main__":main()
