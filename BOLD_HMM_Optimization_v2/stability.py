from common import *
from scipy.optimize import linear_sum_assignment
from sklearn.metrics import adjusted_rand_score,normalized_mutual_info_score
from scipy.linalg import cho_factor,cho_solve
from itertools import combinations

def norm(rows):
    v=rows-rows.mean(axis=-1,keepdims=True)
    return v/np.maximum(1e-30,np.linalg.norm(v,axis=-1,keepdims=True))
def dimensions(k,d):return (k-1)+k*(k-1)+k*d+k*d*(d+1)//2
def bc(mu,cov,a,b):
    c=(cov[a]+cov[b])/2;delta=mu[a]-mu[b]
    dist=delta@cho_solve(cho_factor(c),delta)/8+.5*np.linalg.slogdet(c)[1]-.25*(np.linalg.slogdet(cov[a])[1]+np.linalg.slogdet(cov[b])[1])
    return dist,np.exp(-dist)
def main():
    seeds=[];comparisons=[];selected=[];pairs=[];profiles=[];nets=[];summaries=[];edges=[]
    net=pd.read_csv(NET).pivot(index="roi",columns="category",values="fraction_of_parcel").reindex(ROI).fillna(0)
    for m in MODELS:
        a=load(m);n,d=a["standardized"].shape
        for k in range(3,7):
            reps=[];npar=dimensions(k,d)
            for s in range(260801,260821):
                with np.load(fitfile(m,k,s)) as f:
                    mean,cov,fo,path=f["mean"],f["cov"],f["fo"],f["path"]
                    cond=np.linalg.cond(cov)
                    ll=float(f["ll"]);it=len(f["history"]);conv=bool(f["converged"])
                    eig=np.linalg.eigvalsh(cov);good=conv and fo.min()>=.01 and eig.min()>0 and np.isfinite(cond).all()
                    rec=dict(model=m,k=k,seed=s,converged=conv,eligible=good,iterations=it,elbo=f["history"][-1],loglik=ll,parameters=npar,aic=2*npar-2*ll,bic=np.log(n)*npar-2*ll,min_fo=fo.min(),max_cond=max(cond),min_eigen=eig.min())
                    seeds.append(rec)
                    pooled=cov[:,*np.triu_indices(d,1)]
                    prof=norm(pooled)
                    residual=norm(pooled-np.average(pooled,axis=0,weights=fo))
                    reps.append((s,path,fo,norm(mean),prof,residual,f["metrics"][:,:k],rec))
            local=[]
            for (sa,xa,fa,ma,ca,ra,foa,_),(sb,xb,fb,mb,cb,rb,fob,_) in combinations(reps,2):
                count=np.bincount(xa.astype(int)*k+xb,minlength=k*k).reshape(k,k)
                i,j=linear_sum_assignment(-count)
                rec=dict(model=m,k=k,seed_a=sa,seed_b=sb,ARI=adjusted_rand_score(xa,xb),NMI=normalized_mutual_info_score(xa,xb),viterbi=count[i,j].sum()/n,fo_corr=np.corrcoef(fa,fb[j])[0,1],mean_corr=np.mean((ma*mb[j]).sum(1)),cov_corr=np.mean((ca*cb[j]).sum(1)),scan_fo_corr=np.mean((norm(foa.T)*norm(fob[:,j].T)).sum(1)))
                comparisons.append(rec);local.append(rec)
                rec["cov_deviation_corr"]=np.mean((ra*rb[j]).sum(1))
            eligible=[r[-1] for r in reps if r[-1]["eligible"]]
            if not eligible:continue
            best=max(r["elbo"] for r in eligible)
            tied=[r for r in eligible if r["elbo"]>=best-1]
            winner=max(tied,key=lambda r:np.median([v["ARI"] for v in local if r["seed"] in [v["seed_a"],v["seed_b"]]]))
            s=winner["seed"];selected.append(winner)
            with np.load(fitfile(m,k,s)) as f:
                for i,j in combinations(range(k),2):
                    dist,coef=bc(f["mean"],f["cov"],i,j);pairs.append(dict(model=m,k=k,a=i+1,b=j+1,distance=dist,overlap=coef))
                for i in range(k):
                    metrics=f["metrics"];cov=f["cov"][i]
                    summaries.append(dict(model=m,k=k,state=i+1,FO=f["fo"][i],MDT_s=np.nanmean(metrics[:,k+i]),condition=np.linalg.cond(cov),min_eigen=np.linalg.eigvalsh(cov).min(),weighted_frames=n*f["fo"][i],frames_per_dim=n*f["fo"][i]/d))
                    for j in range(k):edges.append(dict(model=m,k=k,source=i+1,target=j+1,model_P=f["trans"][i,j],scan_mean_P=np.nanmean(metrics[:,2*k+i*k+j])))
                    means=f["rawmean"][i].reshape(-1,78)
                    for lag,vec in zip([0] if m=="SingleFrame" else [-1,0,1],means):
                        for roi,v in zip(ROI,vec):profiles.append(dict(model=m,k=k,state=i+1,lag=lag,roi=roi,BOLD=v))
                        for category,w in net.items():
                            if w.sum()>0:nets.append(dict(model=m,k=k,state=i+1,lag=lag,network=category,BOLD=np.average(vec,weights=w)))
    for name,rows in [("Seeds",seeds),("Seed_pairs",comparisons),("Winners",selected),("Distribution_overlap",pairs),("State_summary",summaries),("ROI_profiles",profiles),("Network_profiles",nets),("Transitions",edges)]:
        pd.DataFrame(rows).to_csv(OUT/(name+".csv"),index=False)
if __name__=="__main__":main()
