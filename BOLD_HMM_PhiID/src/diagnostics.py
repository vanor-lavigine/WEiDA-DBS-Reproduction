from statistical_analysis import *
from itertools import combinations
from scipy.stats import rankdata

def main():
    rows=[];stability=[];peaks=[];exact=[]
    for m in MODELS:
        for scope in ["global"]+STATES+TRANS:
            matrices=[];ids=[]
            for r in IDX.itertuples():
                with np.load(file(m,r.scan_id,scope)) as d:
                    n=int(d["n"]);ok=str(d["status"])=="computed";row=dict(model=m,scope=scope,scan=r.scan_id,subject=r.subject,condition_group=r.condition,n=n,eligible=ok,pair_runs=int(d["pair_runs"]))
                    if scope in STATES:row.update({k:float(d[k]) for k in ["fo","runs","dwell"]})
                    if ok:
                        flag=d["flag"];val=d["values"]
                        row.update(failed=int((flag!=0).sum()),p_normal_below_05=np.nanmean(d["mardia_kurtosis_p"]<.05),median_ess=np.nanmedian(d["variance_ess_ar1"]),max_condition=np.nanmax(d["condition"]),max_error=np.nanmax(d["reconstruction_error"]))
                        row.update(zip(NAMES,np.nanmean(val,axis=0)))
                        matrices.append(val);ids.append(r.subject)
                        if n>=2*CFG["minimum_pairs"]:
                            x=aligned(r.scan_id)["x"];t=d["t"]
                            chunks=np.array_split(t,2)
                            halves=[np.concatenate([evaluate(x,g,i,j,False) for i,j in zip(np.array_split(I,8),np.array_split(J,8))])[:,:16] for g in chunks]
                            ranks=[rankdata(v,axis=0) for v in halves]
                            a,b=[z-z.mean(0) for z in ranks]
                            corr=(a*b).sum(0)/np.sqrt((a*a).sum(0)*(b*b).sum(0))
                            stability.extend(dict(model=m,scope=scope,scan=r.scan_id,atom=k,rho=v,n=n) for k,v in zip(AT,corr))
                rows.append(row)
            if matrices:
                vals=np.stack(matrices)
                mean=np.mean([vals[np.array(ids)==s].mean(0) for s in sorted(set(ids))],axis=0)
                atomic(OUT/"figures"/(m+"_"+scope+".npz"),group_means=mean,roi=ROI,i=I,j=J,metrics=NAMES)
                for metric in ["sts","rtr"]:
                    for rank,idx in enumerate(np.argsort(mean[:,AT.index(metric)])[::-1][:5],1):
                        peaks.append(dict(model=m,scope=scope,metric=metric,rank=rank,i=ROI[I[idx]],j=ROI[J[idx]],nats=mean[idx,AT.index(metric)]))
        prefix="SingleFrame" if m=="singleframe" else "ThreeFrame"
        ed=pd.read_csv(OUT/"statistics"/(prefix+"_OFF_HC_Edges.csv.gz"))
        for row in ed[ed.q<.05].itertuples():
            idx=np.flatnonzero((I==row.i)&(J==row.j))[0];ax=TESTS.index(NAMES.index(row.metric))
            aa,bb=samples(bank(m,row.state),"OFF_HC")
            a,b=aa[:,idx,ax],bb[:,idx,ax];pool=np.r_[a,b]
            def welch(a,b):return abs(a.mean()-b.mean())/np.sqrt(a.var(ddof=1)/len(a)+b.var(ddof=1)/len(b))
            obs=welch(a,b);stats_= []
            for comb in combinations(range(len(pool)),len(b)):
                k=np.ones(len(pool),bool);k[list(comb)]=False
                stats_.append(welch(pool[k],pool[~k]))
            p=np.mean(np.asarray(stats_)>=obs-1e-12)
            exact.append(dict(model=m,scope=row.state,i=ROI[row.i],j=ROI[row.j],atom=row.metric,nOFF=len(a),nHC=len(b),difference=row.difference,lo=row.lo,hi=row.hi,effect=row.effect,p=row.p,q=row.q,exact_p=p,allocations=len(stats_)))
    pd.DataFrame(rows).to_csv(OUT/"audit/Scope_diagnostics.csv",index=False)
    pd.DataFrame(stability).to_csv(OUT/"audit/Split_half.csv",index=False)
    pd.DataFrame(peaks).to_csv(OUT/"statistics/Spatial_peaks.csv",index=False)
    pd.DataFrame(exact).to_csv(OUT/"statistics/Edge_sensitivity.csv",index=False)
if __name__=="__main__":main()
