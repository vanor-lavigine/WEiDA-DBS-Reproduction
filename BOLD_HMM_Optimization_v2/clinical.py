from common import *
from scipy import stats
from statsmodels.stats.multitest import multipletests

def feature_names(k):
    return [f"FO_S{i+1}" for i in range(k)]+[f"MDT_S{i+1}" for i in range(k)]+[f"P_S{i+1}_S{j+1}" for i in range(k) for j in range(k)]
def adjust(p):
    p=np.asarray(p);q=multipletests(np.where(np.isfinite(p),p,1),method="holm")[1]
    return np.where(np.isfinite(p),q,np.nan)
def compare(a,b,paired):
    if paired:
        ok=np.isfinite(a)&np.isfinite(b);a,b=a[ok],b[ok]
    else:a,b=a[np.isfinite(a)],b[np.isfinite(b)]
    rec=dict(n1=len(a),n2=len(b),mean1=a.mean() if len(a) else np.nan,mean2=b.mean() if len(b) else np.nan)
    rec["delta"]=rec["mean1"]-rec["mean2"]
    if min(len(a),len(b))<3:return rec
    if paired:
        d=a-b;sd=d.std(ddof=1);se=sd/np.sqrt(len(d));df=len(d)-1
    else:
        va=a.var(ddof=1);vb=b.var(ddof=1);sd=np.sqrt((va+vb)/2)
        sa,sb=va/len(a),vb/len(b);se=np.sqrt(sa+sb)
        if se<=1e-15:return rec
        df=(sa+sb)**2/(sa**2/(len(a)-1)+sb**2/(len(b)-1))
    if se<=1e-15:return rec
    margin=stats.t.ppf(.975,df)*se;delta=rec["delta"]
    rng=np.random.default_rng(20261209)
    if paired:
        draws=rng.choice(a-b,(2999,len(a)))
        boot_delta=draws.mean(1);boot_sd=draws.std(1,ddof=1)
    else:
        aa=rng.choice(a,(2999,len(a)));bb=rng.choice(b,(2999,len(b)))
        boot_delta=aa.mean(1)-bb.mean(1)
        boot_sd=np.sqrt((aa.var(1,ddof=1)+bb.var(1,ddof=1))/2)
    ok=boot_sd>1e-15
    elo,ehi=np.quantile(boot_delta[ok]/boot_sd[ok],[.025,.975]) if sum(ok)>=100 else (np.nan,np.nan)
    return dict(**rec,effect=delta/sd,effect_lo=elo,effect_hi=ehi,lo=delta-margin,hi=delta+margin,p=2*stats.t.sf(abs(delta/se),df))
def main():
    groups=IDX.groupby("condition")
    rows=[];feas=[]
    for w in pd.read_csv(OUT/"Winners.csv").itertuples():
        m,k=w.model,w.k;f=np.load(fitfile(m,k,w.seed));metrics=f["metrics"]
        c=load(m)["clock"];path=f["path"]
        for label in range(k):
            eligible={}
            for r in IDX.itertuples():
                ix=c[:,0]==r.Index;t=c[ix,1];v=path[ix]
                eligible[r.subject,r.condition]=sum((np.diff(t)==1)&(v[:-1]==label)&(v[1:]==label))>=40
            pairs=sum(eligible[s,"ON"] and eligible[s,"OFF"] for s in groups.get_group("ON").subject)
            feas.append(dict(model=m,k=k,state=label+1,eligible_scans=sum(eligible.values()),paired_patients=pairs))
        for c1,c2 in [("ON","OFF"),("OFF","HC")]:
            a,b=(groups.get_group(g).set_index("subject").sort_index() for g in [c1,c2])
            paired=c1=="ON"
            if paired:assert a.index.equals(b.index)
            for j,name in enumerate(feature_names(k)):
                va,vb=[metrics[pd.Index(IDX.scan_id).get_indexer(g.scan_id),j] for g in [a,b]]
                rows.append(dict(model=m,k=k,contrast=c1+"-"+c2,feature=name,**compare(va,vb,paired)))
    df=pd.DataFrame(rows);df["holm"]=df.groupby(["model","k","contrast"]).p.transform(adjust)
    df["holm_all_k"]=df.groupby(["model","contrast"]).p.transform(adjust)
    df.to_csv(OUT/"Clinical.csv",index=False);pd.DataFrame(feas).to_csv(OUT/"PhiID_count_audit.csv",index=False)
if __name__=="__main__":main()
