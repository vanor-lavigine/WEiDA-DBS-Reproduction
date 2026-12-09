from compute import *
from scipy import stats
from scipy.stats import rankdata
from statsmodels.stats.multitest import multipletests
import warnings
warnings.filterwarnings("ignore",category=RuntimeWarning)
# Redundancy and Synergy are aliases of rtr and sts; hypotheses counted once.
TESTS=list(range(16))+[17,19,20]
def holm(p):
    q=multipletests(np.where(np.isfinite(p),p,1),method="holm")[1]
    return np.where(np.isfinite(p),q,np.nan)
def contrast(a,b,paired):
    n1,n2=len(a),len(b)
    shape=a.shape[1:]
    na=np.full(shape,np.nan)
    if min(n1,n2)<3:return {k:na for k in ["difference","effect","lo","hi","p"]}|{"difference":a.mean(0)-b.mean(0) if min(n1,n2)>0 else na}
    diff=a.mean(0)-b.mean(0)
    if paired:
        sd=(a-b).std(0,ddof=1);se=sd/np.sqrt(n1);df=n1-1
    else:
        va=a.var(0,ddof=1);vb=b.var(0,ddof=1)
        sd=np.sqrt((va+vb)/2);se=np.sqrt(va/n1+vb/n2)
        df=se**4/((va/n1)**2/(n1-1)+(vb/n2)**2/(n2-1))
    stat=diff/se
    p=np.where((se>1e-14)&np.isfinite(stat),2*stats.t.sf(abs(stat),df),np.nan)
    delta=stats.t.ppf(.975,df)*se
    return dict(difference=diff,effect=np.where(sd>1e-14,diff/sd,np.nan),lo=diff-delta,hi=diff+delta,p=p)
def bank(m,scope,shared=False):
    res={}
    for r in IDX.itertuples():
        suffix=("common_"+scope) if shared else scope
        with np.load(file(m,r.scan_id,suffix)) as d:
            if str(d["status"])=="computed":res[(r.subject,r.condition)]=d["values"][:,TESTS]
    return res
def samples(b,cond):
    gs=["ON","OFF"] if cond=="ON_OFF" else ["OFF","HC"]
    ids=[sorted(s for s,c in b if c==g) for g in gs]
    if cond=="ON_OFF":ids=[sorted(set(ids[0])&set(ids[1]))]*2
    return [np.stack([b[s,g] for s in ss]) if ss else np.empty((0,3003,len(TESTS))) for ss,g in zip(ids,gs)]
def motor(b,score):
    rows=[]
    for j,ix in enumerate(TESTS):
        ids=sorted(s for s in score.index if (s,"ON") in b and (s,"OFF") in b and pd.notna(score[s]))
        x=np.array([(b[s,"ON"][:,j]-b[s,"OFF"][:,j]).mean() for s in ids]);y=score.loc[ids].to_numpy()
        rho=p=np.nan
        if len(x)>=3 and np.ptp(x)>1e-14 and np.ptp(y)>0:
            rx,ry=rankdata(x),rankdata(y)
            rx=(rx-rx.mean())/np.linalg.norm(rx-rx.mean());ry=(ry-ry.mean())/np.linalg.norm(ry-ry.mean())
            rho=rx@ry
            rng=np.random.default_rng(CFG["seed"])
            val=ry[np.argsort(rng.random((9999,len(y))),axis=1)]@rx
            p=(1+sum(abs(val)>=abs(rho)-1e-12))/10000
        rows.append(dict(metric=NAMES[ix],n=len(x),rho=rho,p=p))
    return rows
def main():
    summary=[]
    for m in MODELS:
        name=m.replace("singleframe","SingleFrame").replace("threeframe","ThreeFrame")
        for cond in ["ON_OFF","OFF_HC"]:
            allrows=[];edges=[]
            for scope in STATES:
                a,b=samples(bank(m,scope),cond)
                aa,bb=a.mean(1),b.mean(1)
                rs=contrast(aa,bb,cond=="ON_OFF")
                for j,ix in enumerate(TESTS):
                    vals=[arr[:,j] for arr in [aa,bb]]
                    row=dict(state=scope,metric=NAMES[ix],n1=len(a),n2=len(b),**{k:v[j] for k,v in rs.items()})
                    for k,arr in enumerate(vals,1):
                        row[f"mean{k}"]=arr.mean();row[f"sd{k}"]=arr.std(ddof=1)
                        row[f"shapiro{k}"]=stats.shapiro(arr).pvalue if len(arr)>=3 and np.ptp(arr)>1e-14 else np.nan
                    row["levene_p"]=stats.levene(*vals).pvalue if min(len(a),len(b))>=3 else np.nan
                    allrows.append(row)
                ed=contrast(a,b,cond=="ON_OFF")
                edges.append(pd.DataFrame(dict(state=scope,i=np.repeat(I,len(TESTS)),j=np.repeat(J,len(TESTS)),metric=np.tile(np.array(NAMES)[TESTS],len(I)),n1=len(a),n2=len(b),**{k:v.ravel() for k,v in ed.items()})))
            for rows,suffix in [(pd.DataFrame(allrows),""),(pd.concat(edges),"_Edges")]:
                rows["q"]=holm(rows.p)
                rows.to_csv(OUT/"statistics"/(name+"_"+cond+suffix+(".csv.gz" if suffix else ".csv")),index=False)
                summary.append(dict(model=m,contrast=cond,level=suffix or "scan",tested=int(rows.p.count()),significant=int(sum(rows.q<.05))))
    pd.DataFrame(summary).to_csv(OUT/"statistics/group_summary.csv",index=False)
    log(10,summary)
    score=pd.read_csv(CLIN).set_index("patient_id")
    for m,name in zip(MODELS,["SingleFrame","ThreeFrame"]):
        rows=[]
        for scope in STATES:
            b=bank(m,scope)
            for e in ["total","gait_balance","rigidity","tremor","bradykinesia"]:
                for row in motor(b,score[e+"_off"]-score[e+"_on"]):rows.append(dict(endpoint=e,state=scope,**row))
        df=pd.DataFrame(rows);df["q"]=df.groupby("endpoint").p.transform(holm)
        df.to_csv(OUT/"statistics"/(name+"_Motor_Association.csv"),index=False)
    log(11,dict(models=2,endpoints=5))
if __name__=="__main__":main()
