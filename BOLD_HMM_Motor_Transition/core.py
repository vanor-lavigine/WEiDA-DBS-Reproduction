from pathlib import Path
import itertools,json,hashlib
import numpy as np
import pandas as pd
from scipy import stats
from scipy.optimize import linear_sum_assignment
from threadpoolctl import threadpool_limits
threadpool_limits(1)
ROOT=Path(__file__).resolve().parent
OPT=ROOT.parent/"BOLD_HMM_Optimization_v2";WS=ROOT.parents[1]
BASE=WS/"WEiDA-TDE-HMM-Checkout/BOLD_Phase_WEiDA_TDE_HMM"
H={"SingleFrame":WS/"WEiDA-TDE-HMM-Checkout/BOLD_SingleFrame_HMM","ThreeFrame":WS/"STN-ThreeFrame-Checkout/BOLD_ThreeFrame_HMM"}
SEEDS={("SingleFrame",3):260814,("SingleFrame",4):260804,("ThreeFrame",3):260812,("ThreeFrame",4):260805}
IDX=pd.read_csv(BASE/"data_manifest/scans.csv");SCORE=WS/"WEiDA-Behavior-ON-OFF/BOLD_Microstate_Behavior_ON_OFF/round6_senior105_window/private/behavior"
C=pd.read_csv(SCORE/"clinical_pairs.csv").set_index("patient_id").sort_index()
ENDS=["total","gait_balance","rigidity","tremor","bradykinesia"]
OUT=ROOT/"results";PR=ROOT/"private";FIG=ROOT/"figures";REP=ROOT/"reports"
for d in [OUT,PR,FIG,REP]:d.mkdir(exist_ok=True)
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def path(m,k,s):return OPT/"private"/f"{m}_K{k}_seed{s}_fold-1.npz"
def decode(m,k,scan):
    p=OPT/"private"/(m+"_candidate_labels") if k==3 else H[m]/"private/scans"
    return np.load(p/(scan+".npz"))
def save(df,name):df.to_csv(OUT/(name+".csv"),index=False)
def frame(df):return df.to_markdown(index=False,floatfmt=".4g")
def holm(p):
    p=np.asarray(p,float);a=np.where(np.isfinite(p),p,1);ix=np.argsort(a)
    q=np.empty_like(a);q[ix]=np.minimum(1,np.maximum.accumulate(a[ix]*np.arange(len(a),0,-1)))
    return np.where(np.isfinite(p),q,np.nan)
def timing():
    v=pd.read_csv(SCORE/"visit_audit.csv")
    rows=[]
    for s,r in C.iterrows():
        rec=dict(subject=s)
        for cond in ["on","off"]:
            a=v[(v.patient_id==s)&(v.scan_id==r[cond+"_scan_id"])&(v.condition.str.upper()==cond.upper())]
            assert len(a)==1
            z=a.iloc[0];date=pd.to_datetime(z.scan_date);score=pd.to_datetime(z.score_date)
            rec[cond+"_days"]=(score-date).days
            rec[cond+"_scan"]=pd.to_datetime(z.scan_datetime)
            rec[cond+"_visit"]=z.visit_match_status
            if pd.notna(z.calendar_date_difference_days):assert rec[cond+"_days"]==z.calendar_date_difference_days
        rec["strict"]=rec["on_days"]==0 and rec["off_days"]==0
        rec["max_gap"]=max(abs(rec["on_days"]),abs(rec["off_days"])) if np.isfinite([rec["on_days"],rec["off_days"]]).all() else np.nan
        rec["scan_hours"]=(rec["off_scan"]-rec["on_scan"]).total_seconds()/3600
        rows.append(rec)
    df=pd.DataFrame(rows).set_index("subject");np.testing.assert_array_equal(df.strict,C.strict_both_same_day)
    return df
def counts(z,g,valid,k):
    adj=valid[:-1]&valid[1:];a=z[:-1][adj]-1;b=z[1:][adj]-1
    hard=np.bincount(k*a+b,minlength=k*k).reshape(k,k)
    u,v=g[:-1][adj],g[1:][adj];soft=u.T@v
    np.testing.assert_allclose(soft.sum(1),u.sum(0),atol=1e-10)
    for n in [hard,soft]:np.testing.assert_allclose(n.sum(),adj.sum())
    return hard,soft
def rebuild():
    t=timing();t.to_csv(PR/"Timing.csv");manifest={}
    assert len(C)==25 and IDX.subject.nunique()==40 and len(IDX)==65
    for e in ENDS:np.testing.assert_allclose(C[e+"_off"]-C[e+"_on"],C[e+"_improvement"])
    audit=pd.read_csv(OPT/"results/Audit.csv").set_index("route")
    winners=pd.read_csv(OPT/"results/Winners.csv").set_index(["model","k"])
    rec=[]
    for (m,k),seed in SEEDS.items():
        assert winners.loc[(m,k),"seed"]==seed
        inp=H[m]/"private/inputs.npz";assert sha(inp)==audit.loc[m,"input_sha256"]
        model=OPT/"results"/(m+"_Candidate.npz") if k==3 else H[m]/"results/State_Model.npz"
        mod=np.load(model);assert int(mod["seed" if k==3 else "selected_seed"])==seed
        manifest[f"{m}_K{k}"]=dict(seed=seed,model_sha256=sha(model),fit_sha256=sha(path(m,k,seed)),input_sha256=sha(inp))
        c=np.load(inp)["clock"];f=np.load(path(m,k,seed));rows=[]
        for r in IDX.itertuples():
            d=decode(m,k,r.scan_id);valid=d["valid"];z=d["viterbi"].astype(int);g=d["gamma"]
            sel=c[:,0]==r.Index
            np.testing.assert_array_equal(d["tr"],np.arange(1,211));np.testing.assert_array_equal(d["tr"][valid],c[sel,1]+1)
            np.testing.assert_array_equal(z[valid],f["path"][sel]+1);np.testing.assert_allclose(g[valid].sum(1),1)
            if r.condition!="HC":assert C.loc[r.subject,r.condition.lower()+"_scan_id"]==r.scan_id
            for method,n in zip(["hard","soft"],counts(z,g,valid,k)):
                for i,j in np.ndindex(k,k):
                    den=n[i].sum()
                    rows.append(dict(model=m,k=k,subject=r.subject,scan=r.scan_id,condition=r.condition,support="native",method=method,i=i+1,j=j+1,count=n[i,j],source_opportunities=den,switch_count=den-n[i,i],P=n[i,j]/den if den>0 else np.nan))
        df=pd.DataFrame(rows);df.to_csv(PR/f"{m}_K{k}_Transition.csv",index=False);rec.append(df)
    manifest["clinical_sha256"]=sha(SCORE/"clinical_pairs.csv");manifest["timing_sha256"]=sha(SCORE/"visit_audit.csv")
    (OUT/"Input_hashes.json").write_text(json.dumps(manifest,indent=2))
    return pd.concat(rec)
def arrays(g,col):
    mat=g.pivot(index=["condition","subject"],columns=["i","j"],values=col)
    for condition in ["ON","OFF"]:np.testing.assert_array_equal(mat.loc[condition].sort_index().index,C.index)
    return [mat.loc[s].sort_index().to_numpy() for s in ["ON","OFF","HC"]]
