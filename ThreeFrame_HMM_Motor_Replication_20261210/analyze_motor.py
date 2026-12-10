"""Patient-level hard-occurrence differences and motor endpoints for one fitted model."""
import argparse
import json
from fractions import Fraction
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import rankdata, spearmanr
from threadpoolctl import threadpool_limits
from fit_model import ROOT, ATLAS_SIZE, file_hash

B = 9999
PERM_SEED = 20261209
EDGES = [(i,j) for i in range(1,4) for j in range(1,4)]

def holm9(p):
    finite = np.isfinite(p)
    values = np.where(finite,p,1)
    order = np.argsort(values,kind="stable")
    corrected = np.minimum(1,np.maximum.accumulate(values[order]*np.arange(9,0,-1)))
    return np.where(finite,corrected[np.argsort(order)],np.nan)

def normalized_ranks(x):
    rank = rankdata(x,axis=0,method="average")
    rank -= rank.mean(axis=0)
    norm = np.linalg.norm(rank,axis=0)
    return np.divide(rank,norm,out=np.zeros_like(rank),where=norm>0)

def permutation(x,y):
    result=np.full((4,9),np.nan)
    if len(y)<3 or np.ptp(y)==0: return result
    valid=np.ptp(x,axis=0)>0
    if not valid.any(): return result
    rx,ry=normalized_ranks(x[:,valid]),normalized_ranks(y)
    observed=ry@rx
    perms=np.random.default_rng(PERM_SEED).random((B,len(y))).argsort(axis=1)
    permuted=np.abs(ry[perms]@rx)
    threshold=np.abs(observed)-1e-12
    result[0,valid]=observed
    result[1,valid]=(1+(permuted>=threshold).sum(0))/(B+1)
    result[2]=holm9(result[1])
    result[3,valid]=(1+(permuted.max(1)[:,None]>=threshold).sum(0))/(B+1)
    assert (result[2,valid]+1e-14>=result[1,valid]).all()
    assert (result[3,valid]+1e-14>=result[1,valid]).all()
    for j in np.flatnonzero(valid):
        np.testing.assert_allclose(spearmanr(x[:,j],y).statistic,result[0,j],atol=1e-12)
    return result

def replay_counts(edges,archive):
    # Independent recount: traverse every Viterbi path with its recorded segment length.
    saved=np.load(archive,allow_pickle=False)
    states=saved["viterbi"].astype(int)
    centers=saved["center_tr"]
    scan_index=saved["scan_index"]
    names=saved["scan_names"]
    offsets=np.r_[0,np.cumsum(saved["lengths"])]
    assert offsets[-1]==len(states) and np.isin(states,[1,2,3]).all()
    recount=np.zeros((len(names),3,3),int)
    for lo,hi in zip(offsets[:-1],offsets[1:]):
        assert np.all(scan_index[lo:hi]==scan_index[lo]) and np.all(np.diff(centers[lo:hi])==1)
        if lo and scan_index[lo-1]==scan_index[lo]:
            assert centers[lo]-centers[lo-1]>1
        for a,b in zip(states[lo:hi-1],states[lo+1:hi]):
            recount[scan_index[lo],a-1,b-1]+=1
    original=edges.set_index(["scan","source","target"]).sort_index()
    rates={}
    for scan,mat in zip(names,recount):
        df=original.loc[scan]
        assert list(df.index)==EDGES
        counts=mat.ravel()
        den=int(counts.sum())
        np.testing.assert_array_equal(counts,df["count"])
        assert np.all(df.opportunities==den)
        if den:
            np.testing.assert_allclose(counts/den,df.occurrence,atol=1e-14)
            rates[scan]=tuple(Fraction(int(n),den) for n in counts)
    assert recount.sum()==len(states)-len(saved["lengths"])
    return rates

def verify_pair(cohort,contrast,pre,post,roster):
    if cohort=="GPi":
        assert (roster[pre],roster[post])==("OFF","ON")
    else:
        arm,time=contrast.split("_")
        assert time in ("post","post60")
        assert (roster[pre],roster[post])==(arm+"_PRE",arm+"_"+time.upper())

def analyze(cohort,atlas):
    base=ROOT/cohort
    priv=base/"private"
    result=base/"results"/atlas
    clinical_file=priv/"clinical.csv"
    cli=pd.read_csv(clinical_file)
    if cli.duplicated(["subject","contrast","endpoint"]).any():
        raise ValueError("Duplicate patient within an endpoint and contrast")
    edges=pd.read_csv(priv/atlas/"edge_counts.csv")
    roster=edges[["scan","subject","condition"]].drop_duplicates().set_index("scan",verify_integrity=True)
    states=roster.condition.to_dict()
    model=priv/atlas/"model.npz"
    fit=json.loads((result/"fit.json").read_text())
    assert file_hash(model)==fit["model_sha256"]
    rates=replay_counts(edges,model)
    scores=[]
    patient_rows=[]
    gaps=[]
    for (contrast,end),group in cli.groupby(["contrast","endpoint"],sort=True):
        changes=[]; improvement=[]
        for row in group.sort_values("subject").itertuples():
            a,b=row.pre_scan,row.post_scan
            reason=None
            if a not in roster.index or b not in roster.index:
                reason="unavailable imaging visit"
            else:
                if a==b or (roster.loc[[a,b],"subject"]!=row.subject).any():
                    raise ValueError("Ambiguous scan/participant pairing")
                verify_pair(cohort,contrast,a,b,states)
                if a not in rates or b not in rates:
                    reason="zero adjacent opportunities"
                elif not np.isfinite([row.score_pre,row.score_post]).all():
                    reason="missing paired score"
            if reason:
                gaps.append(dict(subject=row.subject,contrast=contrast,endpoint=end,reason=reason))
                continue
            change=[post-pre for post,pre in zip(rates[b],rates[a])]
            assert sum(change)==0
            change=np.array(change,dtype=float)
            diff=row.score_pre-row.score_post
            changes.append(change); improvement.append(diff)
            patient_rows.append(dict(subject=row.subject,contrast=contrast,endpoint=end,pre_scan=a,post_scan=b,
                                     score_pre=row.score_pre,score_post=row.score_post,improvement=diff,
                                     **{f"d_{i}_{j}":v for (i,j),v in zip(EDGES,change)}))
        x=np.asarray(changes).reshape(-1,9)
        y=np.asarray(improvement)
        rho,p,adj,maxp=permutation(x,y)
        tier=str(group.endpoint_tier.iloc[0]) if "endpoint_tier" in group else ""
        for edge,(i,j) in enumerate(EDGES):
            reason=""
            if len(y)<3: reason="n<3"
            elif np.ptp(y)==0: reason="constant score improvement"
            elif np.ptp(x[:,edge])==0: reason="constant edge change"
            scores.append(dict(contrast=contrast,endpoint=end,endpoint_tier=tier,source=i,target=j,n=len(y),
                score_pairs_listed=len(group),zero_edge_change=int((x[:,edge]==0).sum()),
                zero_improvement=int((y==0).sum()),mean_edge_change_pp=100*x[:,edge].mean() if len(y) else np.nan,
                rho=rho[edge],p_perm=p[edge],p_holm9=adj[edge],p_max_abs_rho9=maxp[edge],status=reason or "ok"))
    table=pd.DataFrame(scores)
    table.to_csv(result/"motor_associations_all_edges.csv",index=False,na_rep="NA")
    pd.DataFrame(patient_rows).to_csv(priv/atlas/"paired_changes.csv",index=False)
    pd.DataFrame(gaps,columns=["subject","contrast","endpoint","reason"]).to_csv(priv/atlas/"missing_pairs.csv",index=False)
    summary=table.groupby(["contrast","endpoint"]).agg(n=("n","first"),edges=("source","size"),
                testable=("rho","count"),holm9_below_05=("p_holm9",lambda z:(z<.05).sum()),
                max9_below_05=("p_max_abs_rho9",lambda z:(z<.05).sum())).reset_index()
    assert (summary.edges==9).all()
    summary.to_csv(result/"endpoint_summary.csv",index=False)
    record=dict(clinical_sha256=file_hash(clinical_file),model_sha256=fit["model_sha256"],permutations=B,
        permutation_seed=PERM_SEED,tests=len(table),testable=int(table.rho.notna().sum()),
        holm9_below_05=int((table.p_holm9<.05).sum()),independent_scan_recount=True)
    (result/"clinical_verification.json").write_text(json.dumps(record,indent=2),encoding="utf8")
    print(cohort,atlas,record["testable"],"of",len(table),"estimable;",record["holm9_below_05"],"Holm9 p<0.05")

if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("cohort",choices=["GPi","tTiS"])
    parser.add_argument("atlas",choices=ATLAS_SIZE)
    args=parser.parse_args()
    with threadpool_limits(limits=1):
        analyze(args.cohort,args.atlas)
