"""Replay the prespecified WEiDA reference and same-frame comparisons on the Excel interval."""
from hashlib import sha256
import json
import os
from pathlib import Path
import sys

sys.dont_write_bytecode = True
ROOT = Path(__file__).resolve().parents[1]
WORKSPACE = ROOT.parents[2]
PREVIOUS = WORKSPACE / "WEiDA_A3_同帧关系_20261201"
AUTHOR = WORKSPACE / "WEiDA_105_作者全流程_20261201"
OUT = ROOT / "results"
PRIVATE = ROOT / "private/crossmethod"
os.environ["MPLCONFIGDIR"] = str(PRIVATE/"mpl")
for src in (PREVIOUS, PREVIOUS/"状态联系", PREVIOUS/"连续表达与切换速度"):
    sys.path.insert(0, str(src))
sys.path.insert(0,str(AUTHOR))
import numpy as np
import pandas as pd
from scipy import stats
from scipy.io import loadmat
from scipy.optimize import linear_sum_assignment
from threadpoolctl import threadpool_limits
import same_frame
import paired_var
import state_links
import compare as continuous
import clinical_reproduction as author_scores

FAMILY = ("rigidity","bradykinesia","gait","tremor","UPDRS3")


def write(df, name, home=OUT):
    dest = home/name
    tmp = dest.with_suffix(".pending")
    df.to_csv(tmp,index=False,na_rep="NA",float_format="%.15g")
    tmp.replace(dest)


def save_json(value,name):
    (OUT/name).write_text(json.dumps(value,ensure_ascii=False,allow_nan=False,indent=2)+"\n",encoding="utf-8")


def template_similarity(w, m):
    records, match = [], []
    for bank in m:
        r = abs(np.corrcoef(w,bank)[:4,4:])
        a,b = linear_sum_assignment(-r)
        records.append(r)
        match.append(set(zip(a,b)))
    cube = np.stack(records)
    rows = []
    for i,j in np.ndindex(4,4):
        v=cube[:,i,j]
        margin=v-np.maximum(np.delete(cube[:,i,:],j,axis=1).max(axis=1),
                            np.delete(cube[:,:,j],i,axis=1).max(axis=1))
        selected=np.array([(i,j) in pairs for pairs in match])
        rows.append(dict(W=i+1,M=j+1,median_abs_r=np.median(v),min_abs_r=v.min(),max_abs_r=v.max(),
                         folds_assigned=int(selected.sum()),folds_pass_r06_margin005=int((selected&(v>=.6)&(margin>=.05)).sum())))
    return pd.DataFrame(rows)


def get_series():
    source=AUTHOR/"imaging/author105_dbs.mat"
    receipt=json.loads((AUTHOR/"imaging/imaging_completion.json").read_text(encoding="utf-8-sig"))
    if sha256(source.read_bytes()).hexdigest()!=receipt["outputs_sha256"][source.name]:
        raise ValueError("The native MATLAB states differ from the author's recorded 105 output.")
    author=loadmat(source,variable_names=["IDX","Time_all","expected_lengths","TR","Vemp","WEiDA_Eig","scan_dt","scan_tp"])
    manifest=pd.read_csv(AUTHOR/"imaging/input_manifest_dbs.csv")
    bounds=pd.DataFrame(json.loads((AUTHOR/"analysis/scan_windows/matlab_boundary_rows.json").read_text(encoding="utf-8-sig"))).set_index("scan",verify_integrity=True)
    roster=pd.read_csv(ROOT/"private/scans.csv").set_index("author_scan_id",verify_integrity=True)
    assert set(roster.index)==set(bounds.index)==set(manifest.scan)
    original=loadmat(WORKSPACE/"WEiDA_MATLAB版本与种子对照_20261119/R2025b/seed00.mat",variable_names=["IDX","Vemp","Time_all","TR"])
    for key in ("IDX","Vemp","Time_all","TR"):
        np.testing.assert_allclose(author[key],original[key],atol=1e-12,rtol=0)
    assert float(author["TR"].item())==2.1
    with np.load(ROOT/"private/templates.npz",allow_pickle=False) as f:
        maps=f["aligned"]
    write(template_similarity(author["Vemp"],maps),"WEiDA_A3_Spatial_Matching.csv")
    labels=author["IDX"].ravel().astype(int)-1
    d2=((author["WEiDA_Eig"][:,None,:]-author["Vemp"][None,:,:])**2).sum(axis=2)
    np.testing.assert_array_equal(d2.argmin(axis=1),labels)
    nscans=len(manifest)
    np.testing.assert_array_equal(author["expected_lengths"].ravel(),manifest.frames)
    np.testing.assert_array_equal(author["Time_all"],np.array([np.repeat(np.arange(1,nscans+1),manifest.frames),
                                                              np.repeat(manifest.condition,manifest.frames)]))
    w_features=[]
    series,graded,variability = [],[],[]
    start=0
    max_dt_error=0.
    for index,item in enumerate(manifest.itertuples()):
        row=roster.loc[item.scan]
        seg=bounds.loc[item.scan]
        assert index+1==seg.matlab_scan_index and item.frames==seg.csv_length and item.frames+item.source_index_zero_based_start==210
        assert str(row.condition)=={1:"HC",2:"OFF",3:"ON"}[item.condition]
        assert row.condition=="HC" or str(item.pair_id)==str(row.subject)
        off=int(item.source_index_zero_based_start)
        with np.load(ROOT/"private/frames"/(row.scan+".npz"),allow_pickle=False) as f:
            lab=f["labels"]
            corr=np.abs(f["corr"])
            fd=float(np.nanmean(f["fd"]))
        ix=np.flatnonzero(lab>0)
        np.testing.assert_array_equal(ix, np.arange(int(seg.complete_start)-1+off,int(seg.complete_end)+off))
        t=start+ix-off
        w,m=labels[t],lab[ix]-1
        series.append((row.subject,row.condition,[(w,m)]))
        graded.append((row.subject,row.condition,w,m,-d2[t],corr[ix],fd))
        counts=np.bincount(w,minlength=4)
        change=np.r_[True,np.diff(w)!=0]
        w_runs=np.bincount(w[change],minlength=4)
        lifetime=np.divide(2.1*counts,w_runs,out=np.full(4,np.nan),where=w_runs>0)
        well=np.isfinite(lifetime)
        np.testing.assert_allclose(lifetime[well],author["scan_dt"][index,well],rtol=0,atol=1e-10)
        max_dt_error=max(max_dt_error, float(np.max(abs(lifetime[well]-author["scan_dt"][index,well]))))
        adjacent=np.bincount(4*w[:-1]+w[1:],minlength=16).reshape(4,4)
        assert adjacent.sum()==len(t)-1
        denom=adjacent.sum(axis=1,keepdims=True)
        tp=np.divide(adjacent,denom,where=denom>0,out=np.full((4,4),np.nan))
        rec={"scan":item.scan.lower(),"subject":row.subject,"group":row.condition}
        var={"subject":row.subject,"condition":row.condition,"fd":fd}
        occurrences=np.count_nonzero((m==3) & np.r_[True,np.diff(m)!=0])
        var["duration_m4"]=2.1*sum(m==3)/occurrences if occurrences else np.nan
        for k in range(4):
            rec[f"FO_S{k+1}"]=counts[k]/len(w)
            rec[f"DT_S{k+1}"]=lifetime[k]
            s_native=np.arange(start,start+item.frames)[labels[start:start+item.frames]==k]
            for loc, prefix in ((s_native,""),(t[w==k],"common_")):
                var[f"{prefix}var_{k+1}"]=float(d2[loc,k].sum()/(78*(len(loc)-1))) if len(loc)>1 else np.nan
            for j in range(4):
                if k!=j:
                    rec[f"TP_S{k+1}_S{j+1}"]=tp[k,j]
        w_features.append(rec)
        variability.append(var)
        start+=item.frames
    assert start==len(labels) and sum(len(item[2][0][0]) for item in series)==12917
    return series,graded,pd.DataFrame(variability),pd.DataFrame(w_features),{
        "source_matches_author_receipt":True,"source_seed0_labels_identical":True,
        "all_intervals_match_native_weida_complete_dwell":True,"max_weida_dwell_difference_seconds":max_dt_error}


def clinical_reference(scans):
    clinical=pd.read_csv(AUTHOR/"clinical/paired_inputs_pseudonyms.csv")
    archive=author_scores.archive_pairs()
    author_scores.verify_supplied_scores(archive)
    visits={(v["OFF"]["scan"].lower(),v["ON"]["scan"].lower()):v for v in archive.values()}
    assert len(visits)==len(clinical)==25 and tuple(author_scores.FAMILY)==FAMILY
    for i,r in clinical.iterrows():
        pair=visits[(r.OFF_scan.lower(),r.ON_scan.lower())]
        u,v=(np.asarray(pair[cond]["scores"])[list(author_scores.SCORE_INDEX)] for cond in ("OFF","ON"))
        rates=np.divide(u-v,u,out=np.full(5,np.nan),where=u!=0)
        for k,symptom in enumerate(FAMILY):
            key=f"improvement_{symptom}"
            np.testing.assert_allclose(clinical.at[i,key],rates[k],atol=1e-12,equal_nan=True)
            clinical.at[i,key]=rates[k]
    scores=scans.set_index("scan",verify_integrity=True)
    off=scores.loc[clinical.OFF_scan.str.lower()].reset_index(drop=True)
    on=scores.loc[clinical.ON_scan.str.lower()].reset_index(drop=True)
    assert len(clinical)==25 and off.subject.is_unique and on.subject.equals(off.subject)
    assert on.group.eq("ON").all() and off.group.eq("OFF").all()
    features=[c for c in scans if c.startswith(("FO_","DT_","TP_"))]
    assert len(features)==20
    x=on[features]-off[features]
    rows=[]
    for feature in features:
        for symptom in FAMILY:
            vals=pd.concat([x[feature],clinical[f"improvement_{symptom}"]],axis=1).dropna()
            rho,p=(np.nan,np.nan)
            if len(vals)>=3 and vals.nunique().min()>1:
                rho,p=stats.spearmanr(vals.iloc[:,0],vals.iloc[:,1])
            rows.append(dict(predictor=feature,symptom=symptom,n=len(vals),rho=rho,raw_p=p))
    result=pd.DataFrame(rows)
    for _,block in result.groupby("predictor"):
        result.loc[block.index,"author_bh5_q"]=stats.false_discovery_control(block.raw_p.fillna(1))
    result["joint_bh100_q"]=stats.false_discovery_control(result.raw_p.fillna(1))
    old=pd.read_csv(AUTHOR/"clinical/table_s4_replication.csv").rename(
        columns={"rho":"original_rho","p_raw":"original_p","p_FDR_5_symptoms":"original_bh5_q"})
    result=result.merge(old[["predictor","symptom","original_rho","original_p","original_bh5_q"]],
                        on=["predictor","symptom"],validate="one_to_one")
    write(result,"WEiDA_Clinical_Table_S4.csv")
    write(scans,"WEiDA_Scan_Features.csv",PRIVATE)
    return result


def paired_excess(series, expected):
    visits={}
    for person,group,blocks in series:
        if group=="HC":
            continue
        ws,ms=blocks[0]
        counts=np.bincount(4*ws+ms,minlength=16).reshape(4,4)
        joint,baseline,_=same_frame.summarize_counts(counts)
        assert group not in visits.setdefault(person,{})
        visits[person][group]=(joint-baseline).ravel()*100
    delta=np.stack([v["ON"]-v["OFF"] for _,v in sorted(visits.items())])
    a=delta.reshape(-1,4,4)
    np.testing.assert_allclose(a.sum(axis=1),0,atol=1e-12)
    np.testing.assert_allclose(a.sum(axis=2),0,atol=1e-12)
    mean=delta.mean(axis=0)
    norm=float(np.linalg.norm(mean))
    rng=np.random.default_rng(20261201)
    extreme=0
    for start in range(0,99999,2048):
        signs=rng.integers(2,size=(min(2048,99999-start),len(delta)))*2-1
        null=np.linalg.norm(signs@delta/len(delta),axis=1)
        extreme+=np.count_nonzero(null>=norm-1e-12)
    table=expected.pivot(index=["W","M"],columns="group",values="excess_percentage_points")
    np.testing.assert_allclose((table.ON-table.OFF).values, mean,atol=1e-11)
    table["ON_minus_OFF"]=mean
    write(table.reset_index(),"WEiDA_A3_Paired_Excess.csv")
    return {"pairs":len(delta),"permutations":99999,"seed":20261201,"norm_pp":norm,"p":float((1+extreme)/100000)}


def main():
    for path in (OUT,PRIVATE,ROOT/"figures"):
        path.mkdir(parents=True,exist_ok=True)
    series,graded,var,w_features,audit=get_series()
    input_paths=[AUTHOR/"imaging/author105_dbs.mat",AUTHOR/"imaging/input_manifest_dbs.csv",
                 AUTHOR/"analysis/scan_windows/matlab_boundary_rows.json",AUTHOR/"clinical/paired_inputs_pseudonyms.csv",
                 AUTHOR/"clinical/table_s4_replication.csv",AUTHOR/"clinical_reproduction.py",
                 WORKSPACE/"WEiDA_MATLAB版本与种子对照_20261119/R2025b/seed00.mat",
                 author_scores.RAW202011,author_scores.RATES202012,author_scores.DEMOGRAPHICS,
                 author_scores.ARCHIVE_TABLE,author_scores.LINK_BOOK,PREVIOUS/"same_frame.py",
                 PREVIOUS/"paired_var.py",PREVIOUS/"状态联系/state_links.py",PREVIOUS/"连续表达与切换速度/compare.py"]
    (PRIVATE/"input_hashes.json").write_text(json.dumps({str(p):sha256(p.read_bytes()).hexdigest() for p in input_paths},
                                            ensure_ascii=False,indent=2)+"\n",encoding="utf-8")
    w_clinical = clinical_reference(w_features)
    shared,settings=same_frame.analyze(series,audit)
    write(shared,"WEiDA_A3_Same_Frame.csv")
    settings["paired_change"]=paired_excess(series,shared)
    runs,border,direct=state_links.temporal(series)
    write(runs,"WEiDA_A3_Within_Episodes.csv")
    write(direct,"WEiDA_A3_Direct_Switches.csv")
    settings["boundaries"]=border
    write(continuous.expression(graded),"WEiDA_A3_Continuous_Expression.csv")
    write(continuous.pace(graded),"WEiDA_A3_Switching_Pace.csv")
    var=var.set_index(["condition","subject"],verify_integrity=True)
    delta=var.loc["ON"].sort_index()-var.loc["OFF"].sort_index()
    vr=pd.concat([paired_var.analyze(delta,w) for w in ("W_native","excel_window")],ignore_index=True)
    write(vr,"WEiDA_A3_VAR_M4.csv")
    save_json(settings,"WEiDA_A3_Same_Frame_Verification.json")
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    z=shared.loc[shared.group.eq("ALL")].pivot(index="W",columns="M",values="excess_percentage_points")
    q=shared.loc[shared.group.eq("ALL")].pivot(index="W",columns="M",values="holm16_p_enrichment")
    fig,ax=plt.subplots(figsize=(5.1,4.15),constrained_layout=True)
    lim=np.max(abs(z.values))
    im=ax.imshow(z,cmap="RdBu_r",vmin=-lim,vmax=lim)
    for i,j in np.ndindex(4,4):
        ax.text(j,i,f"{z.iloc[i,j]:+.2f}"+("*" if q.iloc[i,j]<.05 else ""),
                ha="center",va="center",color="white" if abs(z.iloc[i,j])>.65*lim else "#192b36")
    ax.set(xticks=range(4),yticks=range(4),xticklabels=list("1234"),yticklabels=list("1234"),
           xlabel="A3 state (M)",ylabel="WEiDA state (W)",title="Same-frame excess co-occurrence")
    fig.colorbar(im,ax=ax,label="Percentage points")
    fig.savefig(ROOT/"figures/WEiDA_A3_Same_Frame.png",dpi=175)
    plt.close(fig)
    f = w_clinical.loc[w_clinical.predictor.eq("TP_S1_S2")].set_index("symptom").loc[list(FAMILY)]
    fig,ax = plt.subplots(figsize=(7,3.7),constrained_layout=True)
    yy = np.arange(len(f))
    ax.scatter(f.original_rho,yy+.13,marker="x",s=52,color="#505f6d",label="Original 105 analysis")
    for pos,(_,r) in enumerate(f.iterrows()):
        ax.scatter(r.rho,pos-.13,s=55,facecolors="#176859" if r.author_bh5_q<.05 else "white",
                   edgecolors="#176859",label="Excel interval (solid: BH5 q < .05)" if pos==0 else None)
    ax.axvline(0,color="#8c939a",lw=.8)
    ax.set(yticks=yy,yticklabels=["Rigidity","Bradykinesia","Gait item","Tremor","Motor total"],
           xlabel="Spearman correlation with improvement rate",title="WEiDA W1 to W2 probability change")
    ax.spines[["top","right"]].set_visible(False)
    ax.legend(fontsize=8,loc="best")
    fig.savefig(ROOT/"figures/WEiDA_W1_W2_Clinical.png",dpi=175)
    plt.close(fig)
    print(f"Verified {len(series)} scans; MI p={settings['omnibus_shift_p']}, matched-window matrix p={settings['paired_change']['p']}")


if __name__=="__main__":
    with threadpool_limits(limits=1):
        main()

