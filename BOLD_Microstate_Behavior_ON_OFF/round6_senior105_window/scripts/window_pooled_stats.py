"""Repeat all Round 1–5 phenotype families with the shared bank on the identical 105 windows."""
import os
from pathlib import Path
import sys

RUN=Path(__file__).resolve().parents[1]
PRIVATE=RUN/"private/pooled"
PUBLIC=RUN/"results"
sys.dont_write_bytecode=True
for k in ("OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","OMP_NUM_THREADS","NUMEXPR_NUM_THREADS"):
    os.environ[k]="1"
import window_behavior as behavior
import window_behavior_inputs as source
import window_dynamics as dyn
os.environ["NUMBA_CACHE_DIR"]=str(PRIVATE/"numba")
os.environ["MPLCONFIGDIR"]=str(PRIVATE/"mpl")
import numba
numba.config.CACHE_DIR=str(PRIVATE/"numba")
import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits

KEYS = ["participant_id","condition","scan_id","fold"]
STATE = list(source.STATES)
read = dyn.csv_read
save = dyn.save


def collect():
    roster=read(RUN/"private/scans.csv").sort_values("scan")
    tables={mode:([],[]) for mode in ("main","fd_s1","fd_mask_only")}
    clinical_features=[]
    for scan in roster.itertuples(index=False):
        with np.load(PRIVATE/f"frames/{scan.scan}.npz") as new, np.load(RUN/f"private/frames/{scan.scan}.npz") as five:
            parts={k:new[k] for k in ("labels","labels_qc","corr")}
            parts.update({k:five[k] for k in ("gfp","fd","dvars","std_dvars")})
            key, labels,covariates,corr,gfp=dyn.raw_data(scan,parts)
            for window,seq in labels.items():
                features, matrix=dyn.measure(key,seq,covariates,corr,gfp)
                tables[window][0].append(features)
                tables[window][1].extend(matrix)
                if window == "fd_mask_only":
                    continue
                item=dict(**key,window=window)
                for i in range(4):
                    edges=np.diff(np.r_[0,seq==i,0])
                    lengths=np.flatnonzero(edges==-1)-np.flatnonzero(edges==1)
                    item[f"duration_{i+1}"]=np.mean(lengths*2.1) if len(lengths) else np.nan
                    item[f"coverage_{i+1}"]=features[f"coverage_M{i+1}"]
                    np.testing.assert_allclose(item[f"duration_{i+1}"],features[f"duration_seconds_M{i+1}"],
                                               atol=1e-12,rtol=0,equal_nan=True)
                clinical_features.append(item)
    for window, (features, edges) in tables.items():
        scans,matrices=pd.DataFrame(features),pd.DataFrame(edges)
        assert len(matrices)==1040 and len(scans)==65 and not matrices.duplicated(["scan_id","from_state","to_state"]).any()
        original=read(RUN/f"private/dynamics/{window}_Scans.csv")
        cols=["valid_trs","n_blocks","n_adjacent"]
        pd.testing.assert_frame_equal(scans.set_index(KEYS)[cols].sort_index(),original.set_index(KEYS)[cols].sort_index())
        save(scans,PRIVATE/f"{window}_Scans.csv")
        save(matrices,PRIVATE/f"{window}_Matrices.csv")
        tables[window]=(scans,matrices)
    return tables,pd.DataFrame(clinical_features)


def paired_comparison(frame, prior, keys, cols):
    before=prior[keys+cols].rename(columns={s:"new_window_fivefold_"+s for s in cols})
    order=frame.assign(_row_order=np.arange(len(frame)))
    x=order.merge(before,on=keys,how="outer",indicator=True,validate="one_to_one")
    assert x.pop("_merge").eq("both").all(),keys
    for s in cols:
        x["pooled_minus_fivefold_"+s]=x[s]-x["new_window_fivefold_"+s]
    return x.sort_values("_row_order",ignore_index=True).drop(columns="_row_order")


def clinical(archive, features):
    scores=read(RUN/"private/behavior/clinical_pairs.csv")
    primary,fd=(source.joined_window(scores,features,mode) for mode in ("main","fd_s1"))
    dur,coverage,off=behavior.state_associations(primary,fd)
    transitions,joints,adjusted=[],[],[]
    for sample,frame in (("main",primary),("date_verified",primary.loc[primary.date_verified]),("fd_s1",fd)):
        matrices=archive["fd_s1" if sample=="fd_s1" else "main"][1]
        transitions.append(behavior.transition_associations(frame,matrices,sample))
        joint,base,_=behavior.response_models(frame,matrices,sample)
        joints.append(joint);adjusted.append(base)
    data=[("Duration_Motor",dur,["sample","state","behavior"],["rho","raw_p","fdr_q"]),
          ("Coverage_Motor",coverage,["sample","state","clinical_endpoint","analysis"],["rho","raw_p","fdr_q"]),
          ("OFF_Symptom_Duration",off,["sample","state","score"],["rho","raw_p","fdr_q"]),
          ("Transition_Motor",pd.concat(transitions),["sample","from_state","to_state","clinical_endpoint","scale"],["rho","raw_p","fdr_q"]),
          ("M4_Joint_Response",pd.concat(joints),["sample","model"],["r_squared","raw_p","fdr_q"]),
          ("M4_Baseline_Adjusted",pd.concat(adjusted),["sample","model","term"],["estimate","raw_p","fdr_q"])]
    rows=[]
    for name,frame,keys,cols in data:
        compare=paired_comparison(frame,read(PUBLIC/f"Behavior_{name}.csv"),keys,cols)
        compare=compare.rename(columns={c:c.replace("previous_","original_window_fivefold_") for c in compare if c.startswith("previous_")})
        save(compare,PUBLIC/f"Pooled_{name}.csv")
        for sample,part in compare.groupby("sample",sort=False):
            subsets = (part.groupby("scale",sort=False) if "scale" in part else
                       part.groupby("analysis",sort=False) if "analysis" in part else
                       [("all",part.loc[part.hypothesis] if "hypothesis" in part else part)])
            for scale,tbl in subsets:
                rows.append(dict(sample=sample,family=name,scale=scale,slots=len(tbl),tested=tbl.raw_p.notna().sum(),
                                 pooled_pass=tbl.fdr_q.lt(.05).sum(),fivefold_pass=tbl.new_window_fivefold_fdr_q.lt(.05).sum(),
                                 pooled_min_q=tbl.fdr_q.min(),fivefold_min_q=tbl.new_window_fivefold_fdr_q.min()))
    save(pd.DataFrame(rows),PUBLIC/"Pooled_Clinical_Family_Summary.csv")


def image(archive):
    collected={}
    for mode in ("main","fd_s1"):
        scans,matrices=archive[mode]
        print("Imaging inference",mode,flush=True)
        fits=dyn.clinical_duration(scans) | dyn.transitions(scans,matrices)
        fits["Omnibus_Transition_Results"]["method"]="A3 in-sample pooled bank, 12 off-diagonal probabilities"
        if mode=="main":
            fits.update(dyn.motion_tests(scans,matrices,archive["fd_mask_only"][1],archive["fd_s1"][1]))
        fits.update(dyn.v4_statistics(scans,matrices))
        fits.update(dyn.v6_paths(scans,matrices))
        for name,tab in fits.items():
            if name.startswith("private"):
                raise ValueError("Participant rows in release collection")
            data=tab.copy();data.insert(0,"window",mode)
            collected.setdefault(name,[]).append(data)
    comparison_keys={
        "Duration_ONOFF":(["window","endpoint"],["mean_change","raw_p","fdr_q"]),
        "Duration_OFFHC":(["window","state"],["effect_s","raw_p","fdr_q"]),
        "Omnibus_Transition_Results":(["window","contrast"],["wald_statistic","raw_p"]),
        "Transition_Contrasts":(["window","contrast","method","from_state","to_state"],["mean_diff","raw_p","fdr_q"]),
        "Transition_Groups":(["window","condition","method","from_state","to_state"],["mean"]),
        "M4_Dynamics_Paired_Effects":(["window","contrast","section","metric"],["mean_diff"]),
        "M4_HC_Reference":(["window"],["distance_change_mean_s","ci95_low_s","ci95_high_s"]),
        "Scalar_Group_Comparisons":(["window","metric","contrast"],["effect_size","raw_p","fdr_p"]),
    }
    for name,tables in collected.items():
        tab=pd.concat(tables,ignore_index=True)
        source_prior=PUBLIC/f"Dynamics_{name}.csv"
        if name in comparison_keys:
            keys,values=comparison_keys[name]
            tab=paired_comparison(tab,read(source_prior),keys,values)
        save(tab,PUBLIC/f"Pooled_{name}.csv")


def main():
    with threadpool_limits(limits=1):
        archive,features=collect()
        print("Pooled metrics saved for 65 scans in each window.",flush=True)
        clinical(archive,features)
        print("Pooled clinical families completed.",flush=True)
        image(archive)
    print("Pooled imaging and clinical results complete.",flush=True)


if __name__=="__main__":
    main()
