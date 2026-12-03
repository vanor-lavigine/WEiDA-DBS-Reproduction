"""Fit and verify one G1 bank on all annotated 105 GFP peaks, then re-decode both windows."""
import hashlib
import json
import os
from pathlib import Path
import sys

RUN = Path(__file__).resolve().parents[1]
PRIVATE = RUN / "private/pooled"
PUBLIC = RUN / "results"
W = RUN.parents[2]
OLD = W / "WEiDA-A3-Pooled-20261130/BOLD_Microstate_Pooled_No5Fold"
MODEL = W / "WEiDA-DBS-V4/V4_BOLD_Microstate_Reliability"
sys.dont_write_bytecode = True
os.environ["NUMBA_CACHE_DIR"] = str(PRIVATE / "numba")
os.environ["MPLCONFIGDIR"] = str(PRIVATE / "mpl")
os.environ["WEIDA_105_ROOT"] = str(W)
for field in ("OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","OMP_NUM_THREADS","NUMEXPR_NUM_THREADS"):
    os.environ[field] = "1"
sys.path[:0] = [str(MODEL / "scripts"), str(OLD / "scripts")]

import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits
import v4_models as model
from pooled_model import fit_g1_with_audit, match_pooled


def check(ok,message):
    if not ok:
        raise ValueError(message)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def save(frame,path):
    frame.to_csv(path,index=False,float_format="%.17g",na_rep="NA",lineterminator="\n")


def dump(value,path):
    path.write_text(json.dumps(value,ensure_ascii=False,indent=2,allow_nan=False)+"\n",encoding="utf-8")


def run_model():
    for p in (PRIVATE,PRIVATE/"numba",PRIVATE/"frames",PUBLIC):
        p.mkdir(exist_ok=True,parents=True)
    roster = pd.read_csv(RUN/"private/scans.csv")
    check(roster.scan.tolist()==sorted(roster.scan), "Pool order must match archived participant/scan order")
    check(len(roster)==65 and roster.scan.is_unique and roster.subject.nunique()==40, "Participant cohort mismatch")
    groups=roster.groupby("subject").condition.agg(set)
    check(sum(g=={"OFF","ON"} for g in groups)==25 and sum(g=={"HC"} for g in groups)==15,
          "Pooled participant weights require complete ON/OFF pairs or HC")
    paths = [RUN/"private/scans.csv",RUN/"private/templates.npz",RUN/"results/A3_Window_Run.json",
             OLD/"configs/protocol.json",OLD/"results/Pooled_Templates.csv",OLD/"scripts/pooled_model.py",
             MODEL/"scripts/v4_models.py", MODEL/"configs/protocol.json"]
    with np.load(paths[1]) as f:
        current = f["aligned"]
        old_five = f["historical_aligned"]
        rois = list(f["roi_names"])
    previous_pooled = pd.read_csv(OLD/"results/Pooled_Templates.csv",float_precision="round_trip")
    check(list(previous_pooled.columns[1:])==rois,"Old pooled templates ROI order differs")
    previous_pooled = previous_pooled[rois].to_numpy()
    cfg=json.loads((OLD/"configs/protocol.json").read_text(encoding="utf-8"))["analysis"]
    check(all(model.CONFIG["g1"][k]==v for k,v in cfg["g1_settings"].items())
          and all(model.CONFIG["participant_weight"][k]==v for k,v in cfg["scan_weights"].items()),
          "Historical shared and five-fold G1 settings differ")
    inputs=[]
    for row in roster.itertuples():
        path=RUN/f"private/frames/{row.scan}.npz"
        paths.append(path)
        with np.load(path,allow_pickle=False) as f:
            mask=f["annotated_mask"]
            clipped=f["bold"].copy()
            clipped[~mask]=np.nan
            p=model.prepare(clipped,"N0")
            np.testing.assert_array_equal(p.peaks, f["peaks_original_zero_based"])
            np.testing.assert_array_equal(p.valid, mask)
            np.testing.assert_allclose(p.units, f["units"],rtol=0,atol=1e-12,equal_nan=True)
            np.testing.assert_allclose(p.amplitude,f["gfp"],rtol=0,atol=1e-12,equal_nan=True)
            np.testing.assert_allclose(p.units @ current[row.fold].T,f["corr"],atol=1e-12,rtol=0,equal_nan=True)
            check(len(p.peaks)==row.gfp_peaks and mask.sum()==row.annotated_frames,"Window exposure mismatch")
            inputs.append(p)
    masses=roster.condition.map(model.CONFIG["participant_weight"]).to_numpy()
    np.testing.assert_allclose(pd.Series(masses).groupby(roster.subject).sum(),1.,rtol=0,atol=1e-12)
    peaks,weights=model.peak_pool(inputs,np.arange(len(inputs)),masses)
    check(peaks.shape==(2659,78) and sum(int(p.valid.sum()) for p in inputs)==12917,"Primary material mismatch")
    np.testing.assert_allclose(np.linalg.norm(peaks,axis=1),1.,rtol=0,atol=1e-12)
    np.testing.assert_allclose(weights.sum(),40.,rtol=0,atol=1e-12)
    with threadpool_limits(limits=1):
        fit=model.modified_kmeans(peaks,weights)
        audit,starts=fit_g1_with_audit(peaks,weights,model)
        np.testing.assert_allclose(fit.maps,audit.maps,rtol=0,atol=1e-10)
        np.testing.assert_allclose(fit.objective,audit.objective,rtol=0,atol=1e-12)
        check(fit.n_converged==audit.n_converged and len(starts)==50,"Frozen 50-start audit mismatch")
        aligned, order, reference = match_pooled(current[0],fit.maps,model)
        check(reference.qualified.all(),"Shared-bank states fail reference assignment")
        canonical=np.argsort(order)
        check(abs(np.average(np.square(peaks@aligned.T).max(axis=1),weights=weights)-fit.objective)<1e-11,
              "Explicit weighted objective mismatch")
        matches=[]; allsim=[]
        for origin, banks in (("annotated_fivefold",current),("original_fivefold",old_five),
                              ("original_pooled",previous_pooled[None,:,:])):
            for i,bank in enumerate(banks):
                order_check,cosine,gap,passed=model.pair_match(bank,aligned)
                for k in range(4):
                    matches.append(dict(reference=origin,fold=i if origin!="original_pooled" else "all",state=f"M{k+1}",
                                        matched_pooled_state=f"M{order_check[k]+1}",abs_r=cosine[k],margin=gap[k],
                                        same_state=k==order_check[k],qualified=bool(passed[k])))
                    for j in range(4):
                        allsim.append(dict(reference=origin,fold=i if origin!="original_pooled" else "all",
                                           reference_state=f"M{k+1}",new_pooled_state=f"M{j+1}",
                                           spatial_r=bank[k]@aligned[j]))
        match=pd.DataFrame(matches)
        check((match.qualified & match.same_state).all(),"Cross-method state mapping ambiguous")
        summaries=[]
        for row,p in zip(roster.itertuples(),inputs,strict=True):
            with np.load(RUN/f"private/frames/{row.scan}.npz") as f:
                unsigned=np.abs(p.units @ fit.maps.T)
                norm=np.mean(p.amplitude[p.valid]**2)
                np.testing.assert_allclose(norm,f["normalization_gfp_squared"],rtol=0,atol=1e-12)
                common=p.valid & model.fd_mask(f["fd"])
                out={"corr":p.units @ aligned.T}
                for mode,key,window in (("main","labels",p.valid),("fd_s1","labels_qc",common)):
                    raw=model.temporal_labels(unsigned,p.amplitude,window,.04,normalization=norm)
                    labels=np.where(raw<0,-1,canonical[raw]+1).astype(np.int8)
                    direct=model.temporal_labels(np.abs(out["corr"]),p.amplitude,window,.04,normalization=norm)
                    np.testing.assert_array_equal(labels,np.where(direct<0,-1,direct+1))
                    np.testing.assert_array_equal(labels>0,f[key]>0)
                    out[key]=labels
                    summaries.append(dict(scan=row.scan,subject=row.subject,condition=row.condition,mode=mode,
                                          n_frames=int(window.sum()),equal=int((labels[window]==f[key][window]).sum())))
                np.savez_compressed(PRIVATE/f"frames/{row.scan}.npz",**out)
    save(pd.DataFrame(starts),PRIVATE/"initializations.csv")
    save(match,PUBLIC/"Pooled_State_Matching.csv")
    save(pd.DataFrame(allsim),PUBLIC/"Pooled_State_Matching_Matrices.csv")
    save(pd.DataFrame(aligned,columns=rois).assign(state=["M1","M2","M3","M4"])[["state",*rois]],PUBLIC/"Pooled_Templates.csv")
    lines=pd.DataFrame(summaries)
    save(lines,PRIVATE/"Agreement_per_scan.csv")
    counts=lines.groupby(["mode","condition"])[["n_frames","equal"]].sum().reset_index()
    counts2=lines.groupby("mode")[["n_frames","equal"]].sum().reset_index().assign(condition="all")
    counts=pd.concat([counts,counts2],ignore_index=True)
    save(counts.assign(fraction_agree=counts.equal/counts.n_frames),PUBLIC/"Pooled_Label_Agreement.csv")
    sums=counts2.set_index("mode").n_frames
    check(sums["main"]==12917 and sums["fd_s1"]==11232,"Pooled comparison mask changed")
    metadata=dict(n_scans=65,n_people=40,training_and_evaluation_share_people=True,
                  annotated_frames=12917,quality_frames=11232,gfp_peak_count=len(peaks),
                  fixed_template_count=4,unique_training_banks=1,seed=model.CONFIG["g1"]["seed"],
                  n_starts=50,converged=int(fit.n_converged),polished=int(fit.n_distinct_solutions),
                  best_weighted_r2=float(fit.objective),equal_subject_training_mass=True,
                  total_training_mass=float(weights.sum()),old_pooled_and_fivefold_mapping_passed=True,
                  validated_n0_units_scans=65,independent_fit_audit=True,previous_method_config=cfg["g1_settings"])
    dump(metadata,PUBLIC/"Pooled_Model_Audit.json")
    dump({str(p):sha(p) for p in paths},PRIVATE/"input_hashes.json")
    print(metadata,flush=True)


if __name__=="__main__":
    run_model()
