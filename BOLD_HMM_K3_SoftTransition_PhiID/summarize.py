"""Common-pair cohort analysis. Individual records stay in the ignored private directory."""
from collections import Counter
import json
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from threadpoolctl import threadpool_limits
from common import (PRIVATE, OUT, CFG, FROZEN, ATOMS, MIS, EDGES, roster, clinical, csv, metadata,
                    sha, write_json, association, improvements)
from information import PAIR_IDS, invert, discrete, tolerance
from run import input_fingerprint, FEATURES


def compare(name, reference, alternative, blocks, pair="all"):
    """Scan values and within-patient ON-OFF ranks; no outcome or p-value selection."""
    d0 = reference[blocks[0]] - reference[blocks[1]]
    d1 = alternative[blocks[0]] - alternative[blocks[1]]
    rows = []
    for j, feature in enumerate(ATOMS):
        const = np.ptp(d0[:,j])==0 or np.ptp(d1[:,j])==0
        difference = d1[:,j]-d0[:,j]
        rows.append(dict(comparison=name,pair=pair,feature=feature,n=len(d0),
              mean_abs_base=np.abs(reference[:,j]).mean(),mean_abs_alt=np.abs(alternative[:,j]).mean(),
              mean_abs_scan_change=np.abs(reference[:,j]-alternative[:,j]).mean(),
              base_delta=d0[:,j].mean(),alt_delta=d1[:,j].mean(),
              mean_abs_patient_delta_change=np.abs(difference).mean(),
              max_abs_patient_delta_change=np.abs(difference).max(),
              rho_delta=np.nan if const else spearmanr(d0[:,j],d1[:,j]).statistic,
              status="constant_delta" if const else "ok"))
    return rows


def sensitivity(index,blocks):
    trial = pd.read_csv(PRIVATE/"pilot.csv",float_precision="round_trip")
    with np.load(PRIVATE/"pilot.npz") as z:
        np.testing.assert_allclose(trial[FEATURES],z["value"],atol=1e-13)
        initial = z["initial"][:,9:]
        level = z["level4096"][:,9:]
    selections = {}
    for mode,lam in [("hard",.10),("soft",.10),("soft",.05),("soft",.20)]:
        subset = trial[(trial["mode"]==mode)&(trial.lambda_cov==lam)]
        assert list(subset.scan) == list(np.repeat(index.scan_id,3))
        arr = subset[FEATURES[9:]].to_numpy().reshape(len(index),3,16)
        selections[f"{mode}_{lam:.2f}"] = arr
        if mode=="soft" and lam==.10:
            selections["1024"] = initial[subset.index].reshape(len(index),3,16)
            selections["4096"] = level[subset.index].reshape(len(index),3,16)
    base = selections.pop("soft_0.10")
    output=[]
    for name,other in selections.items():
        for k in range(3):
            if np.isfinite(other[:,k]).all():
                output.extend(compare(name,base[:,k],other[:,k],blocks,str(k)))
        if np.isfinite(other).all():
            output.extend(compare(name,base.mean(1),other.mean(1),blocks,"pilot_mean"))
    table = pd.DataFrame(output)
    csv(table,OUT/"pilot_sensitivity.csv")
    return table


def read_full(index,fingerprint):
    arrays,mask,errors,fine,fine_mask = [],[],[],[],[]
    diagnostics = []
    points=Counter()
    reasons=Counter()
    precision_n=Counter()
    minimum=np.inf
    max_cond=0.
    max_recon=0.
    max_ratio=0.
    max_violation=0.
    delta_4096=[]
    full_files=[]
    roi = np.load(FROZEN)["roi"]
    for row in index.itertuples():
        path = PRIVATE/"scans"/(row.scan_id+"_PhiID.npz")
        high = PRIVATE/"precision"/(row.scan_id+".npz")
        full_files.append(dict(scan=row.scan_id,full_sha256=sha(path),precision_sha256=sha(high)))
        with np.load(path) as f, np.load(high) as g:
            assert str(f["fingerprint"]) == str(g["fingerprint"]) == fingerprint
            np.testing.assert_array_equal(f["pairs"],PAIR_IDS)
            np.testing.assert_array_equal(f["roi"],roi)
            np.testing.assert_array_equal(f["feature_names"],FEATURES)
            valid=f["computed_regularized"]
            keep=g["computed_regularized"]
            val=f["value"]
            assert val.shape==(3003,25) and np.isfinite(val[valid]).all()
            np.testing.assert_array_equal(valid,np.isfinite(val).all(1))
            assert (f["se"][valid] <= tolerance(val[valid])).all()
            assert (g["se"][keep] <= tolerance(g["value"][keep])).all()
            assert (g["n_points"][keep]>=4096).all()
            cells=f["pi"]>0
            if np.any(valid):
                check=val[valid]
                atoms,recon=invert(check[:,:9].reshape(-1,3,3))
                np.testing.assert_allclose(atoms.reshape(-1,16),check[:,9:],atol=1e-11,rtol=0)
                np.testing.assert_allclose(check[:,4],discrete(f["pi"])[-1],atol=1e-11,rtol=0)
                max_recon=max(max_recon,float(recon.max()))
                min_eig=float(f["min_eig"][valid][:,cells].min())
                cond=float(f["condition"][valid][:,cells].max())
                assert min_eig>0 and np.isfinite(cond)
                assert (f["cell_status"][valid][:,cells]=="ok").all()
                minimum=min(minimum,min_eig)
                max_cond=max(max_cond,cond)
                max_ratio=max(max_ratio,float(f["se_ratio"][valid].max()))
                max_violation=max(max_violation,float(f["mi_violation_ratio"][valid].max()))
            matrices=f["matrices"]
            np.testing.assert_array_equal(matrices,matrices.transpose(0,2,1))
            np.testing.assert_array_equal(matrices[:,PAIR_IDS[:,0],PAIR_IDS[:,1]].T,val)
            assert np.isnan(matrices.diagonal(axis1=1,axis2=2)).all()
            arrays.append(val)
            mask.append(valid)
            fine.append(g["value"])
            fine_mask.append(keep)
            errors.append(f["se"])
            points.update(int(x) for x in f["n_points"])
            precision_n.update(int(x) for x in g["n_points"])
            reasons.update(str(x) for x in f["reason"][~valid])
            diagnostics.append(dict(scan=row.scan_id,subject=row.subject,condition=row.condition,
                       computed_pairs=int(valid.sum()),complete=bool(valid.all()),support_quality=str(f["support_quality"]),
                       low_support_mass=float(f["low_support_mass"]),low_cells=int(f["low_support"].sum()),
                       converged_high=int(keep.sum()),min_eig=min_eig if valid.any() else np.nan,
                       max_cond=cond if valid.any() else np.nan))
    csv(pd.DataFrame(full_files),PRIVATE/"scan_archive_hashes.csv")
    scan_info=pd.DataFrame(diagnostics)
    csv(scan_info,PRIVATE/"phi_scan_quality.csv")
    values=np.stack(arrays)
    se=np.stack(errors)
    valid=np.stack(mask)
    high=np.stack(fine)
    check_mask=np.stack(fine_mask)
    good=valid & check_mask
    precision=[]
    for j,col in enumerate(FEATURES):
        err=se[:,:,j][valid]
        diff=np.abs(values[:,:,j]-high[:,:,j])[good]
        precision.append(dict(feature=col,computed=len(err),median_SE=np.median(err),p95_SE=np.quantile(err,.95),
                max_SE=err.max(),check_n=len(diff),p95_abs_refined_difference=np.quantile(diff,.95),
                max_abs_refined_difference=diff.max(),mean_abs_estimate=np.abs(values[:,:,j][valid]).mean(),
                negative_count=int((values[:,:,j][valid]<0).sum())))
    csv(pd.DataFrame(precision),OUT/"numerical_accuracy.csv")
    qc=dict(computed=int(valid.sum()),complete_scans=int(valid.all(1).sum()),
            complete_patients=int(scan_info.groupby("subject").complete.all().sum()),
            expected=50*3003,status_reasons=dict(reasons),all_cells_adequate_scans=int((scan_info.low_cells==0).sum()),
            min_cov_eigenvalue=minimum,max_cov_condition=max_cond,max_lattice_error=max_recon,
            max_SE_ratio=max_ratio,max_MI_violation_ratio=max_violation,max_numerical_SE=float(se[valid].max()),
            counts_by_points=dict(sorted(points.items())),high_counts_by_points=dict(sorted(precision_n.items())),
            high_accepted=int(check_mask.sum()),matrix_count=25*len(index),negative_atoms=int((values[:,:,9:]<0).sum()))
    return values,valid,high,check_mask,qc


def main():
    metadata("cohort")
    fingerprint=input_fingerprint()
    for filename in ["status.json","precision_status.json"]:
        assert json.loads((OUT/filename).read_text())["fingerprint"]==fingerprint
    index=roster().query("condition!='HC'").reset_index(drop=True)
    c=clinical()
    ids=index.set_index("scan_id").index
    blocks=[ids.get_indexer(c[k+"_scan_id"]) for k in ("on","off")]
    assert set(np.r_[*blocks])==set(range(50))
    pil=sensitivity(index,blocks)
    values,valid,high,check,qc=read_full(index,fingerprint)
    on,off=blocks
    include=(valid[on]&valid[off]).any(axis=1)
    a,b=on[include],off[include]
    use=np.r_[a,b]
    common=valid[use].all(axis=0) if len(use) else np.zeros(len(PAIR_IDS),bool)
    qc.update(included_patients=int(include.sum()),common_pairs=int(common.sum()),common_coverage=float(common.mean()))
    write_json(OUT/"phi_qc.json",qc)
    included=c[["patient_id","on_scan_id","off_scan_id"]].copy()
    included["included"]=include
    included["valid_intersection"]=(valid[on]&valid[off]).sum(1)
    csv(included,PRIVATE/"included_patients.csv")
    maps=pd.read_csv(OUT/"ROI_pairs.csv")
    maps["common"]=common
    csv(maps,OUT/"common_pairs.csv")
    if not common.any():
        raise ValueError("empty_common_pair_intersection")
    # Every subject mean uses exactly the same ROI pairs, with equal pair weights.
    avg=values[:,common,:].mean(1)
    assert np.isfinite(avg[use]).all()
    delta=avg[a,9:]-avg[b,9:]
    all_scans=pd.concat([index[["scan_id","subject","condition"]],pd.DataFrame(avg,columns=FEATURES)],axis=1)
    csv(all_scans,PRIVATE/"scan_brain_means.csv")
    fine_common = common&check[use].all(0)
    if fine_common.any():
        base=values[:,fine_common,9:].mean(1)
        refined=high[:,fine_common,9:].mean(1)
        extra=compare("refined_4096_min",base,refined,(a,b))
        csv(pd.DataFrame(extra),OUT/"precision_patient_ranks.csv")
    transition=pd.read_csv(PRIVATE/"patient_changes.csv",float_precision="round_trip")
    np.testing.assert_array_equal(transition.patient_id,c.patient_id)
    features=c.loc[include,["patient_id","on_scan_id","off_scan_id"]].reset_index(drop=True)
    features[ATOMS]=delta
    features["delta_F32"]=transition.loc[include,"soft_S3→S2"].to_numpy()
    ys=improvements(c[include],CFG["statistics"]["phi_endpoints"])
    for name,score in ys.items():
        features[name]=score
    csv(features,PRIVATE/"paired_phi_deltas.csv")
    motor=association(delta,ATOMS,ys,"motor")
    state=association(delta,ATOMS,{"delta_F32":features.delta_F32},"state")
    csv(motor,OUT/"phi_motor_32.csv")
    csv(state,OUT/"phi_state_16.csv")
    summary=pd.DataFrame(dict(atom=ATOMS,n=len(a),mean_ON=avg[a,9:].mean(0),mean_OFF=avg[b,9:].mean(0),
             mean_delta=delta.mean(0),median_delta=np.median(delta,axis=0),sd_delta=delta.std(0,ddof=1)))
    csv(summary,OUT/"atom_means.csv")
    mi=pd.DataFrame(dict(MI=MIS,ON=avg[a,:9].mean(0),OFF=avg[b,:9].mean(0),delta=(avg[a,:9]-avg[b,:9]).mean(0)))
    csv(mi,OUT/"mi_means.csv")
    np.testing.assert_allclose(summary.mean_delta.sum(),mi.delta.iloc[-1],atol=1e-10)
    print(json.dumps(qc,ensure_ascii=False))
    print("Motor, corrected:",motor[motor.holm16<.05].to_string(index=False))
    print("State, corrected:",state[state.holm16<.05].to_string(index=False))
    print("Numerical ranks",pd.read_csv(OUT/"precision_patient_ranks.csv").rho_delta.describe().to_dict())
    print(pil[pil.pair=="pilot_mean"].groupby("comparison").rho_delta.agg(["min","median","max"]).to_string())


if __name__=="__main__":
    with threadpool_limits(limits=1):
        main()
