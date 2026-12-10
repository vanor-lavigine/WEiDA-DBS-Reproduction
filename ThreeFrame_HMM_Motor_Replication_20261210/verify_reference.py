"""Replay the published STN test family and the three-frame preprocessing contract."""
import importlib.util
import json
from fractions import Fraction

import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits
from analyze_motor import permutation
from fit_model import WORK,ROOT,REFERENCE,check_reference,hard_counts,prepare_frames

def verify():
    check_reference()
    outer=WORK/"WEiDA-DBS-V4/V3_BOLD_Microstate_Method_Optimization/scripts/input_data.py"
    spec=importlib.util.spec_from_file_location("original_input_data",outer)
    original=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(original)
    rng=np.random.default_rng(44)
    series=rng.normal(size=(210,78))
    series[63:68]=np.nan
    fd=np.zeros(210)
    fd[[0,18,45]]=np.nan,.55,.5
    ref=original.transform(series,"F0")
    ref[17:21]=np.nan
    transformed,_=prepare_frames(series,fd,0,210,2.1)
    np.testing.assert_allclose(transformed,ref,rtol=0,atol=1e-14,equal_nan=True)
    counts,den=hard_counts(np.array([5,6,9,15,16,17]),np.array([3,2,1,1,2,2]))
    assert den==3 and counts.tolist()==[0,1,0,0,1,0,0,1,0]
    assert np.isnan(permutation(np.zeros((10,9)),np.arange(10))).all()
    expected_path=ROOT.parent/"BOLD_HMM_Motor_Transition/results"
    expected=pd.read_csv(expected_path/"ThreeFrame_K3_Hard_Occurrence_Spearman.csv")
    gait=pd.read_csv(expected_path/"ThreeFrame_K3_Gait_MaxAbsRho9.csv")
    clinical=pd.read_csv(WORK/"WEiDA-Behavior-ON-OFF/BOLD_Microstate_Behavior_ON_OFF/round6_senior105_window/private/behavior/clinical_pairs.csv").sort_values("patient_id")
    labels=WORK/"STN-HMM-Reports-Checkout/BOLD_HMM_Optimization_v2/private/ThreeFrame_candidate_labels"
    delta=[]
    for patient in clinical.itertuples():
        visits=[]
        for scan in [patient.off_scan_id,patient.on_scan_id]:
            with np.load(labels/(scan+".npz")) as z:
                valid=z["valid"]
                counts,den=hard_counts(z["tr"][valid],z["viterbi"][valid].astype(int))
            visits.append([Fraction(int(c),den) for c in counts])
        delta.append([float(on-off) for off,on in zip(*visits)])
    x=np.array(delta)
    for name,group in expected.groupby("endpoint"):
        y=(clinical[name+"_off"]-clinical[name+"_on"]).values
        rho,p,adj,maxp=permutation(x,y)
        target=group.sort_values(["source","target"])
        np.testing.assert_allclose(rho,target.rho,rtol=0,atol=1e-12)
        np.testing.assert_allclose(p,target.p_perm,rtol=0,atol=1e-14)
        np.testing.assert_allclose(adj,target.p_holm9,rtol=0,atol=1e-14)
        np.testing.assert_array_equal((x==0).sum(0),target.zero_delta)
        if name=="gait_balance":
            np.testing.assert_allclose(maxp,gait.sort_values(["source","target"]).p_max_abs_rho9,rtol=0,atol=1e-14)
    report=dict(reference_commit="0347e34031a3d3bc4b7360023d2f6fc05b6583a6",replayed_scans=50,
                spearman_rows=len(expected),holm9_rows=len(expected),gait_max_stat_rows=len(gait),
                filter_F0_equivalence=True,fd_threshold_boundaries=True,gap_recount=True,constant_missing=True)
    (ROOT/"reference_verification.json").write_text(json.dumps(report,indent=2))
    print(report)

if __name__=="__main__":
    with threadpool_limits(limits=1):
        verify()
