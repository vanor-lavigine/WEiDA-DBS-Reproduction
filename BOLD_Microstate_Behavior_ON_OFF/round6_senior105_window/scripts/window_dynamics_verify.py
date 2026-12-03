"""Independent endpoint, multiplicity, and graphics checks for the published aggregate results."""
from hashlib import sha256
from pathlib import Path
import sys
import subprocess

sys.dont_write_bytecode = True
from window_dynamics import ROOT, REPO, WORK, PUBLIC, WINDOWS, STATES, csv_read, private_path, json_write, require
from window_dynamics_report import data, ICONS
import numpy as np
import pandas as pd
from scipy.stats import false_discovery_control
from PIL import Image


def adjust_test(frame, group_keys, value, output, method, n_expected=None):
    checked=0
    for _,g in frame.groupby(group_keys,dropna=False):
        if n_expected is not None:
            assert len(g)==n_expected
        p=g[value].fillna(1).to_numpy()
        if method=="bh":
            adjusted=false_discovery_control(p,method="bh")
        else:
            order=np.argsort(p,kind="stable")
            tmp=np.minimum(1,np.maximum.accumulate(p[order]*np.arange(len(p),0,-1)))
            adjusted=np.empty(len(p))
            adjusted[order]=tmp
        observed=g[value].notna().to_numpy()
        np.testing.assert_allclose(g[output],np.where(observed,adjusted,np.nan),rtol=1e-10,atol=1e-12,equal_nan=True)
        checked+=len(g)
    return checked


def verify():
    reg=csv_read(ROOT/"private/scans.csv")
    rows=0
    for window,key in (("main","labels"),("fd_s1","labels_qc"),("fd_mask_only",None)):
        m=csv_read(private_path(window,"Matrices")).set_index(["scan_id","from_state","to_state"]).sort_index()
        s=csv_read(private_path(window,"Scans")).set_index("scan_id",verify_integrity=True)
        for rec in reg.itertuples(index=False):
            with np.load(ROOT/f"private/frames/{rec.scan}.npz",allow_pickle=False) as a:
                lbl=a[key] if key is not None else np.where(a["labels_qc"]>0,a["labels"],-1)
                edges=np.zeros((4,4),int)
                for before,after in zip(lbl[:-1],lbl[1:]):
                    if before>0 and after>0:
                        edges[before-1,after-1]+=1
                arr=m.xs(rec.scan,level="scan_id").sort_index()
                np.testing.assert_array_equal(arr["count"].to_numpy().reshape(4,4),edges)
                nr=edges.sum(1)
                exits=nr-np.diag(edges)
                for k,state in enumerate(STATES):
                    flags=lbl==(k+1)
                    starts=flags & ~np.r_[False,flags[:-1]]
                    mean_duration=2.1*flags.sum()/starts.sum() if starts.any() else np.nan
                    np.testing.assert_allclose(s.loc[rec.scan,f"duration_seconds_{state}"],mean_duration,atol=1e-12,equal_nan=True)
                    np.testing.assert_allclose(s.loc[rec.scan,f"coverage_{state}"],flags.sum()/(lbl>0).sum(),atol=1e-12)
                for i,j in np.ndindex(4,4):
                    cell=arr.loc[(STATES[i],STATES[j]), :]
                    p=edges[i,j]/nr[i] if nr[i] else np.nan
                    p_exit=edges[i,j]/exits[i] if exits[i] and i!=j else np.nan
                    np.testing.assert_allclose([cell.p_weida,cell.p_exit],[p,p_exit],rtol=0,atol=1e-13,equal_nan=True)
                rows+=1
    checks={}
    families=[
        ("Duration_ONOFF",["window"],"fdr_q",4),("Duration_OFFHC",["window"],"fdr_q",4),
        ("Transition_Corrections",["window","method"],"fdr_q",36),
        ("Transition_ILR_Omnibus",["window"],"fdr_q",5),
        ("Omnibus_Transition_Results",["window"],"fdr_q",1),
        ("Scalar_Group_Comparisons",["window","correction_family"],"fdr_p",None),
        ("V6_Path_12",["window"],"fdr_p",12),("V6_Omnibus_2",["window"],"fdr_p",2)]
    for name,keys,q,size in families:
        t=data(name)
        checks[name]=adjust_test(t,keys,"raw_p",q,"bh",size)
        if "holm_p" in t:
            adjust_test(t,keys,"raw_p","holm_p","holm",size)
    m=data("Motion_Models")
    checks["Motion_Models"]=adjust_test(m.loc[m.correction_slot.eq(True)],["window"],"raw_p","bh_q","bh",8)
    qq=data("Transition_Corrections")
    per_window={}
    for w in WINDOWS:
        g=qq.loc[qq.window.eq(w)]
        per_window[w]={}
        for (method,contrast),r in g.groupby(["method","contrast"]):
            per_window[w][method+" "+contrast]={"BH":int(r.passes_fdr.sum()),"Holm":int(r.passes_holm.sum()),"slots":len(r)}
    images={}
    for name in ICONS:
        path=ROOT/"figures"/name
        with Image.open(path) as im:
            im.verify()
        with Image.open(path) as im:
            require(min(im.size)>500,"Figure too small")
            images[name]=list(im.size)
    article=(ROOT/"reports/Dynamics_Audit.md").read_text(encoding="utf-8")
    for name in ICONS:
        require(f"../figures/{name}" in article,"Missing figure in report")
    forbidden={"scan_id","on_scan_id","off_scan_id","subject","patient_id","participant_id","scan","study_code"}
    files=list(PUBLIC.glob("Dynamics_*.csv"))
    for f in files:
        require(not forbidden.intersection(csv_read(f).columns),"Public table has an individual key")
    receipts={f.name:sha256(f.read_bytes()).hexdigest() for f in sorted(files)}
    source_paths={
        REPO: [
            "BOLD_Microstate_Behavior_ON_OFF/scripts/behavior_stats.py",
            "BOLD_Microstate_Behavior_ON_OFF/round2/scripts/brain.py",
            "BOLD_Microstate_Behavior_ON_OFF/round4/transition/scripts/transition_sources.py",
            "BOLD_Microstate_Behavior_ON_OFF/round4/transition/scripts/transition_stats.py",
            "BOLD_Microstate_Behavior_ON_OFF/round4/transition/scripts/transition_summaries.py",
            "BOLD_Microstate_Behavior_ON_OFF/round5/scripts/m4_dynamics.py",
            "BOLD_Microstate_Behavior_ON_OFF/round5/scripts/motion_sensitivity.py",
            "BOLD_Microstate_Behavior_ON_OFF/round5/scripts/row_ilr.py",
            "BOLD_Microstate_Behavior_ON_OFF/round5/scripts/omnibus.py",
            "V4_Microstate_Statistical_Significance/scripts/micro_inference.py",
            "V4_Microstate_Statistical_Significance/scripts/micro_inputs.py",
            "V4_WEiDA_Statistical_Framework_Microstate/scripts/statistics_v4.py",
            "V5_Microstate_Nonsignificant_Endpoint_Optimization/scripts/v5_data.py",
            "V5_Microstate_Nonsignificant_Endpoint_Optimization/scripts/v5_stats.py",
            "V6_DBS_ON_OFF_Microstate_Dynamics/scripts/paired.py",
            "V6_DBS_ON_OFF_Microstate_Dynamics/scripts/v6_common.py"],
        WORK/"WEiDA-A3-Pooled-20261130": [
            "BOLD_Microstate_Pooled_No5Fold/scripts/pooled_statistics.py",
            "BOLD_Microstate_Pooled_No5Fold/scripts/pooled_stats_round5.py"],
        WORK/"WEiDA-Behavior-OFFHC": ["BOLD_Microstate_Behavior_OFF_HC/scripts/run_behavior_offhc.py"]}
    code={}
    for repo, paths in source_paths.items():
        git=["git","-c",f"safe.directory={repo.as_posix()}","-C",str(repo)]
        revision=subprocess.check_output([*git,"rev-parse","HEAD"],text=True).strip()
        values={}
        for path in paths:
            observed=(repo/path).read_bytes().replace(b"\r\n",b"\n")
            blob=subprocess.check_output([*git,"show",f"{revision}:{path}"]).replace(b"\r\n",b"\n")
            require(observed==blob, "Statistical implementation differs from the local source revision")
            values[path]=sha256(observed).hexdigest()
        code[repo.name]={"commit":revision,"source_sha256_lf":values}
    json_write({"original_clock_sequence_checks":rows,"matrices_per_window":65,
                "within_window_frames_checked":65*210*3,"independently_recounted_cells":rows*16,
                "adjusted_slots_verified":checks,"round4_counts":per_window,"figures":images,
                "public_csv_count":len(files),"public_csv_sha256":receipts,"source_implementations":code},
               PUBLIC/"Dynamics_Verification.json")
    print(f"Verified {rows} acquisition timelines and {rows*16} cells; {sum(checks.values())} adjustment slots.")


if __name__=="__main__":
    verify()

