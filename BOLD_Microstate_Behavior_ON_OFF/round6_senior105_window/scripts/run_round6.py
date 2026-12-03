"""Execute the isolated 105 rerun, validate it, and fingerprint shareable deliverables."""
import argparse
from datetime import datetime, timezone
from hashlib import sha256
import json
import os
from pathlib import Path
import re
import subprocess
import sys
import platform

sys.dont_write_bytecode = True
ROOT = Path(__file__).resolve().parents[1]
WORKSPACE = ROOT.parents[2]
REPO = ROOT.parents[1]
PRIVATE = ROOT/"private/orchestrator"
INPUT_LOCKS = PRIVATE/"Input_Locks.json"
WORKBOOK = WORKSPACE/"师姐105_去首尾后中间区间.xlsx"
MANIFEST = ROOT/"results/Run_Manifest.json"
STEPS = [
    "a3_window_engine.py",
    "window_dynamics.py",
    "window_dynamics_report.py",
    "window_dynamics_verify.py",
    "window_behavior.py",
    "window_behavior_verify.py",
    "window_boundary_sensitivity.py",
    "window_fs.py",
    "window_weida.py",
    "window_pooled.py",
    "window_pooled_stats.py",
    "window_pooled_report.py",
    "window_reports.py",
]


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def git(cwd, *args):
    cmd=["git","-c",f"safe.directory={cwd.as_posix()}","-C",str(cwd),*args]
    return subprocess.check_output(cmd,encoding="utf-8",stderr=subprocess.STDOUT).strip()


def run_stages():
    env={**os.environ,"PYTHONDONTWRITEBYTECODE":"1","MPLBACKEND":"Agg","MPLCONFIGDIR":str(PRIVATE/"mpl"),
         "NUMBA_CACHE_DIR":str(PRIVATE/"numba"),"GIT_OPTIONAL_LOCKS":"0"}
    for key in ("OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","OMP_NUM_THREADS","NUMEXPR_NUM_THREADS"):
        env[key]="1"
    PRIVATE.mkdir(parents=True,exist_ok=True)
    started=datetime.now(timezone.utc).isoformat()
    history=[]
    for s in STEPS:
        if not (ROOT/"scripts"/s).is_file():
            raise FileNotFoundError(ROOT/"scripts"/s)
        begin=datetime.now(timezone.utc)
        print(f"Running {s}",flush=True)
        log=PRIVATE/(s+".log")
        with log.open("w",encoding="utf-8") as f:
            job=subprocess.run([sys.executable,"-B","-X","utf8",str(ROOT/"scripts"/s)],
                               cwd=ROOT,env=env,stdout=f,stderr=subprocess.STDOUT)
        if job.returncode:
            raise RuntimeError(f"{s} exited {job.returncode}. See the private step log at {log}.")
        history.append(dict(script=s,exit_code=job.returncode,elapsed_s=round((datetime.now(timezone.utc)-begin).total_seconds(),3)))
    (PRIVATE/"stages.json").write_text(json.dumps(dict(started_utc=started,stages=history),indent=2)+"\n",encoding="utf-8")


def inputs_and_bh():
    import numpy as np
    import pandas as pd
    from openpyxl import load_workbook
    from PIL import Image
    from scipy import stats
    from scipy.io import loadmat

    result=ROOT/"results"
    load=lambda n: pd.read_csv(result/(n+".csv"))
    with WORKBOOK.open("rb") as f:
        wb=load_workbook(f,read_only=True,data_only=True)
        rows=list(wb["中间区间"].values)
        wb.close()
    assert rows[0]==("扫描 ID","原始起始帧","原始结束帧")
    sheet=pd.DataFrame(rows[1:],columns=["author_scan_id","begin","end"]).set_index("author_scan_id",verify_integrity=True)
    roster=pd.read_csv(ROOT/"private/scans.csv").set_index("author_scan_id",verify_integrity=True)
    assert len(sheet)==len(roster)==65 and set(sheet.index)==set(roster.index)
    assert roster.groupby("condition").size().to_dict()=={"HC":15,"OFF":25,"ON":25} and roster.groupby("subject").fold.nunique().eq(1).all()
    np.testing.assert_array_equal(sheet.loc[roster.index,["begin","end"]],roster[["raw_start","raw_end"]])
    matpath=WORKSPACE/"WEiDA_105_作者全流程_20261201/imaging/author105_dbs.mat"
    source=loadmat(matpath,variable_names=["IDX","Time_all","TR"])
    manifest=pd.read_csv(WORKSPACE/"WEiDA_105_作者全流程_20261201/imaging/input_manifest_dbs.csv")
    use=[]
    for i,r in enumerate(manifest.itertuples(),1):
        subject=roster.loc[r.scan]
        assert {1:"HC",2:"OFF",3:"ON"}[r.condition]==subject.condition
        w=source["IDX"].ravel()[source["Time_all"][0]==i]
        edges=np.flatnonzero(np.diff(w))
        a,b=edges[0]+2+r.source_index_zero_based_start,edges[-1]+1+r.source_index_zero_based_start
        assert (a,b)==tuple(sheet.loc[r.scan])
        ix=np.arange(a-1,b)
        with np.load(ROOT/"private/frames"/(subject.scan+".npz"),allow_pickle=False) as z:
            labels,quality=z["labels"],z["labels_qc"]
            np.testing.assert_array_equal(ix,np.flatnonzero(labels>0))
            expected=np.zeros(210,dtype=bool)
            expected[ix]=True
            bad=np.flatnonzero(z["fd"]>.50)
            for shift in (-1,0,1,2):
                idx=bad+shift
                expected[idx[(idx>=0)&(idx<210)]]=False
            np.testing.assert_array_equal(expected,quality>0)
            assert labels.shape==quality.shape==(210,) and z["bold"].shape==(210,78)
            use.append([len(ix),int(np.sum(quality>0))])
    np.testing.assert_array_equal(np.sum(use,axis=0),[12917,11232])
    def family(frame,pfield,qfield,keys,n):
        groups=frame.groupby(keys,dropna=False) if keys else [(None,frame)]
        count=0
        for _,part in groups:
            assert len(part)==n
            v=part[pfield].fillna(1).to_numpy(float)
            q=stats.false_discovery_control(v)
            present=part[qfield].notna()
            np.testing.assert_allclose(part.loc[present,qfield],q[present],rtol=1e-10,atol=5e-13)
            count+=len(part)
        return count
    fs=load("FS_Joint_BH8")
    rows=family(fs,"raw_p","bh8_q",["window"],8)
    rows+=family(load("FS_Dispersion_BH4"),"raw_p","bh_fdr_q",["window"],4)
    rows+=family(load("Behavior_Duration_Motor"),"raw_p","fdr_q",["sample"],20)
    rows+=family(load("Behavior_OFF_Symptom_Duration"),"raw_p","fdr_q",["sample"],20)
    rows+=family(load("Behavior_Coverage_Motor"),"raw_p","fdr_q",["sample","analysis"],20)
    rows+=family(load("Behavior_Transition_Motor"),"raw_p","fdr_q",["sample","scale"],80)
    w_cl=load("WEiDA_Clinical_Table_S4")
    rows+=family(w_cl,"raw_p","author_bh5_q",["predictor"],5)
    rows+=family(w_cl,"raw_p","joint_bh100_q",[],100)
    primary=load("Dynamics_Duration_ONOFF").set_index(["window","endpoint"])
    independent=load("Dynamics_Duration_OFFHC").set_index(["window","state"])
    for key,variant in (("main","excel_refit"),("fd_s1","excel_refit_fd")):
        others=load("Boundaries_State_Effects").query("variant==@variant and family=='duration'")
        for t in others.itertuples():
            s=f"M{t.endpoint}"
            if t.contrast=="ON-OFF":
                row=primary.loc[(key,s)]
                np.testing.assert_allclose([row.mean_change,row.raw_p,row.fdr_q],[t.difference,t.raw_p,t.q_within_contrast],atol=1e-11)
            if t.contrast=="OFF-HC":
                row=independent.loc[(key,s)]
                np.testing.assert_allclose([row.effect_s,row.raw_p,row.fdr_q],[t.difference,t.raw_p,t.q_within_contrast],atol=1e-11)
    fs_detail=load("FS_ON_OFF")
    for t in fs_detail.itertuples():
        np.testing.assert_allclose(t.effect,t.delta_within_mean-t.delta_between_mean,atol=1e-12)
    # Check links used by the delivered reports and integrity of every shared PNG.
    public_files=[*sorted((ROOT/"reports").glob("*.md")),ROOT/"ANALYSIS_PLAN.md"]
    ref_count=0
    for doc in public_files:
        for target in re.findall(r"\]\(([^)\n]+)\)",doc.read_text(encoding="utf-8-sig")):
            if target.startswith(("https://","http://","#")):
                continue
            dst=(doc.parent/target.split("#")[0].strip("<>")).resolve()
            if dst!=MANIFEST.resolve() and not dst.exists():
                raise AssertionError(f"Broken reference in {doc.name}: {target}")
            ref_count+=1
    imgs=sorted((ROOT/"figures").glob("*.png"))+sorted(result.glob("*.png"))
    for img in imgs:
        with Image.open(img) as im:
            assert im.width>=450 and im.height>=250
            im.verify()
    private_patterns=re.compile(r"\bsub-(?:STNon|STNoff|HC)\d+\b|(?:[A-Za-z]:[\\/](?:Users|NIT)[\\/])",re.I)
    for folder in (result,ROOT/"reports"):
        for f in folder.glob("*"):
            if f.suffix.lower() in (".csv",".json",".md") and f!=MANIFEST:
                if private_patterns.search(f.read_text(encoding="utf-8-sig")):
                    raise RuntimeError(f"Scan key or private absolute path in public output {f.name}")
    return dict(real_scan_count=len(sheet),participant_pairs=25,healthy_controls=15,excel_frames=12917,
                fd_retained_frames=11232,excel_matlab_endpoint_matches=65,independent_BH_slots_checked=rows,
                independent_duration_contrast_rows_checked=16,report_file_links_checked=ref_count,
                verified_pngs=len(imgs))


def evidence():
    import numpy,scipy,pandas,numba,matplotlib
    check=inputs_and_bh()
    source_locks={}
    search={"WEiDA-FS-ON-OFF":"BOLD_Microstate_FS_ON_OFF","WEiDA-FS-OFF-HC":"BOLD_Microstate_FS_OFF_HC",
            "WEiDA-Behavior-OFFHC":"BOLD_Microstate_Behavior_OFF_HC",
            "WEiDA-A3-Pooled-20261130":"BOLD_Microstate_Pooled_No5Fold"}
    for worktree,module in search.items():
        repo=WORKSPACE/worktree
        root=repo/module
        source_locks[module]=dict(commit=git(repo,"rev-parse","HEAD"),
                                  computation_sha256={f.relative_to(root).as_posix():digest(f)
                                  for place in [root/"scripts",root/"configs"] for f in sorted(place.glob("*"))
                                  if f.is_file() and f.suffix in (".py",".json")})
    files={}
    for relative in ("configs","scripts","reports","results","figures"):
        for f in sorted((ROOT/relative).glob("*")):
            if f.is_file() and f!=MANIFEST and f.suffix in (".py",".json",".csv",".md",".png",".txt"):
                files[f.relative_to(ROOT).as_posix()]=digest(f)
    files["ANALYSIS_PLAN.md"]=digest(ROOT/"ANALYSIS_PLAN.md")
    private_receipts={}
    for f in sorted((ROOT/"private").rglob("*")):
        if f.is_file() and (f.name.lower().endswith("hashes.json") or f.name=="Frame_SHA256.json"):
            private_receipts[f.relative_to(ROOT).as_posix()]=digest(f)
    # Publishing this round does not change the upstream analysis revision.
    round_path = ROOT.relative_to(REPO).as_posix()
    source_commit = git(REPO, "log", "-1", "--format=%H", "--", ".", f":(exclude){round_path}/**")
    private_locks = dict(workbook_sha256=digest(WORKBOOK), private_receipt_hashes=private_receipts)
    public = dict(source_branch=git(REPO,"branch","--show-current"),source_commit=source_commit,
                validation=check,public_files_sha256=files,
                dependency_sources=source_locks,versions=dict(python=platform.python_version(),numpy=numpy.__version__,
                scipy=scipy.__version__,pandas=pandas.__version__,numba=numba.__version__,matplotlib=matplotlib.__version__),
                statistical_scope="Historical family per contrast/window/protocol, without combining all exploratory runs.",
                key_random_seeds=dict(G1=961407,FS_paired=20261127,FS_independent=7261126,
                omnibus_and_round5=20261127,clinical_R1=20261127,WEiDA_same_frame=20261201,
                WEiDA_boundaries=20261202,WEiDA_expression=20261203))
    return public, private_locks


def write_evidence(path, data):
    tmp = path.with_suffix(".pending")
    tmp.write_text(json.dumps(data, indent=2, ensure_ascii=False, allow_nan=False) + "\n", encoding="utf-8")
    tmp.replace(path)


def main():
    args=argparse.ArgumentParser(description=__doc__)
    args.add_argument("--verify-only",action="store_true")
    cmd=args.parse_args()
    if not cmd.verify_only:
        run_stages()
    data, private_locks=evidence()
    if cmd.verify_only:
        recorded=json.loads(MANIFEST.read_text(encoding="utf-8"))
        for key in ("source_commit","validation","public_files_sha256","dependency_sources"):
            if recorded[key]!=data[key]:
                raise RuntimeError(f"Evidence changed in {key}.")
        if json.loads(INPUT_LOCKS.read_text(encoding="utf-8")) != private_locks:
            raise RuntimeError("A source workbook or a private input receipt changed.")
        print("Verified the saved numerical results, source/workbook locks, reports, figures and file fingerprints.")
    else:
        data["executed_utc"]=datetime.now(timezone.utc).isoformat()
        data["run_stages"]=[{"entry":s,"exit_code":0} for s in STEPS]
        write_evidence(INPUT_LOCKS, private_locks)
        write_evidence(MANIFEST, data)
        print(json.dumps(data["validation"],ensure_ascii=False))


if __name__=="__main__":
    main()

