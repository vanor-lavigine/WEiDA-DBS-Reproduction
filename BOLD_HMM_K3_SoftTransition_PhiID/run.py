"""Audit -> independent mathematics -> paired pilot -> automatic full run, resumable by block."""
import argparse
from datetime import datetime
import json
import subprocess
import sys
import time
import traceback
import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits

from common import (ROOT, OUT, PRIVATE, CFG, MIS, ATOMS, FROZEN, csv, sha, save_npz,
                    metadata, write_json, roster, clinical)
import restore
from information import (PAIR_IDS, INTEGRATION, observations, hard_weights, batch,
                         historical_lattice, discrete)
from estimate import estimate as historical_estimate

STATUS = OUT/"status.json"
SCHEME = CFG["estimator"]
STAGES = [("hard",.1),("soft",.1),("soft",.05),("soft",.2)]
FEATURES = ["MI_"+s for s in MIS]+["Phi_"+s for s in ATOMS]


def status(stage,**info):
    now = datetime.now().astimezone().isoformat()
    data = dict(stage=stage,updated=now,**info)
    write_json(STATUS,data)
    with (PRIVATE/"run_events.jsonl").open("a",encoding="utf8") as log:
        log.write(json.dumps(data,ensure_ascii=False)+"\n")
    print(stage,info,flush=True)


def concat(rows):
    return {k:np.concatenate([r[k] for r in rows],axis=0) for k in rows[0]}


def safe_batch(z,r,pi,lam,pilot=False):
    try:
        return batch(z,r,pi,lam,pilot)
    except (np.linalg.LinAlgError, ValueError, FloatingPointError) as exc:
        if len(z)>1:
            mid = len(z)//2
            return concat([safe_batch(part,r,pi,lam,pilot) for part in (z[:mid],z[mid:])])
        sizes = {"value":25,"se":25,"difference":25,"min_eig":9,"condition":9}
        if pilot:
            sizes.update(initial=25,initial_se=25,level4096=25)
        failed = {name:np.full((1,k),np.nan) for name,k in sizes.items()}
        return dict(**failed,computed_regularized=np.array([False]),reason=np.array([str(exc)[:48]]),
                    n_points=np.zeros(1,int),lattice_error=np.array([np.nan]),
                    mi_violation_ratio=np.array([np.nan]),se_ratio=np.array([np.nan]))


def math_gate():
    command = [sys.executable,"-B","-X","utf8","-u","test_numerics.py"]
    run = subprocess.run(command,cwd=ROOT,text=True,encoding="utf-8",capture_output=True)
    (OUT/"mathematics.txt").write_text(run.stdout+run.stderr,encoding="utf8")
    run.check_returncode()
    assert "Ran 12 tests" in run.stderr and "OK" in run.stderr


def load_scan(scan):
    with np.load(PRIVATE/"scans"/(scan+".npz")) as file:
        return {key:file[key] for key in file.files}


def input_fingerprint():
    paths = [ROOT/name for name in ("config.yaml","Protocol.md","information.py","mixture.cu","common.py",
             "restore.py","transition.py","run.py","test_numerics.py")]
    paths.extend([PRIVATE/"build/mixture.dll",PRIVATE/"input_sha256.csv",restore.CHECKPOINT])
    import hashlib
    return hashlib.sha256("".join(sha(p) for p in paths).encode()).hexdigest()


def pilot(index,fingerprint):
    pairs = pd.read_csv(OUT/"pilot_roi_mapping.csv")[["index_a","index_b"]].to_numpy()
    records = []
    qc_cells = []
    pilot_file = PRIVATE/"pilot.npz"
    if pilot_file.exists():
        with np.load(pilot_file) as cached:
            if str(cached["fingerprint"])==fingerprint:
                return pd.read_csv(PRIVATE/"pilot.csv",keep_default_na=False,na_values=["NA"])
    pilot_arrays = []
    for k,row in enumerate(index.itertuples()):
        data = load_scan(row.scan_id)
        z = observations(data,pairs)
        hard_r, hard_pi = hard_weights(data)
        states = np.column_stack((data["hard_edge"]//3+1,data["hard_edge"]%3+1))
        historical = [historical_estimate(v,states) for v in z]
        for mode,lam in STAGES:
            r,pi = (hard_r,hard_pi) if mode=="hard" else (data["r"],data["pi"])
            out = safe_batch(z,r,pi,lam,True)
            pilot_arrays.append(out)
            for slot,(a,b) in enumerate(pairs):
                rec = dict(scan=row.scan_id,subject=row.subject,condition=row.condition,
                           pair=slot,roi_a=a,roi_b=b,mode=mode,lambda_cov=lam,
                           historical_OAS=bool(np.isfinite(historical[slot][1]).all()),
                           computed=out["computed_regularized"][slot],reason=out["reason"][slot],
                           final_n=out["n_points"][slot],max_SE=out["se"][slot].max(),
                           ratio=out["se_ratio"][slot],lattice_error=out["lattice_error"][slot],
                           mi_violation_ratio=out["mi_violation_ratio"][slot],
                           change_1024_to_4096=np.abs(out["initial"][slot]-out["level4096"][slot]).max(),
                           change_4096_to_final=np.abs(out["level4096"][slot]-out["value"][slot]).max())
                if rec["computed"]:
                    mi = out["value"][slot,:9].reshape(3,3)
                    np.testing.assert_allclose(mi[1,1],discrete(pi)[-1],atol=1e-11)
                    np.testing.assert_allclose(historical_lattice(mi)[0].ravel(),out["value"][slot,9:],atol=1e-11)
                for col,value in zip(FEATURES,out["value"][slot]):
                    rec[col] = value
                records.append(rec)
                for j in range(9):
                    qc_cells.append(dict(scan=row.scan_id,pair=slot,mode=mode,lambda_cov=lam,
                                  source=j//3+1,target=j%3+1,mass=pi[j],hard_count=data["hard_count"][j],
                                  min_eigen=out["min_eig"][slot,j],condition=out["condition"][slot,j],
                                  status=("zero_mass" if pi[j]==0 else ("ok" if rec["computed"] else rec["reason"]))))
        if (k+1)%10==0:
            status("pilot",scans=k+1,total=50)
    all_rows = pd.DataFrame(records)
    csv(all_rows,PRIVATE/"pilot.csv")
    csv(pd.DataFrame(qc_cells),PRIVATE/"pilot_cell_quality.csv")
    save_npz(pilot_file, fingerprint=fingerprint,features=np.array(FEATURES),**concat(pilot_arrays))
    return all_rows


def coverage(pilot_table):
    rows=[]
    subsets=[("legacy_OAS",pilot_table.query("mode=='hard'"),"historical_OAS")]
    for mode,lam in STAGES:
        subset = pilot_table[(pilot_table["mode"]==mode)&(pilot_table.lambda_cov==lam)]
        subsets.append((f"{mode}_{lam:.2f}",subset,"computed"))
    for name,d,col in subsets:
        assert len(d)==150
        complete = d.groupby("scan")[col].all()
        paired = d.groupby("subject")[col].all()
        rows.append(dict(variant=name,computed_pairs=int(d[col].sum()),scans=int(complete.sum()),
                paired_patients=int(paired.sum()),max_SE=d.max_SE.max() if col=="computed" else np.nan,
                max_ratio=d.ratio.max() if col=="computed" else np.nan,
                max_reconstruction_error=d.lattice_error.max() if col=="computed" else np.nan,
                max_change_1024_4096=d.change_1024_to_4096.max() if col=="computed" else np.nan,
                max_change_4096_final=d.change_4096_to_final.max() if col=="computed" else np.nan))
    table = pd.DataFrame(rows)
    csv(table,OUT/"pilot_coverage.csv")
    assert table.iloc[0].paired_patients==0
    print(table.to_string(index=False),flush=True)
    main = pilot_table[pilot_table.lambda_cov==.1]
    return bool(main.computed.all() and len(main)==300)


def calculate_full(row, fingerprint, mapping):
    scan = row.scan_id
    dest = PRIVATE/"scans"/(scan+"_PhiID.npz")
    if dest.is_file():
        with np.load(dest) as old:
            if str(old["fingerprint"])==fingerprint and old["value"].shape==(3003,25):
                return int(old["computed_regularized"].sum())
    cache = PRIVATE/"chunks"/scan
    cache.mkdir(exist_ok=True)
    data = load_scan(scan)
    partials = []
    step = INTEGRATION["batch_pairs"]
    for lo in range(0,len(PAIR_IDS),step):
        ids = PAIR_IDS[lo:lo+step]
        path = cache / f"block_{lo:04d}.npz"
        block = None
        if path.is_file():
            with np.load(path) as check:
                if str(check["fingerprint"])==fingerprint and np.array_equal(check["pairs"],ids):
                    block = {k:check[k] for k in check.files if k not in ("fingerprint","pairs")}
        if block is None:
            z = observations(data,ids)
            block = safe_batch(z,data["r"],data["pi"],SCHEME["lambda_cov"])
            save_npz(path,fingerprint=fingerprint,pairs=ids,**block)
        partials.append(block)
    out = concat(partials)
    assert out["value"].shape == (3003,25)
    valid = out["computed_regularized"]
    assert np.array_equal(valid,np.isfinite(out["value"]).all(1))
    assert (out["se_ratio"][valid]<=1).all() and (out["mi_violation_ratio"][valid]<=1).all()
    np.testing.assert_allclose(out["value"][valid,9:].sum(1),out["value"][valid,8],atol=1e-10,rtol=0)
    np.testing.assert_allclose(out["value"][valid,4],discrete(data["pi"])[-1],atol=1e-11)
    a,b = PAIR_IDS.T
    matrices = np.full((25,78,78),np.nan)
    matrices[:,a,b] = matrices[:,b,a] = out["value"].T
    assert np.isnan(matrices.diagonal(axis1=1,axis2=2)).all()
    np.testing.assert_array_equal(matrices,matrices.transpose(0,2,1))
    cell_status = np.full((len(a),9),"ok",dtype="U48")
    cell_status[~valid] = out["reason"][~valid,None]
    cell_status[:,data["pi"]==0] = "zero_mass"
    save_npz(dest,**out,fingerprint=fingerprint,pairs=PAIR_IDS,feature_names=np.array(FEATURES),
             roi=mapping,matrices=matrices,low_support=data["low"],pi=data["pi"],
             low_support_mass=data["pi"][data["low"]].sum(),cell_status=cell_status,
             support_quality="low_support" if data["low"].any() else "adequate")
    return int(valid.sum())


def execute():
    started=time.perf_counter()
    meta = metadata("analysis")
    assert restore.CHECKPOINT.exists(), "Run restore.py once to recover and freeze the VB checkpoint"
    restore.main()
    math_gate()
    fingerprint = input_fingerprint()
    index = roster().query("condition!='HC'").reset_index(drop=True)
    assert len(index)==50
    with np.load(FROZEN) as file:
        roi = file["roi"]
    csv(pd.DataFrame(dict(pair_id=np.arange(3003),a=PAIR_IDS[:,0],b=PAIR_IDS[:,1],
                         roi_a=roi[PAIR_IDS[:,0]],roi_b=roi[PAIR_IDS[:,1]])),OUT/"ROI_pairs.csv")
    status("math_passed",tests=12, fingerprint=fingerprint)
    trial = pilot(index,fingerprint)
    if not coverage(trial):
        status("pilot_blocked",reason="See pilot.csv for failure codes")
        return
    status("pilot_passed",main_trials=300,full_pairs=3003)
    count=0
    for n,row in enumerate(index.itertuples(),1):
        count += calculate_full(row,fingerprint,roi)
        status("full",scans=n,computed=count,attempted=n*3003,elapsed_s=round(time.perf_counter()-started,2))
    status("full_complete",computed=count,attempted=150150,fingerprint=fingerprint,
           elapsed_s=round(time.perf_counter()-started,2))


if __name__=="__main__":
    try:
        with threadpool_limits(limits=1):
            execute()
    except Exception as exc:
        (PRIVATE / "last_error.txt").write_text(traceback.format_exc(),encoding="utf8")
        status("error",reason=type(exc).__name__)
        raise
