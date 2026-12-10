"""Extract parcel means without moving 4-D images off the read-only derivative mirror."""
import argparse
import base64
import csv
import hashlib
import json
import re
import shlex
import subprocess
import time
import zlib
from pathlib import Path
import os

import numpy as np
import pandas as pd

HERE=Path(__file__).resolve().parent
WS = Path(os.environ["HMM_SOURCE_WORKSPACE"])
PRIVATE=HERE/"private"
OUT=PRIVATE/"s400"
SEG=WS/"RelativePhase-Pipeline/inputs/schaefer/templateflow"
MIRROR=os.environ["TTIS_REMOTE_ROOT"]
INVENTORY=WS/"WEiDA_Independent_20261207/inventory.json"
PILOT=os.environ["TTIS_REFERENCE_SCAN"]
REF=Path(os.environ["TTIS_REFERENCE_CSV"])
REFERENCE=WS/"RelativePhase-Pipeline/reports/ttis_schaefer400_extraction.json"
ATLAS=next(SEG.glob("*400Parcels7Networks_dseg.nii.gz"))
LUT=next(SEG.glob("*400Parcels7Networks_dseg.tsv"))
WORKER=HERE/"prepare_s400_worker.py"
SSH=["ssh","-T","-o","BatchMode=yes","-o","StrictHostKeyChecking=yes","-o","ConnectTimeout=12","-o","ServerAliveInterval=15"]
def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def layout():
    ref=json.loads(REFERENCE.read_text(encoding="utf8"))
    assert sha(ATLAS)==ref["segmentation_sha256"] and sha(LUT)==ref["labels_sha256"]
    labels=pd.read_csv(LUT,sep="\t")
    assert labels["index"].tolist()==list(range(1,401))
    names=[s.removeprefix("7Networks_") for s in labels.name]
    assert len(set(names))==400
    with REF.open(encoding="utf-8-sig",newline="") as fp: assert next(csv.reader(fp))==names
    rows=[]
    records=json.loads(INVENTORY.read_text(encoding="utf8"))["records"]
    for r in records:
        if r["cohort"]!="tIPD": continue
        paths=r["assets"]["denoised"]
        assert len(paths)==1 and "/PD_TI_zcc/" in paths[0]
        local_key=r["key"]
        match=re.fullmatch(r"(sub-\d+)_(active|sham)_run-(\d\d)",local_key)
        assert match and match[1]==r["subject"]
        subject,arm,run=match.groups()
        expected=(f"bids_{arm}/derivatives/fmripost/{subject}/{subject}_task-rest_run-{run}_"
                  "space-MNI152NLin2009cAsym_res-2_desc-preproc_bold_basic36_sm6.nii.gz")
        assert paths[0].endswith("/"+expected)
        rows.append(dict(key=local_key,path=MIRROR+"/"+paths[0].split("/PD_TI_zcc/")[1],
                         n=int(r["frames"]),tr=float(r["tr"])))
    assert len(rows)==len(set(r["key"] for r in rows))==110
    assert all(r["n"]==214 and abs(r["tr"]-2.25)<1e-6 for r in rows)
    return names,rows

def remote(config, py):
    config_src="import json\nCFG=json.loads("+repr(json.dumps(config))+")\n"
    worker=config_src+WORKER.read_text(encoding="utf8")
    cmd="env OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 "+shlex.quote(py)+" -B -u -"
    args=SSH+[os.environ["HMM_ARCHIVE_HOST"],cmd]
    with subprocess.Popen(args,stdin=subprocess.PIPE,stdout=subprocess.PIPE,stderr=None) as proc:
        proc.stdin.write(worker.encode("utf8")); proc.stdin.close()
        for line in proc.stdout:
            yield json.loads(line)
        if proc.wait()!=0: raise RuntimeError("SSH/worker extraction failed")

def pilot_check(matrix, item):
    ref=json.loads(REFERENCE.read_text(encoding="utf8"))
    assert ref["bold_sha256"]==item["bold_sha256"] and tuple(ref["bold_shape"])==tuple(item["header"]["shape"])
    error=float(np.max(np.abs(matrix-pd.read_csv(REF,float_precision="round_trip").to_numpy())))
    np.testing.assert_allclose(matrix,pd.read_csv(REF,float_precision="round_trip").to_numpy(),atol=2e-10,rtol=1e-12)
    return error

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("mode",choices=["inventory","pilot","all","manifest"])
    ap.add_argument("--remote-python",default="/usr/bin/python3")
    ap.add_argument("--workers",type=int,default=6,choices=range(1,13))
    ns=ap.parse_args()
    OUT.mkdir(parents=True,exist_ok=True)
    names,rows=layout()
    if ns.mode=="manifest":
        original=pd.read_csv(PRIVATE/"scans_AAL78.csv")
        keys={row["key"] for row in rows}
        assert set(original.scan)==keys and original.scan.is_unique
        diagnostics=[]
        for idx,r in original.iterrows():
            dest=OUT/(r.scan+".csv")
            meta=json.loads((OUT/(r.scan+".json")).read_text())
            assert sha(dest)==meta["roi_csv_sha256"] and meta["atlas_sha256"]==sha(ATLAS)
            matrix=pd.read_csv(dest,float_precision="round_trip")
            assert matrix.shape==(int(r.physical_n),400) and r.offset==0 and list(matrix.columns)==names
            assert list(meta["header"]["shape"])[-1]==r.physical_n and meta["lookup_sha256"]==sha(LUT)
            assert np.isfinite(matrix.values).all() and np.ptp(matrix.values,axis=0).min()>0
            assert len(meta["counts"])==len(meta["support"])==400
            assert np.all(np.array(meta["counts"])>=meta["support"]) and min(meta["support"])>0
            assert meta["worker_sha256"]==sha(WORKER) and meta["inventory_sha256"]==sha(INVENTORY)
            original.loc[idx,"path"]=str(dest)
            original.loc[idx,"source_sha256"]=meta["bold_sha256"]
            original.loc[idx,"roi_sha256"]=meta["roi_csv_sha256"]
            original.loc[idx,"region_voxel_qc"]=str(OUT/(r.scan+".json"))
            diagnostics.append(dict(scan=r.scan,condition=r.condition,region_voxels_min=min(meta["support"]),
                coverage_min=float(np.min(np.asarray(meta["support"])/meta["counts"])),grid=meta["grid"],
                shape="x".join(str(i) for i in meta["header"]["shape"]),total_bytes=meta["bytes"]))
        (PRIVATE/"rois_Schaefer400.txt").write_text("\n".join(names)+"\n",encoding="utf8")
        pd.DataFrame(diagnostics).to_csv(OUT/"scan_qc.tsv",sep="\t",index=False)
        original.to_csv(PRIVATE/"scans_Schaefer400.csv",index=False)
        print("Verified and wrote",len(original),"rows with 400 ROI labels and scan-aligned clocks.")
        return
    selected=rows
    if ns.mode=="pilot": selected=[r for r in rows if r["key"]==PILOT]
    if ns.mode=="all":
        pilot_meta=json.loads((OUT/(PILOT+".json")).read_text())
        assert pilot_meta["pilot_max_abs_error"]<2e-10
        selected=[]
        for r in rows:
            csvp=OUT/(r["key"]+".csv")
            meta=OUT/(r["key"]+".json")
            if meta.exists() and csvp.exists():
                check=json.loads(meta.read_text())
                if (check["worker_sha256"]==sha(WORKER) and check["source"]==r["path"] and
                    check["atlas_sha256"]==sha(ATLAS) and check["roi_csv_sha256"]==sha(csvp)): continue
            selected.append(r)
    if not selected: return
    config=dict(rows=selected,mirror=MIRROR,mode=ns.mode,
                workers=1 if ns.mode=="pilot" else ns.workers,atlas_sha=sha(ATLAS))
    if ns.mode!="inventory": config["atlas"]=base64.b64encode(ATLAS.read_bytes()).decode()
    expected={r["key"]:r for r in selected}
    started=time.monotonic()
    for done, item in enumerate(remote(config,ns.remote_python),1):
        if ns.mode=="inventory":
            (OUT/"inventory.json").write_text(json.dumps(item,indent=2))
            print("Source mirror:",item["available"],"/",item["referenced"],"4-D images,",
                  len(item["existing_tables"]),"existing Schaefer400 CSVs; Python",item["modules"])
            return
        key=item["key"]; r=expected.pop(key)
        matrix=np.frombuffer(zlib.decompress(base64.b64decode(item.pop("roi_bytes"))),dtype="<f8").reshape(r["n"],400)
        assert np.isfinite(matrix).all() and np.ptp(matrix,axis=0).min()>0
        if key==PILOT: item["pilot_max_abs_error"]=pilot_check(matrix,item)
        csvp=OUT/(key+".csv")
        tmp=csvp.with_suffix(".part")
        with tmp.open("w",encoding="utf8",newline="") as fp:
            csv.writer(fp).writerow(names)
            np.savetxt(fp,matrix,delimiter=",",fmt="%.17g")
        tmp.replace(csvp)
        item.update(source=r["path"],roi_csv_sha256=sha(csvp),atlas_sha256=sha(ATLAS),
                    lookup_sha256=sha(LUT),inventory_sha256=sha(INVENTORY),worker_sha256=sha(WORKER))
        meta=csvp.with_suffix(".json")
        meta.write_text(json.dumps(item,separators=(",",":")),encoding="utf8")
        if done in (1,len(selected)) or done%10==0:
            print(f"{done}/{len(selected)}, elapsed {time.monotonic()-started:.1f} s",flush=True)
    if expected: raise RuntimeError("Incomplete remote extraction")

if __name__=="__main__": main()
