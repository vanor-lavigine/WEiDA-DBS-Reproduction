from pathlib import Path
import hashlib,json,sys,time,os
import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits
threadpool_limits(1)
ROOT=Path(__file__).resolve().parents[1]
WS=ROOT.parents[1]
OUT=ROOT/"outputs"
REP=ROOT/"reports"
for p in [REP,ROOT/"config"]+[OUT/d for d in ["audit","aligned_data","singleframe","threeframe","statistics","surrogate","model_comparison","figures","logs"]]:
    p.mkdir(parents=True,exist_ok=True)
MODELS={"singleframe":"WEiDA-TDE-HMM-Checkout/BOLD_SingleFrame_HMM","threeframe":"STN-ThreeFrame-Checkout/BOLD_ThreeFrame_HMM"}
MAN=WS/"WEiDA-TDE-HMM-Checkout/BOLD_Phase_WEiDA_TDE_HMM/data_manifest"
IDX=pd.read_csv(MAN/"scans.csv")
ROI=pd.read_csv(MAN/"roi.csv").roi.to_numpy(str)
CLIN=WS/"WEiDA-Behavior-ON-OFF/BOLD_Microstate_Behavior_ON_OFF/round6_senior105_window/private/behavior/clinical_pairs.csv"
I,J=np.triu_indices(78,1)
AT=[a+"t"+b for a in "rxys" for b in "rxys"]
NAMES=AT+["Redundancy","Unique","Synergy","Information_Transfer","Total_MI"]
SWAP=[AT.index(a.translate(str.maketrans("xy","yx"))) for a in AT]+list(range(16,21))
CFG=json.loads((ROOT/"config/config.yaml").read_text())
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def dump(p,d):p.write_text(json.dumps(d,ensure_ascii=False,indent=2),encoding="utf8")
def log(n,data):
    import psutil
    dump(OUT/"logs"/f"phase_{n:02}.json",dict(result=data,peak_process_bytes=psutil.Process().memory_info().peak_wset))
    print(n,data,flush=True)
def aligned(scan):return np.load(OUT/"aligned_data"/(scan+".npz"))
def file(m,scan,scope):
    d=OUT/m/(scope if scope in ["global","common"] or scope.startswith("state_") else "transition")
    d.mkdir(exist_ok=True)
    return d/(scan+"_"+scope+".npz")
def atomic(p,**kw):
    t=p.with_suffix(".partial.npz");np.savez_compressed(t,**kw);t.replace(p)
def table(d):return d.to_markdown(index=False,floatfmt=".4g")
