from pathlib import Path
import json, hashlib, os, sys
import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits
ROOT=Path(__file__).resolve().parent
WS=ROOT.parents[1]
BASE=WS/"WEiDA-TDE-HMM-Checkout/BOLD_Phase_WEiDA_TDE_HMM"
sys.path[:0]=[str(BASE/".deps"),str(BASE/"src")]
import vb
threadpool_limits(1)
MODELS={"SingleFrame":WS/"WEiDA-TDE-HMM-Checkout/BOLD_SingleFrame_HMM","ThreeFrame":WS/"STN-ThreeFrame-Checkout/BOLD_ThreeFrame_HMM"}
IDX=pd.read_csv(BASE/"data_manifest/scans.csv")
ROI=pd.read_csv(BASE/"data_manifest/roi.csv").roi.to_numpy(str)
CLIN=WS/"WEiDA-Behavior-ON-OFF/BOLD_Microstate_Behavior_ON_OFF/round6_senior105_window/private/behavior/clinical_pairs.csv"
NET=WS/"WEiDA-A3-Pooled-20261130/BOLD_Microstate_Mechanistic_Decomposition/results/AAL78_Yeo7_Overlap.csv"
OUT=ROOT/"results";PR=ROOT/"private"
for d in [OUT,PR,ROOT/"reports"]:d.mkdir(exist_ok=True)
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def save(p,**kw):
    tmp=p.with_suffix(".partial.npz");np.savez(tmp,**kw);tmp.replace(p)
def load(m):return np.load(MODELS[m]/"private/inputs.npz")
def splits():
    from sklearn.model_selection import KFold
    groups=[IDX[IDX.condition==cond].subject.unique() for cond in ["OFF","HC"]]
    tests=[list(KFold(5,shuffle=True,random_state=20261209).split(g)) for g in groups]
    return [set(np.concatenate([g[t[f][1]] for g,t in zip(groups,tests)])) for f in range(5)]
def fitfile(m,k,seed,fold=-1):
    return PR/f"{m}_K{k}_seed{seed}_fold{fold}.npz"
