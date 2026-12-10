"""Read-only source paths and fixed feature dictionaries."""
from pathlib import Path
import os, hashlib, json, itertools, datetime, time, sys
import numpy as np
import pandas as pd
import yaml

ROOT=Path(__file__).resolve().parent
REPO=ROOT.parent
WS=Path(os.environ.get('WEIDA_WORKSPACE',REPO.parent))
CFG=yaml.safe_load((ROOT/'config.yaml').read_text(encoding='utf-8'))
BASE=REPO/CFG['baseline']
OLD=BASE/'private'
SRC=BASE/'results'
P=ROOT/'private'
OUT=ROOT/'results'
REP=ROOT/'reports'
FIG=ROOT/'figures'
for path in [P,OUT,REP,FIG,P/'figures']:
    path.mkdir(parents=True,exist_ok=True)
CLIN=WS/'WEiDA-Behavior-ON-OFF/BOLD_Microstate_Behavior_ON_OFF/round6_senior105_window/private/behavior/clinical_pairs.csv'
ROI=WS/'WEiDA-TDE-HMM-Checkout/BOLD_Phase_WEiDA_TDE_HMM/data_manifest/roi.csv'
STAB=REPO/'BOLD_HMM_Optimization_v2/results/Stability_distribution.csv'
def cross(names):
    return [a+'→'+b for a in names for b in names]
AT=cross(CFG['atoms'])
MI=cross(['V','S','VS'])
FEAT=['MI_'+x for x in MI]+['Phi_'+x for x in AT]
END=CFG['endpoints']
GN=['MM','MO','OO','GLOBAL','Specific','CrossSpecific','WithinSpecific','Interaction']
MAIN=['MM','MO','OO','Specific']
CONDS=['OFF','ON']
SEED=CFG['seed']
def check(x,msg):
    if not np.all(x):
        raise ValueError(msg)
def sha(f):
    with Path(f).open('rb') as fp:
        return hashlib.file_digest(fp,'sha256').hexdigest()
def read(f):
    return pd.read_csv(f,float_precision='round_trip',keep_default_na=True)
def csv(v,p):
    pd.DataFrame(v).to_csv(p,index=False,encoding='utf-8-sig',lineterminator='\n',na_rep='NA')
def js(v,p):
    p.write_text(json.dumps(v,ensure_ascii=False,indent=2,allow_nan=False,default=lambda x:x.item())+'\n',encoding='utf-8')
def get(p):
    return json.loads(p.read_text(encoding='utf-8-sig'))
def now():
    return datetime.datetime.now(datetime.timezone(datetime.timedelta(hours=8))).isoformat(timespec='seconds')
def stage(name,start):
    q=P/'times.json'
    d=get(q) if q.exists() else {}
    d[name]={'finished':now(),'seconds':round(time.perf_counter()-start,3)}
    js(d,q)
    print(name,d[name],flush=True)
def masks():
    m=read(OUT/'Motor_ROI_Pair_Mapping.csv').network_group.to_numpy()
    return [m==g for g in GN[:3]]+[np.ones(len(m),bool)]
def lockcheck():
    tab=read(P/'input_sha256.csv')
    check(sha(P/'input_sha256.csv')==get(OUT/'Freeze.json')['inventory_sha256'],'changed manifest')
    for row in tab.itertuples():
        check(sha(WS/row.file)==row.sha256,'changed input '+row.file)
    return len(tab)
