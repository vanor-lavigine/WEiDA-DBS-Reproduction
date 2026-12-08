from pathlib import Path
import hashlib, json, os, sys
ROOT=Path(__file__).resolve().parents[1]
WS=Path(os.environ.get('WEIDA_WORKSPACE', ROOT.parents[1]))
OLD=WS/'WEiDA-A3-Pooled-20261130'
G1=OLD/'BOLD_PhasePair_G1'
MAT=OLD/'BOLD_PhasePair_G1_Matrix'
BEH=WS/'WEiDA-Behavior-ON-OFF/BOLD_Microstate_Behavior_ON_OFF'
OUT=ROOT/'results'
PRIVATE=ROOT/'private'
CONFIG=json.loads((ROOT/'configs/protocol.json').read_text())
sys.path[:0]=[str(ROOT/'src'),str(ROOT/'.deps')]
def digest(path):
    with open(path,'rb') as stream:
        return hashlib.file_digest(stream,'sha256').hexdigest()
def savejson(path, obj):
    path.write_text(json.dumps(obj,indent=2,ensure_ascii=False,allow_nan=False),encoding='utf8')
