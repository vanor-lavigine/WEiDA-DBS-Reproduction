"""Read the existing immutable A800 replica over the lab SSH hop. No remote writes."""
from pathlib import Path
from argparse import ArgumentParser
import csv
import io
import os
import json
import hashlib
import subprocess
import tarfile

HERE = Path(__file__).resolve().parent
RAW = HERE / "private/archive"
ARCH = os.environ["GPI_REMOTE_ROOT"]
REMOTE = """
import base64,csv,io,hashlib,json,sys,tarfile,pathlib
base=pathlib.Path(BASE)
out=tarfile.open(fileobj=sys.stdout.buffer,mode='w|gz')
def add(path,data):
    row=tarfile.TarInfo(path)
    row.size=len(data)
    out.addfile(row,io.BytesIO(data))
records=[]
for s in SCANS:
    local=base/'derivatives/fmripost'/s
    frame=base/'derivatives/fmriprep'/s/'func'/(s+'_task-rest_desc-confounds_timeseries.tsv')
    a=local/(s+'_BOLD_AAL1ctx_MNI_basic36_sm6.csv')
    b=local/(s+'_BOLD_schaefer400x7_T1w_basic36_sm6.csv')
    d=dict(scan=s,source=str(base),confounds_path=str(frame),s400_path=str(b),aal_path=str(a))
    records.append(d)
    if a.is_file():
        d['aal_sha256']=hashlib.sha256(a.read_bytes()).hexdigest()
    if b.is_file():
        payload=b.read_bytes()
        d['s400_sha256']=hashlib.sha256(payload).hexdigest()
        if INCLUDE_BOLD: add(s+'.csv',payload)
    if frame.is_file():
        motion=frame.read_bytes()
        d['confounds_sha256']=hashlib.sha256(motion).hexdigest()
        rows=list(csv.DictReader(io.StringIO(motion.decode('utf-8-sig')),delimiter='\t'))
        d['initial_nonsteady']= [i for i,r in enumerate(rows) if any(float(r[col])>0 for col in r if col.startswith('non_steady_state_outlier'))]
        d['fd']=[None if r['framewise_displacement'].strip() in ('n/a','nan','') else float(r['framewise_displacement']) for r in rows]
add('headers.json',json.dumps(records,allow_nan=False).encode())
out.close()
"""

def retrieve(scans,include_bold):
    args=['ssh','-o','BatchMode=yes','-o','StrictHostKeyChecking=yes','-o','ConnectTimeout=12']
    script="BASE="+repr(ARCH)+"\nSCANS="+repr(scans)+"\nINCLUDE_BOLD="+repr(include_bold)+"\n"+REMOTE
    payload=subprocess.check_output(args+[os.environ["HMM_ARCHIVE_HOST"],"python3 -B -"],input=script.encode(),timeout=600)
    with tarfile.open(fileobj=io.BytesIO(payload),mode='r:gz') as archive:
        meta=json.load(archive.extractfile('headers.json'))
        assert [r['scan'] for r in meta]==scans
        if include_bold:
            for row in meta:
                if 's400_sha256' not in row: continue
                s=row['scan']
                data=archive.extractfile(s+'.csv').read()
                if hashlib.sha256(data).hexdigest()!=row['s400_sha256']:
                    raise ValueError('Remote SHA mismatch '+s)
                (RAW/(s+'.csv')).write_bytes(data)
        return meta

if __name__=='__main__':
    parser=ArgumentParser()
    parser.add_argument('--include-bold',action='store_true')
    opt=parser.parse_args()
    roster=Path(os.environ['HMM_SOURCE_WORKSPACE'])/'RelativePhase-Pipeline/reports/gpi_input_audit.csv'
    with roster.open(encoding='utf-8-sig',newline='') as stream:
        scans=[r['scan'] for r in csv.DictReader(stream)]
    assert len(scans)==len(set(scans))==56
    RAW.mkdir(parents=True,exist_ok=True)
    data=retrieve(scans,opt.include_bold)
    (RAW/'headers.json').write_text(json.dumps(data,indent=1,allow_nan=False))
    print('scans',len(data),'confounds',sum('fd' in x for x in data),'s400',sum('s400_sha256' in x for x in data))
