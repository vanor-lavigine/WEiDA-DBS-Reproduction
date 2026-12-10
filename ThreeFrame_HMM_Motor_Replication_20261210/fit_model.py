"""Train the frozen three-frame HMM architecture within ONE cohort and atlas."""
import argparse
import hashlib
import json
import os
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import signal
from threadpoolctl import threadpool_limits

ROOT = Path(__file__).resolve().parent
WORK = Path(os.environ.get("HMM_SOURCE_WORKSPACE", ROOT.parent.parent))
REFERENCE = ROOT.parent / "BOLD_Phase_WEiDA_TDE_HMM/src"
sys.path.insert(0, str(REFERENCE))
import features
import vb
import hmmlearn

K = 3
SEED = 260812
BAND = (0.04, 0.07)
ATLAS_SIZE = {"AAL78":78, "Schaefer400":400}
COMMIT = "0347e34031a3d3bc4b7360023d2f6fc05b6583a6"

def file_hash(path):
    with Path(path).open("rb") as f:
        return hashlib.file_digest(f,"sha256").hexdigest()

def check_reference():
    blobs = {"vb.py":"c5e5a15863cb8844c473197fd225c7c625b8c3eb",
             "features.py":"0d88715bb3d839c034a8e03b884d1ba8045f8216"}
    for name,expected in blobs.items():
        data = (REFERENCE/name).read_bytes().replace(b"\r\n",b"\n")
        actual = hashlib.sha1(b"blob "+str(len(data)).encode()+b"\0"+data).hexdigest()
        if actual != expected:
            raise ValueError(f"Source mismatch for {name}")
    if hmmlearn.__version__ != "0.3.3":
        raise ValueError("Expected hmmlearn 0.3.3")

def prepare_frames(table, fd, offset, n, tr):
    if fd.shape != (n,) or not np.isfinite(fd[1:]).all() or np.isinf(fd[0]) or (fd[np.isfinite(fd)]<0).any():
        raise ValueError("FD clock or values invalid")
    if offset<0 or offset+len(table)>n or not np.isfinite(tr) or tr<=0:
        raise ValueError("Invalid physical time axis")
    frames = np.full((n,table.shape[1]),np.nan)
    frames[offset:offset+len(table)] = table
    physical = np.isfinite(frames).all(axis=1)
    if np.any(np.isfinite(frames).any(1) & ~physical):
        raise ValueError("Partial ROI missingness needs a source audit")
    if not physical.any() or np.any(np.ptp(frames[physical],axis=0)==0):
        raise ValueError("Constant or absent BOLD input")
    filtered = np.full_like(frames,np.nan)
    b,a = signal.butter(2,BAND,btype="bandpass",fs=1/tr)
    for lo,hi in features.segments(physical):
        if hi-lo<=12:
            continue
        block = signal.detrend(frames[lo:hi],axis=0)
        block -= block.mean(0)
        filtered[lo:hi] = signal.filtfilt(b,a,block,axis=0,padlen=12)
    for t in np.flatnonzero(fd>.5):
        filtered[max(0,t-1):min(n,t+3)] = np.nan
    return filtered,physical

def hard_counts(center, labels):
    if len(center)!=len(labels) or (np.diff(center)<=0).any() or not np.isin(labels,[1,2,3]).all():
        raise ValueError("Invalid center clock or Viterbi state")
    adjacent = np.diff(center)==1
    pair = K*(labels[:-1][adjacent]-1)+(labels[1:][adjacent]-1)
    return np.bincount(pair,minlength=K*K),int(adjacent.sum())

def fit(cohort,atlas,threads):
    check_reference()
    base = ROOT/cohort
    prv = base/"private"
    scan_file = prv/("scans_"+atlas+".csv")
    roi_file = prv/("rois_"+atlas+".txt")
    roi = roi_file.read_text(encoding="utf-8-sig").splitlines()
    if len(roi)!=len(set(roi)) or len(roi)!=ATLAS_SIZE[atlas]:
        raise ValueError("Wrong atlas axis")
    scans = pd.read_csv(scan_file)
    if scans.empty or scans.scan.duplicated().any() or scans[["scan","subject","condition"]].isna().any().any():
        raise ValueError("Empty or ambiguous scan roster")
    per_scan = []
    hashes = []
    qc = []
    for row in scans.itertuples():
        source = base/row.path
        fd_file = base/row.fd_path
        digest_bold,digest_fd = file_hash(source),file_hash(fd_file)
        for name,value in [("roi_sha256",digest_bold),("fd_sha256",digest_fd)]:
            expected = getattr(row,name,None)
            if isinstance(expected,str) and expected!=value:
                raise ValueError(f"Manifest hash disagrees for {row.scan}, {name}")
        frame = pd.read_csv(source)
        if [x for x in frame.columns if x in roi] != roi:
            raise ValueError(f"ROI order differs in {row.scan}")
        extra=[x for x in frame.columns if x not in roi]
        if extra and (len(extra)!=1 or not np.array_equal(frame[extra[0]],np.arange(len(frame)))):
            raise ValueError(f"Unexpected additional columns in {row.scan}")
        values = frame[roi].to_numpy(float)
        fd = (np.load(fd_file,allow_pickle=False) if fd_file.suffix==".npy" else
              pd.read_csv(fd_file).to_numpy(float).ravel())
        filtered,physical = prepare_frames(values,np.asarray(fd),int(row.offset),int(row.physical_n),float(row.tr))
        valid = np.isfinite(filtered).all(1)
        segments = [hi-lo-2 for lo,hi in features.segments(valid) if hi-lo>=3]
        qc.append(dict(scan=row.scan,subject=row.subject,condition=row.condition,physical=int(physical.sum()),
                       physical_n=int(row.physical_n),fd_flags=int((fd>.5).sum()),valid=int(valid.sum()),
                       segments=len(segments),centers=sum(segments),opportunities=sum(segments)-len(segments)))
        hashes.append(dict(scan=row.scan,roi_sha256=digest_bold,fd_sha256=digest_fd))
        per_scan.append(filtered)
    raw,lengths,clock = features.embed(per_scan,1)
    if sum(x["centers"] for x in qc)!=len(raw) or sum(x["segments"] for x in qc)!=len(lengths):
        raise ValueError("Independent segmentation check failed")
    for index,frames in enumerate(per_scan):
        which = clock[:,0]==index
        mid = clock[which,1]
        for pos,lag in enumerate((-1,0,1)):
            np.testing.assert_array_equal(raw[which,pos*len(roi):(pos+1)*len(roi)],frames[mid+lag])
    del per_scan
    mean,sd = raw.mean(0),raw.std(0)
    if not np.isfinite(sd).all() or (sd==0).any():
        raise ValueError("Standardization failed")
    raw -= mean
    raw /= sd
    x = np.ascontiguousarray(raw)
    private = prv/atlas
    result = base/"results"/atlas
    private.mkdir(parents=True,exist_ok=True)
    result.mkdir(parents=True,exist_ok=True)
    metadata = dict(commit=COMMIT,seed=SEED,k=K,atlas=atlas,cohort=cohort,threads=threads,
                    scans_sha256=file_hash(scan_file),rois_sha256=file_hash(roi_file),
                    feature_sha256=hashlib.sha256(x).hexdigest(),lengths_sha256=hashlib.sha256(lengths).hexdigest())
    pd.DataFrame(hashes).to_csv(private/"input_sha256.csv",index=False)
    qc = pd.DataFrame(qc)
    qc.to_csv(private/"scan_qc.csv",index=False)
    qc.groupby("condition").agg(scans=("scan","size"),subjects=("subject","nunique"),
        physical=("physical","sum"),valid=("valid","sum"),centers=("centers","sum"),
        segments=("segments","sum"),opportunities=("opportunities","sum")).to_csv(result/"scan_summary.csv")
    started = time.monotonic()
    print(cohort,atlas,"input",x.shape,"segments",len(lengths),"training",flush=True)
    model,history,converged = vb.train(x,lengths,K,SEED,150,.0001)
    _,gamma,_,_,path,xi = vb.infer(model,x,lengths,True)
    if np.any(np.diff(history)<-1e-4) or not np.isfinite(history).all():
        raise ValueError("ELBO invalid")
    np.testing.assert_allclose(gamma.sum(1),1,atol=1e-8)
    ends = np.cumsum(lengths)-1
    np.testing.assert_array_equal(xi[ends],0)
    np.testing.assert_allclose(xi.sum(),len(x)-len(lengths),atol=1e-6)
    labels = path.astype(np.int64)+1
    edge_rows=[]
    for index,row in enumerate(scans.itertuples()):
        take = clock[:,0]==index
        counts,den = hard_counts(clock[take,1],labels[take])
        assert counts.sum()==den==qc.iloc[index].opportunities
        for edge,count in enumerate(counts):
            edge_rows.append(dict(scan=row.scan,subject=row.subject,condition=row.condition,
                                  source=edge//K+1,target=edge%K+1,count=int(count),opportunities=den,
                                  occurrence=count/den if den else np.nan))
    df = pd.DataFrame(edge_rows)
    df.to_csv(private/"edge_counts.csv",index=False)
    sums = df[df.opportunities>0].groupby("scan").occurrence.sum()
    np.testing.assert_allclose(sums,1,atol=1e-13)
    # One-based original TRs with the frozen scan order for independent replay.
    archive = private/"model.npz"
    with (private/"model.partial").open("wb") as out:
        np.savez(out,mean=model.means_posterior_,cov=model._covars_,trans=model.transmat_,
                 start=model.startprob_,input_mean=mean,input_sd=sd,roi=np.asarray(roi),
                 scan_names=scans.scan.to_numpy(dtype=str),scan_index=clock[:,0],center_tr=clock[:,1]+1,
                 viterbi=labels.astype(np.uint8),posterior=gamma,lengths=lengths,history=history)
    os.replace(private/"model.partial",archive)
    eig=np.linalg.eigvalsh(model._covars_)
    if eig.min()<=0: raise ValueError("Nonpositive covariance")
    meta = dict(**metadata,n_scans=len(scans),n_subjects=scans.subject.nunique(),n_centers=len(x),
                features=x.shape[1],segments=len(lengths),opportunities=len(x)-len(lengths),
                iterations=len(history),converged=bool(converged),elbo=float(history[-1]),
                cov_condition_numbers=(eig[:,-1]/eig[:,0]).tolist(),posterior_occupancy=gamma.mean(0).tolist(),
                hard_occupancy=(np.bincount(labels,minlength=4)[1:]/len(labels)).tolist(),
                runtime_seconds=round(time.monotonic()-started,2),model_sha256=file_hash(archive))
    (result/"fit.json").write_text(json.dumps(meta,indent=2),encoding="utf8")
    print(cohort,atlas,"completed:",len(history),"iterations, converged",converged,flush=True)

if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("cohort",choices=["GPi","tTiS"])
    parser.add_argument("atlas",choices=ATLAS_SIZE)
    parser.add_argument("--threads",type=int,default=6)
    args=parser.parse_args()
    with threadpool_limits(limits=args.threads):
        fit(args.cohort,args.atlas,args.threads)
