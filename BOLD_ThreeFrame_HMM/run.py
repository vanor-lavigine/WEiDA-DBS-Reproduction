"""Fit the three-frame BOLD HMM and export center-TR posterior and transitions."""
import gzip
import json
import os
import sys
from itertools import combinations
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import linear_sum_assignment
from threadpoolctl import threadpool_limits

ROOT = Path(__file__).resolve().parent
WS = Path(os.environ.get("WEIDA_WORKSPACE", ROOT.parents[1])).resolve()
BASE = Path(os.environ.get("WEIDA_PHASE_BASE", WS/"WEiDA-TDE-HMM-Checkout/BOLD_Phase_WEiDA_TDE_HMM"))
os.environ["WEIDA_WORKSPACE"] = os.environ["WEIDA_105_ROOT"] = str(WS)
sys.path[:0] = [str(BASE/"scripts"), str(BASE/"src"), str(BASE/".deps"),
                str(WS/"WEiDA-DBS-V4/V3_BOLD_Microstate_Method_Optimization/scripts")]
import input_data as frozen
from common import CONFIG, G1, MAT, BEH, digest
from features import segments, embed
from vb import train, infer, loglik
from outcomes import metrics, normalize, tests, IDX, ROIS

PRIVATE = ROOT/"private"
OUT = ROOT/"results"


def prepare():
    manifest = pd.read_csv(frozen.FROZEN)
    paths = [frozen.ARCHIVE/"PD_DBS_zcc/derivatives/fmripost"/s/f"{s}_BOLD_AAL1ctx_MNI_basic36_sm6.csv" for s in manifest.scan]
    missing = [str(p) for p in paths if not p.is_file()]
    if missing:
        raise FileNotFoundError("\n".join(missing))
    scans = {s["scan"]: s for s in frozen.load_scans()}
    assert set(scans) == set(IDX.scan_id) and len(scans) == 65
    np.testing.assert_array_equal(json.loads(frozen.HISTORY.read_text(encoding="utf8"))["axis"], ROIS)
    provenance = json.loads((MAT/"private/Input_Provenance.json").read_text())
    assert digest(frozen.FROZEN) == provenance["roi_clock_manifest"]
    assert digest(frozen.AUDIT) == provenance["fd_evidence"]
    with gzip.open(frozen.AUDIT,"rt",encoding="utf8") as stream:
        fd = {s["label"]: s["confounds"]["motion_fd"] for s in json.load(stream)["scans"] if s.get("confounds")}
    scans_bold, audit = [], []
    for i,row in enumerate(IDX.itertuples()):
        s = scans[row.scan_id]
        assert (s["condition"],s["subject"]) == (row.condition,row.subject)
        physical = np.isfinite(s["x"]).all(1)
        real = frozen.transform(s["x"], "F0")
        assert np.array_equal(np.isfinite(real).all(1),physical)
        keep = np.ones(210,bool)
        for t in np.flatnonzero(np.array(fd[row.scan_id],float)>.5):
            keep[max(t-1,0):t+3] = False
        valid = physical & keep
        with np.load(MAT/"private/matrices"/f"{row.scan_id}.npz") as masks:
            np.testing.assert_array_equal(valid,masks["valid"],err_msg=row.scan_id)
            np.testing.assert_array_equal(physical,masks["physical"])
            np.testing.assert_array_equal(np.flatnonzero(valid)+1,masks["original_tr"])
        assert valid.sum()==row.valid_frames, row.scan_id
        runs=list(segments(valid))
        real[~valid]=np.nan
        scans_bold.append(real)
        audit.append(dict(scan_id=row.scan_id,condition=row.condition,physical=int(physical.sum()),
                          valid=int(valid.sum()),segments=sum(hi-lo>=3 for lo,hi in runs),
                          centers=sum(max(hi-lo-2,0) for lo,hi in runs),
                          sha256=s["roi_sha256"],offset=int(np.flatnonzero(physical)[0])))
    raw,lengths,clock=embed(scans_bold,1)
    expected=np.load(BASE/"private/fits/main/input.npz")
    np.testing.assert_array_equal(clock,expected["mapping"],err_msg="Mismatch against frozen phase center clock")
    np.testing.assert_array_equal(lengths,expected["lengths"])
    assert raw.shape==(11323,234) and len(lengths)==242 and sum(a["valid"] for a in audit)==11900
    source=np.asarray(scans_bold)
    for column,lag in enumerate((-1,0,1)):
        np.testing.assert_array_equal(raw[:,78*column:78*(column+1)],source[clock[:,0],clock[:,1]+lag])
    ids=IDX.scan_id.to_numpy()[clock[:,0]]
    pd.DataFrame(dict(scan_id=ids,prev_tr=clock[:,1],center_tr=clock[:,1]+1,
                      next_tr=clock[:,1]+2,segment_id=np.repeat(np.arange(1,len(lengths)+1),lengths))).to_csv(PRIVATE/"windows.csv",index=False)
    audit=pd.DataFrame(audit)
    audit.to_csv(PRIVATE/"input_audit.csv",index=False)
    audit.groupby("condition")[["physical","valid","segments","centers"]].sum().to_csv(OUT/"Cohort.csv")
    mean,sd=raw.mean(0),raw.std(0)
    x=np.ascontiguousarray((raw-mean)/sd)
    lengths=np.asarray(lengths)
    clock=np.asarray(clock)
    np.savez(PRIVATE/"inputs.npz",raw=raw,standardized=x,mean=mean,sd=sd,lengths=lengths,clock=clock)
    return raw,x,lengths,clock,mean,sd


def fit(raw,x,lengths):
    records=[]
    fits={}
    for seed in CONFIG["seeds"]:
        m,h,converged=train(x,lengths,4,seed,CONFIG["max_iter"],CONFIG["convergence_elbo_per_frame"])
        _,g,_,_,path,xi=infer(m,x,lengths,detail=True)
        fo=g.mean(0)
        center=(g.T@raw)/g.sum(0)[:,None]
        cond=np.linalg.cond(m._covars_)
        ok=bool(converged and min(fo)>=CONFIG["min_fraction"] and np.isfinite(cond).all())
        rec=dict(seed=seed,converged=converged,iterations=len(h),elbo=h[-1],free_energy=-h[-1],
                 loglik=loglik(m,x,lengths),eligible=ok,max_condition=max(cond),
                 **{f"FO_S{i+1}":v for i,v in enumerate(fo)})
        records.append(rec)
        file=PRIVATE/f"fit_{seed}.npz"
        np.savez(file,gamma=g,path=path,xi=xi,center=center,mean=m.means_posterior_,cov=m._covars_,
                 start=m.startprob_,transition=m.transmat_,history=h,nu=m.dof_posterior_,beta=m.beta_posterior_)
        fits[seed]=(center[:,78:156],g,fo)
        print(seed,converged,len(h),float(min(fo)),flush=True)
    starts=pd.DataFrame(records)
    starts.to_csv(OUT/"Initializations.csv",index=False)
    matched=[]
    for a,b in combinations(fits,2):
        u,ga,fa=fits[a];v,gb,fb=fits[b]
        corr=np.corrcoef(u,v)[:4,4:]
        pa,pb=linear_sum_assignment(-corr)
        posterior=np.corrcoef(ga.T,gb.T)[:4,4:]
        for i,j in zip(pa,pb):
            matched.append([a,b,i+1,j+1,corr[i,j],posterior[i,j],fa[i],fb[j]])
    table=pd.DataFrame(matched,columns=["a","b","state_a","state_b","center_r","posterior_r","fo_a","fo_b"])
    table.to_csv(OUT/"Seed_Matching.csv",index=False)
    eligible=starts[starts.eligible]
    if eligible.empty: raise RuntimeError("No eligible K4 model")
    tied=eligible[eligible.elbo>=eligible.elbo.max()-1]
    return int(max(tied.seed,key=lambda s:table.loc[(table.a==s)|(table.b==s),"posterior_r"].median()))


def decode(model,clock,lengths):
    states,edges=[],[]
    decoded=PRIVATE/"scans"
    decoded.mkdir(exist_ok=True)
    g,v,xi=(model[key] for key in ("gamma","path","xi"))
    np.testing.assert_allclose(g.sum(1),1,atol=1e-10)
    for i,row in enumerate(IDX.itertuples()):
        mask=clock[:,0]==i
        ts=clock[mask,1]; valid=np.zeros(210,bool); valid[ts]=True
        path=np.full(210,-1);path[ts]=v[mask]
        gamma=np.full((210,4),np.nan);gamma[ts]=g[mask]
        joints=np.zeros((210,4,4));joints[ts]=xi[mask]
        adjacent=valid[:-1]&valid[1:]
        np.testing.assert_allclose(joints[:-1][adjacent].sum(2),gamma[:-1][adjacent],atol=1e-9)
        np.testing.assert_allclose(joints[:-1][adjacent].sum(1),gamma[1:][adjacent],atol=1e-9)
        np.testing.assert_array_equal(joints[np.r_[~adjacent,True]],0)
        measures,soft,hard=metrics(path,gamma,joints,valid)
        assert hard.sum()==adjacent.sum()
        np.testing.assert_allclose(soft.sum(),adjacent.sum(),atol=1e-9)
        sp,hp=normalize(soft),normalize(hard)
        np.savez(decoded/f"{row.scan_id}.npz",tr=np.arange(1,211),valid=valid,gamma=gamma,
                 viterbi=path+1,xi=joints,soft_counts=soft,hard_counts=hard,
                 soft_sources=soft.sum(1),hard_sources=hard.sum(1),soft_P=sp,hard_P=hp)
        for counts,prob in ((soft,sp),(hard,hp)):
            defined=counts.sum(1)>0
            np.testing.assert_allclose(prob[defined].sum(1),1)
            assert np.isnan(prob[~defined]).all()
        ident=dict(subject=row.subject,scan_id=row.scan_id,condition=row.condition)
        for k,fo,dwell,interval,visits in measures:
            states.append(dict(**ident,state=k,FO=fo,Dwell_s=dwell,visits=visits))
        for a,b in np.ndindex(4,4):
            edges.append(dict(**ident,source=a+1,target=b+1,soft=sp[a,b],hard=hp[a,b],hard_n=hard[a,b]))
    st,ed=pd.DataFrame(states),pd.DataFrame(edges)
    assert ed.hard_n.sum()==len(clock)-len(lengths)==11081
    st.to_csv(PRIVATE/"scan_states.csv",index=False)
    ed.to_csv(PRIVATE/"scan_transitions.csv",index=False)
    return st,ed


def run():
    threadpool_limits(3)
    PRIVATE.mkdir(exist_ok=True);OUT.mkdir(exist_ok=True)
    raw,x,lengths,clock,mean,sd=prepare()
    seed=fit(raw,x,lengths)
    model=np.load(PRIVATE/f"fit_{seed}.npz")
    cov=model["cov"]*sd[None,:,None]*sd[None,None,:]
    scale=np.sqrt(np.diagonal(cov,axis1=1,axis2=2))
    corr=cov/(scale[:,:,None]*scale[:,None,:])
    np.linalg.cholesky(cov)
    np.testing.assert_allclose(np.diagonal(corr,axis1=1,axis2=2),1)
    np.savez(OUT/"State_Model.npz",roi=ROIS.astype(str),center=model["center"],cov=cov,corr=corr,
             lag_tr=np.repeat([-1,0,1],78),feature_roi=np.tile(ROIS.astype(str),3),
             standardized_mean=model["mean"],standardized_cov=model["cov"],standardization_mean=mean,
             standardization_sd=sd,initial=model["start"],transition=model["transition"],selected_seed=seed)
    st,ed=decode(model,clock,lengths)
    clinical=BEH/"round6_senior105_window/private/behavior/clinical_pairs.csv"
    assert digest(clinical)==json.loads((MAT/"private/Input_Provenance.json").read_text())["clinical"]
    tests(st,ed,OUT)
    print("Validated",raw.shape,len(lengths),"segments",len(raw)-len(lengths),"opportunities",seed,flush=True)


if __name__=="__main__":
    run()
