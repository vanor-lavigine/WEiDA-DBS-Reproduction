"""Independent read-back of the saved analyses, statistics and report links."""
from datetime import datetime
import json
import re
from fractions import Fraction

import numpy as np
import pandas as pd
from PIL import Image
from scipy.stats import rankdata
from statsmodels.stats.multitest import multipletests
from threadpoolctl import threadpool_limits
from common import (ROOT, WS, PRIVATE, OUT, FIG, REPORT, THREE, ATOMS, EDGES, CFG,
                    metadata, csv, write_json, sha, git, clinical, roster)
from run import input_fingerprint


def read(path):
    return pd.read_csv(path, float_precision="round_trip")


def verify_tests(data, x, features, targets, global_holm):
    assert len(data)==len(features)*len(targets)
    r = np.random.default_rng(20261209).random((9999,25)).argsort(axis=1)
    ranks = rankdata(x,axis=0,method="average")
    ranks -= ranks.mean(axis=0)
    expected = []
    for name, scores in targets.items():
        b = rankdata(scores,method="average")
        b -= b.mean()
        obs = np.array([np.corrcoef(col,b)[0,1] for col in ranks.T])
        denom = np.sqrt((b*b).sum()*(ranks*ranks).sum(0))
        null = (b[r]@ranks)/denom
        p = (np.count_nonzero(np.abs(null)>=np.abs(obs)-1e-12,axis=0)+1)/10000
        subset = data[data.endpoint==name]
        np.testing.assert_array_equal(subset.feature,features)
        np.testing.assert_allclose(subset.rho,obs,atol=1e-13,rtol=0)
        np.testing.assert_allclose(subset.p_perm,p,atol=1e-13,rtol=0)
        q=multipletests(p,method="holm")[1]
        np.testing.assert_allclose(subset["holm"+str(len(features))],q,atol=1e-13,rtol=0)
        expected.extend(p)
    if global_holm:
        np.testing.assert_allclose(data["holm"+str(len(data))],multipletests(expected,method="holm")[1],
                                   atol=1e-13,rtol=0)


def main():
    version=metadata("final")
    entries=read(PRIVATE/"input_sha256.csv")
    for rec in entries.itertuples():
        assert sha(WS/rec.file)==rec.sha256,rec.file
    fingerprint=input_fingerprint()
    assert fingerprint==json.loads((OUT/"status.json").read_text())["fingerprint"]
    with np.load(PRIVATE/"complete_vb_posterior.npz") as saved:
        gamma=saved["gamma"]
        xi=saved["xi"]
        clock=saved["clock"]
        path=saved["path"]
        ends=np.cumsum(saved["lengths"])-1
        assert len(ends)==242 and (xi[ends]==0).all()
        valid=np.delete(np.arange(len(xi)),ends)
        assert len(valid)==11081
        np.testing.assert_array_equal(clock[valid]+[0,1],clock[valid+1])
        np.testing.assert_allclose(xi[valid].sum(1),gamma[valid+1],atol=1e-8,rtol=0)
        np.testing.assert_allclose(xi[valid].sum(2),gamma[valid],atol=1e-8,rtol=0)
        np.testing.assert_allclose(xi[valid].sum((1,2)),1,atol=1e-8,rtol=0)
    with np.load(THREE/"inputs.npz") as data:
        center=data["raw"][:,78:156]
    rates=read(PRIVATE/"scan_transitions.csv")
    archives=read(PRIVATE/"scan_archive_hashes.csv").set_index("scan")
    subjects=clinical()
    hard,soft,means={},{},{}
    traces=read(PRIVATE/"time_pairs.csv")
    full=0
    nmat=0
    for i,row in roster().iterrows():
        if row.condition=="HC":
            continue
        scan=row.scan_id
        ix=valid[clock[valid,0]==i]
        np.testing.assert_array_equal(traces.loc[traces.scan==scan,"embedding_row_0"],ix)
        f=rates[rates.scan==scan]
        np.testing.assert_array_equal(f.edge,EDGES)
        h=np.zeros((3,3),int)
        np.add.at(h,(path[ix],path[ix+1]),1)
        hard[scan]=[Fraction(int(q),len(ix)) for q in h.ravel()]
        w=xi[ix].sum(0)
        np.testing.assert_array_equal(h.ravel(),f.hard_count)
        np.testing.assert_allclose(w.ravel(),f.W,rtol=2e-12,atol=0)
        np.testing.assert_allclose((w/w.sum(1,keepdims=True)).ravel(),f.P_soft,rtol=2e-12,atol=0)
        np.testing.assert_allclose(w.ravel()/len(ix),f.F_soft,rtol=2e-12,atol=0)
        soft[scan]=w.ravel()/len(ix)
        with np.load(PRIVATE/"scans"/(scan+".npz")) as src:
            np.testing.assert_array_equal(src["x"],center[ix])
            np.testing.assert_array_equal(src["y"],center[ix+1])
            np.testing.assert_array_equal(src["xi"],xi[ix])
        file=PRIVATE/"scans"/(scan+"_PhiID.npz")
        assert sha(file)==archives.at[scan,"full_sha256"]
        assert sha(PRIVATE/"precision"/(scan+".npz"))==archives.at[scan,"precision_sha256"]
        with np.load(file) as data:
            assert str(data["fingerprint"])==fingerprint
            m=data["matrices"]
            assert m.shape==(25,78,78) and np.isnan(np.diagonal(m,axis1=1,axis2=2)).all()
            np.testing.assert_array_equal(m,m.transpose(0,2,1))
            a,b=np.triu_indices(78,1)
            v=m[:,a,b].T
            np.testing.assert_array_equal(v,data["value"])
            assert np.isfinite(v).all() and data["computed_regularized"].all()
            np.testing.assert_allclose(v[:,9:].sum(axis=1),v[:,8],atol=1e-10,rtol=0)
            means[scan]=v[:,9:].mean(axis=0)
            full+=len(v)
            nmat+=len(m)
    assert len(means)==50 and full==150150 and nmat==1250
    assert read(OUT/"common_pairs.csv").common.sum()==3003
    def differences(values):
        return np.array([[float(x-y) for x,y in zip(values[r.on_scan_id],values[r.off_scan_id])]
                        for r in subjects.itertuples()])
    scores={e:(subjects[e+"_off"]-subjects[e+"_on"]).to_numpy() for e in CFG["statistics"]["endpoints"]}
    motor=read(OUT/"transition_motor_all.csv")
    soft_delta=differences(soft)
    verify_tests(motor[motor.family=="hard"],differences(hard),EDGES,scores,True)
    verify_tests(motor[motor.family=="soft"],soft_delta,EDGES,scores,True)
    delta=differences(means)
    np.testing.assert_allclose(delta,read(PRIVATE/"paired_phi_deltas.csv")[ATOMS],atol=1e-12,rtol=0)
    verify_tests(read(OUT/"phi_motor_32.csv"),delta,ATOMS,{n:scores[n] for n in ("total","tremor")},True)
    verify_tests(read(OUT/"phi_state_16.csv"),delta,ATOMS,{"delta_F32":soft_delta[:,7]},False)
    assert len(list(REPORT.glob("*.md")))==8
    for image in [FIG/"SoftPhiID_16_Atoms.png",FIG/"Hard_Soft_Comparison.png",PRIVATE/"figures/S3S2_Motor_Scatter.png"]:
        with Image.open(image) as im:
            assert im.size[0]>1000
            im.verify()
    assert git("check-ignore","BOLD_HMM_K3_SoftTransition_PhiID/private/complete_vb_posterior.npz")
    public=[p for sub in (OUT,REPORT,FIG) for p in sub.iterdir()
            if p.name not in ("output_sha256.csv","run_status.json")]
    m=ROOT/"Run.md"
    for p in [m,ROOT/"Protocol.md",*REPORT.glob("*.md")]:
        text=p.read_text(encoding="utf8")
        assert text.count("$$")%2==0 and text.count(chr(96)*3)%2==0
        assert not any(x in text for x in ("而不是","不能说明","\ufffd"))
        for link in re.findall(r"\]\(([^)]+)\)",text):
            if link not in ("results/output_sha256.csv","results/run_status.json"):
                assert (p.parent/link).is_file(),(p.name,link)
        width=0
        for line in text.splitlines():
            if line.startswith("|"):
                assert width in (0,line.count("|"))
                width=line.count("|")
            else:
                width=0
    for p in public:
        if p.suffix==".png":
            continue
        text=p.read_text(encoding="utf-8-sig")
        assert not re.search(r"DBS-P\d+|sub-STN(?:off|on)\d+|sub-HC\d+",text),p.name
    csv(pd.DataFrame([dict(file=p.relative_to(ROOT).as_posix(),sha256=sha(p)) for p in sorted(public)]),
        OUT/"output_sha256.csv")
    status=dict(state="verified", timestamp=datetime.now().astimezone().isoformat(),commit=version["commit"],
        fingerprint=fingerprint,inputs_checked=len(entries),tests=12,patient_pairs=len(subjects),scans=len(means),
        common_roi_pairs=3003,verified_scan_pairs=full,verified_symmetric_matrices=nmat,
        recomputed_tests={"hard":45,"soft":45,"phi_motor":32,"phi_transition":16},
        report_count=8,figure_count=3,build_sha256=sha(PRIVATE/"build/mixture.dll"),
        posterior_sha256=sha(PRIVATE/"complete_vb_posterior.npz"),public_output_list_sha256=sha(OUT/"output_sha256.csv"))
    write_json(OUT/"run_status.json",status)
    print(status)


if __name__=="__main__":
    with threadpool_limits(limits=1):
        main()
