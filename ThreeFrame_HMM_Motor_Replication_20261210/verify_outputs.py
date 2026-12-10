"""Read back cohort-specific products and check both atlas timelines against physical FD."""
import argparse
import json
import re
from pathlib import Path

import numpy as np
import pandas as pd
from fit_model import ROOT, ATLAS_SIZE, file_hash

def verify(cohort):
    base=ROOT/cohort
    expected={"GPi":(26,52,9601,170,9431,135), "tTiS":(11,110,21473,322,21151,216)}[cohort]
    subjects,scans,centers,sequences,opportunities,tests=expected
    record={}
    for atlas,d in ATLAS_SIZE.items():
        priv=base/"private"
        folder=base/"results"/atlas
        fit=json.loads((folder/"fit.json").read_text())
        model=priv/atlas/"model.npz"
        assert fit["model_sha256"]==file_hash(model)
        cli=json.loads((folder/"clinical_verification.json").read_text())
        assert cli["clinical_sha256"]==file_hash(priv/"clinical.csv")
        assert cli["model_sha256"]==fit["model_sha256"] and cli["tests"]==tests
        assert (fit["n_subjects"],fit["n_scans"],fit["n_centers"],fit["segments"],fit["opportunities"])==expected[:5]
        assert fit["features"]==3*d and fit["converged"] and fit["k"]==3 and fit["seed"]==260812
        m=pd.read_csv(priv/("scans_"+atlas+".csv"))
        clock=[]
        with np.load(model,allow_pickle=False) as f:
            np.testing.assert_array_equal(f["scan_names"],m.scan)
            np.testing.assert_allclose(f["posterior"].sum(1),1,atol=1e-8)
            assert f["cov"].shape==(3,3*d,3*d) and f["mean"].shape==(3,3*d)
            states=f["viterbi"].astype(int)
            idx=f["scan_index"]; times=f["center_tr"]
            for i,r in enumerate(m.itertuples()):
                first=int(r.offset)
                fd=np.load(base/r.fd_path,allow_pickle=False)
                # Input audits establish that the source tables are finite and cover
                # the physical clock continuously from the verified leading offset.
                physical=np.arange(r.physical_n)>=first
                motion=np.zeros(r.physical_n,bool)
                for pos in np.flatnonzero(fd>.5):
                    motion[max(pos-1,0):pos+3]=True
                eligible=physical&~motion
                mid=np.flatnonzero(eligible[:-2]&eligible[1:-1]&eligible[2:])+2
                np.testing.assert_array_equal(times[idx==i],mid)
                clock.append(mid)
            assert sum((np.diff(x)==1).sum() for x in clock)==opportunities
            assert len(states)==centers
        stats=pd.read_csv(folder/"motor_associations_all_edges.csv")
        assert (stats.n==subjects).all() and len(stats)==tests
        assert all(len(g)==9 for _,g in stats.groupby(["contrast","endpoint"]))
        assert ((stats.p_holm9.dropna()>=0)&(stats.p_holm9.dropna()<=1)).all()
        record[atlas]=dict(scans=scans,patients=subjects,original_center_clock_verified=centers,
                           adjacent_opportunities=opportunities,clinical_rows=tests,holm9_hits=int((stats.p_holm9<.05).sum()))
    report=base/"ThreeFrame_K3_Report.md"
    for url in re.findall(r"\]\(([^)]+)\)",report.read_text(encoding="utf8")):
        if "://" not in url: assert (base/url).is_file(),url
    (base/"results/verification.json").write_text(json.dumps(record,indent=2))
    print(cohort,record)

if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("cohort",choices=["GPi","tTiS"])
    verify(parser.parse_args().cohort)
