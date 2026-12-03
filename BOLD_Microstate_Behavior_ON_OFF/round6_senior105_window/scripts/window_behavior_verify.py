"""Validate published clinical families, scan-derived transition ranks and figure integrity."""

import json
from pathlib import Path
import re

import numpy as np
import pandas as pd
from PIL import Image
from scipy import stats
from statsmodels.stats.multitest import multipletests

from window_behavior_inputs import ENDPOINTS, RESULTS, RUN, PRIVATE, STATES, save_json


def independently_count(scans, key):
    records = []
    for scan in scans.loc[scans.condition.isin(["OFF","ON"])].itertuples():
        with np.load(RUN / "private/frames" / (scan.scan + ".npz")) as data:
            labels = data[key].astype(int)
        valid = (labels[:-1] > 0) & (labels[1:] > 0)
        counts = np.zeros((4,4), dtype=int)
        np.add.at(counts, (labels[:-1][valid]-1, labels[1:][valid]-1), 1)
        counts_sum = counts.sum(axis=1,keepdims=True)
        mat = np.divide(counts, counts_sum, out=np.full((4,4),np.nan), where=counts_sum>0)
        records.append([scan.subject,scan.condition,*mat.ravel()])
    return pd.DataFrame(records,columns=["patient_id","condition",*range(16)])


def verify():
    read = lambda name: pd.read_csv(RESULTS / ("Behavior_"+name+".csv"),float_precision="round_trip")
    cli = pd.read_csv(PRIVATE / "clinical_pairs.csv",float_precision="round_trip").set_index("patient_id")
    scans=pd.read_csv(RUN / "private/scans.csv")
    triples=read("Transition_Motor")
    replayed=0
    for sample,key in (("main","labels"), ("date_verified","labels"), ("fd_s1","labels_qc")):
        people=cli.loc[cli.date_verified] if sample=="date_verified" else cli
        edge=independently_count(scans,key)
        side=[edge.loc[edge.condition.eq(c)].set_index("patient_id").loc[people.index,range(16)] for c in ("ON","OFF")]
        delta=(side[0]-side[1]).round(12)
        for kind in ("absolute","rate"):
            tested=triples.loc[triples["sample"].eq(sample)&triples.scale.eq(kind)].set_index(
                ["from_state","to_state","clinical_endpoint"],verify_integrity=True)
            ps=[]; observed=[]
            for a in range(4):
                for b in range(4):
                    for metric in ENDPOINTS:
                        x=delta[a*4+b]
                        raw=people[metric+"_off"]-people[metric+"_on"]
                        y=raw if kind=="absolute" else raw/people[metric+"_off"].replace(0,np.nan)
                        use=np.isfinite(x)&np.isfinite(y)
                        row=tested.loc[(STATES[a],STATES[b],metric)]
                        assert row.n_pairs==int(use.sum())
                        if use.sum()>=3 and x[use].nunique()>1 and y[use].nunique()>1:
                            r,p=stats.spearmanr(x[use],y[use],alternative="two-sided")
                        else:
                            r,p=np.nan,np.nan
                        np.testing.assert_allclose([r,p],[row.rho,row.raw_p],rtol=0,atol=1e-12,equal_nan=True)
                        ps.append(p);observed.append(row.fdr_q);replayed+=1
            valid=np.isfinite(ps)
            q=multipletests(np.where(valid,ps,1.),method="fdr_bh")[1]
            np.testing.assert_allclose(np.where(valid,q,np.nan),observed,rtol=0,atol=1e-12,equal_nan=True)
    registered=read("Family_Registry")
    summary=read("Family_Summary")
    assert set(map(tuple,registered[["sample","family","slots"]].values))==set(map(tuple,summary[["sample","family","slots"]].values))
    audit=json.loads((RESULTS/"Behavior_Source_Audit.json").read_text(encoding="utf-8"))
    assert (audit["matched_author_pairs"],audit["matched_33_item_records"],audit["hc_documented_scores"])==(25,50,0)
    for path in sorted(RESULTS.glob("Behavior*.csv")):
        columns=set(pd.read_csv(path,nrows=0).columns)
        assert not ({"patient_id","participant_id","study_code","scan_id","on_scan_id","off_scan_id",
                     "scan_datetime","assessment_date","name","person_key"} & columns), path.name
    report=(RUN/"reports/Behavior_Audit.md").read_text(encoding="utf-8")
    for link in re.findall(r"\]\(([^)]+)\)",report):
        assert (RUN/"reports"/link).is_file(), link
    images=list((RUN/"figures").glob("Behavior*.png"))+list((PRIVATE/"figures").glob("Behavior*.png"))
    for path in images:
        with Image.open(path) as image:
            image.verify()
        with Image.open(path) as image:
            assert image.width>=1000 and np.std(image.convert("RGB").resize((160,100)))>8
    info=dict(replayed_transition_spearman_slots=replayed, equal_historical_family_registry=True,
              corrected_rate_and_absolute_families=6, images_verified=len(images),
              source_visits_covered=50, hc_evaluations_verified=0)
    save_json(info,RESULTS / "Behavior_Independent_Checks.json")
    print(info)


if __name__=="__main__":
    verify()
