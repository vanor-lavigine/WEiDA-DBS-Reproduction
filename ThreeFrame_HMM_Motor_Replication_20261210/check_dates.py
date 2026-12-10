"""GPi paired-visit date sensitivity, same frozen models and same nine-edge families."""
import argparse
import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits
from fit_model import ROOT, ATLAS_SIZE
from analyze_motor import EDGES, permutation

def run(atlas):
    base=ROOT/"GPi"
    clinical=pd.read_csv(base/"private/clinical.csv")
    visits=clinical[["subject","paired_date_verified"]].drop_duplicates()
    assert visits.subject.is_unique and visits.paired_date_verified.dtype==bool
    delta=pd.read_csv(base/"private"/atlas/"paired_changes.csv",float_precision="round_trip")
    joined=delta.merge(visits,on="subject",validate="many_to_one")
    out=[]
    for (contrast,endpoint),group in joined[joined.paired_date_verified].groupby(["contrast","endpoint"]):
        group=group.sort_values("subject")
        rho,p,q,maxp=permutation(group[[f"d_{i}_{j}" for i,j in EDGES]].to_numpy(),group.improvement.to_numpy())
        for a,(i,j) in enumerate(EDGES):
            out.append(dict(contrast=contrast,endpoint=endpoint,source=i,target=j,n=len(group),rho=rho[a],
                            p_perm=p[a],p_holm9=q[a],p_max_abs_rho9=maxp[a]))
    table=pd.DataFrame(out)
    table.to_csv(base/"results"/atlas/"date_verified_sensitivity.csv",index=False,na_rep="NA")
    print(atlas,len(table),table.n.unique().tolist(),"patients with both dates")

if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("atlas",choices=ATLAS_SIZE)
    args=parser.parse_args()
    with threadpool_limits(limits=1): run(args.atlas)
