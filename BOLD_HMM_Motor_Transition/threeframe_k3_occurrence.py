"""Scan-normalized hard edge frequencies, with patient-level permutation inference."""
from fractions import Fraction

import numpy as np
import pandas as pd
from scipy.stats import rankdata, spearmanr

from core import C, ENDS, IDX, OPT, PR, decode, holm, save


def main():
    assert len(C) == 25 and C.index.is_unique
    assert int(np.load(OPT / "results/ThreeFrame_Candidate.npz")["seed"]) == 260812
    frozen = pd.read_csv(PR / "ThreeFrame_K3_Transition.csv").query("method=='hard' and support=='native'")
    rates = []
    for subject, patient in C.iterrows():
        visits = []
        for condition in ["ON", "OFF"]:
            scan = patient[condition.lower() + "_scan_id"]
            row = IDX.set_index("scan_id").loc[scan]
            assert (row.subject, row.condition) == (subject, condition)
            with decode("ThreeFrame", 3, scan) as data:
                labels = data["viterbi"].astype(int)
                valid = data["valid"]
                ends = valid[1:] & valid[:-1] & (np.diff(data["tr"]) == 1)
                counts = np.bincount(3*(labels[:-1][ends]-1) + labels[1:][ends]-1, minlength=9)
            np.testing.assert_array_equal(counts, frozen[frozen.scan == scan].sort_values(["i","j"])["count"])
            n = int(ends.sum())
            assert n > 0 and counts.sum() == n
            visits.append([Fraction(int(c), n) for c in counts])
        rates.append([on-off for on, off in zip(*visits)])
    assert all(sum(row) == 0 for row in rates)
    delta = np.array(rates, dtype=float)
    rng = np.random.default_rng(20261209)
    perm = rng.random((9999,25)).argsort(axis=1)
    records = []
    gait_null = []
    for endpoint in ENDS:
        y = (C[endpoint+"_off"] - C[endpoint+"_on"]).to_numpy()
        np.testing.assert_array_equal(y, C[endpoint+"_improvement"])
        assert np.isfinite(y).all()
        ry = rankdata(y); ry = (ry-ry.mean()) / np.linalg.norm(ry-ry.mean())
        for edge, x in enumerate(delta.T):
            rho = spearmanr(x,y).statistic
            rx = rankdata(x); rx -= rx.mean()
            null = ry[perm] @ (rx/np.linalg.norm(rx))
            if endpoint == "gait_balance":
                gait_null.append(null)
            p = (1+np.count_nonzero(abs(null) >= abs(rho)-1e-12))/10000 if np.isfinite(rho) else np.nan
            records.append(dict(endpoint=endpoint,source=edge//3+1,target=edge%3+1,n=len(x),
                                zero_delta=int((x==0).sum()),rho=rho,p_perm=p))
    result = pd.DataFrame(records)
    result["p_holm9"] = result.groupby("endpoint").p_perm.transform(holm)
    save(result,"ThreeFrame_K3_Hard_Occurrence_Spearman")
    maximum = np.max(np.abs(np.column_stack(gait_null)), axis=1)
    assert maximum.shape == (len(perm),) and np.isfinite(maximum).all()
    gait = result.loc[result.endpoint == "gait_balance"].copy()
    gait["exceedances"] = [np.count_nonzero(maximum >= abs(r)-1e-12) for r in gait.rho]
    gait["p_max_abs_rho9"] = (1 + gait.exceedances) / (1 + len(perm))
    assert (gait.p_max_abs_rho9 >= gait.p_perm).all()
    save(gait, "ThreeFrame_K3_Gait_MaxAbsRho9")
    print(gait.query("source==3 and target==2").to_string(index=False))
    print(result.query("source==3 and target==2").to_string(index=False))


if __name__ == "__main__":
    main()
