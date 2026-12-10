"""Extend the same Sobol streams to >=4096 points per cell for paired-rank QC."""
import json
import time
import numpy as np
from threadpoolctl import threadpool_limits
from common import CFG, OUT, PRIVATE, roster, metadata, write_json, save_npz
from run import input_fingerprint, load_scan
from information import PAIR_IDS, batch, observations


def check():
    meta = metadata("precision")
    base_status = json.loads((OUT/"status.json").read_text())
    fp = input_fingerprint()
    assert base_status["stage"]=="full_complete" and base_status["fingerprint"]==fp
    folder = PRIVATE / "precision"
    folder.mkdir(exist_ok=True)
    start = time.perf_counter()
    for k,scan in enumerate(roster().query("condition!='HC'").scan_id,1):
        file = folder/(scan+".npz")
        if file.exists():
            with np.load(file) as cached:
                if str(cached["fingerprint"]) == fp:
                    continue
        with np.load(PRIVATE/"scans"/(scan+"_PhiID.npz")) as base:
            current = {name:base[name] for name in ("value","se","computed_regularized","n_points")}
        ids = np.flatnonzero(current["computed_regularized"] & (current["n_points"]<4096))
        data = load_scan(scan)
        for lo in range(0,len(ids),96):
            pos = ids[lo:lo+96]
            z = observations(data,PAIR_IDS[pos])
            high = batch(z,data["r"],data["pi"],CFG["estimator"]["lambda_cov"],pilot=True)
            np.testing.assert_allclose(high["initial"],current["value"][pos],atol=1e-11,rtol=0)
            for name in current:
                current[name][pos] = high[name]
        save_npz(file,**current,fingerprint=fp)
        if k%5==0:
            print("Precision audit",k,"/ 50",round(time.perf_counter()-start,1),"s",flush=True)
    write_json(OUT/"precision_status.json",dict(scans=50,minimum_points=4096,
               elapsed_s=round(time.perf_counter()-start,2),fingerprint=fp))


if __name__=="__main__":
    with threadpool_limits(limits=1):
        check()
