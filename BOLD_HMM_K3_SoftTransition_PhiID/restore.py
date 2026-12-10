"""One recovery of the frozen VB intensities, with archival and clock checks."""
from fractions import Fraction
import json
import numpy as np
import pandas as pd
from scipy.special import logsumexp
from threadpoolctl import threadpool_limits

from common import (CFG, OUT, PRIVATE, BASE, THREE, SINGLE, FROZEN, FIT, MOTOR, OPT, MANIFEST,
                    RAW, MASK, HARD, EDGES, clinical, roster, improvements, association,
                    freeze_inputs, save_npz, csv, write_json, metadata, sha)
import vb
import hmmlearn

CHECKPOINT = PRIVATE / "complete_vb_posterior.npz"


def audit_time(data, model, fit, hashes):
    index = roster()
    c = clinical().set_index("patient_id", verify_integrity=True)
    manifest = pd.read_csv(MANIFEST).set_index("scan", verify_integrity=True)
    assert len(index) == index.scan_id.nunique() == 65
    assert index.condition.value_counts().to_dict() == {"ON":25, "OFF":25, "HC":15}
    assert len(c) == 25
    roi = pd.read_csv(BASE / "data_manifest/roi.csv").roi.to_numpy()
    np.testing.assert_array_equal(roi, model["roi"])
    pilot = []
    for a, b in CFG["pilot_pairs"]:
        pilot.append(dict(a=a, b=b, index_a=list(roi).index(a), index_b=list(roi).index(b)))
    csv(pd.DataFrame(pilot), OUT / "pilot_roi_mapping.csv")
    x, lengths, clock, raw = [data[k] for k in ("standardized", "lengths", "clock", "raw")]
    np.testing.assert_array_equal(data["mean"], model["input_mean"])
    np.testing.assert_array_equal(data["sd"], model["input_sd"])
    np.testing.assert_allclose(x, (raw - data["mean"]) / data["sd"], atol=1e-12, rtol=0)
    assert x.shape == (11323, 234) and len(lengths) == 242 and lengths.sum() == len(x)
    sc, tr = clock.T
    windows = pd.read_csv(THREE / "windows.csv")
    np.testing.assert_array_equal(index.scan_id.to_numpy()[sc], windows.scan_id)
    segment = np.repeat(np.arange(1, 1+len(lengths)), lengths)
    np.testing.assert_array_equal(segment, windows.segment_id)
    ends = np.r_[np.diff(segment) != 0, True]
    adjacent = (np.diff(sc) == 0) & (np.diff(tr) == 1)
    np.testing.assert_array_equal(~ends[:-1], adjacent)
    assert adjacent.sum() == 11081
    bold = np.full((65, 210, 78), np.nan)
    with np.load(SINGLE) as single:
        s, t = single["clock"].T
        assert len(set(zip(s, t))) == len(s) == 11900
        bold[s, t] = single["raw"]
    for part, (lag, col) in enumerate(zip((-1, 0, 1), ("prev_tr", "center_tr", "next_tr"))):
        np.testing.assert_array_equal(tr+1+lag, windows[col])
        np.testing.assert_array_equal(raw[:, part*78:(part+1)*78], bold[sc, tr+lag])
    gamma = np.empty((len(sc), 3))
    for i, row in index.iterrows():
        scan = row.scan_id
        m = manifest.loc[scan]
        src = RAW / scan / (scan + "_BOLD_AAL1ctx_MNI_basic36_sm6.csv")
        csv_data = pd.read_csv(src, index_col=0)
        assert hashes[src] == m.sha256 and len(csv_data) == m.frames
        np.testing.assert_array_equal(csv_data.columns, roi)
        if row.condition != "HC":
            assert c.at[row.subject, row.condition.lower()+"_scan_id"] == scan
            assert m.pair_id == row.subject
        assert m.condition == {"HC":1,"OFF":2,"ON":3}[row.condition]
        keep = sc == i
        with np.load(MASK / (scan + ".npz")) as mask:
            valid = mask["valid"].astype(bool)
            np.testing.assert_array_equal(np.flatnonzero(mask["physical"]),
                                          np.arange(m.source_index_zero_based_start, 210))
            np.testing.assert_array_equal(valid, np.isfinite(bold[i]).all(1))
        with np.load(OPT / "private/ThreeFrame_candidate_labels" / (scan+".npz")) as labels:
            centers = np.r_[False, valid[:-2] & valid[1:-1] & valid[2:], False]
            np.testing.assert_array_equal(centers, labels["valid"])
            np.testing.assert_array_equal(tr[keep], np.flatnonzero(centers))
            np.testing.assert_array_equal(labels["tr"], np.arange(1,211))
            np.testing.assert_array_equal(labels["viterbi"][centers], fit["path"][keep] + 1)
            gamma[keep] = labels["gamma"][centers]
    return gamma, segment, ends


def recover(x, lengths, clock, fingerprint):
    if CHECKPOINT.exists():
        with np.load(CHECKPOINT) as cache:
            assert str(cache["fingerprint"]) == fingerprint
            return {key: cache[key] for key in cache.files}
    p = CFG["model"]
    assert hmmlearn.__version__ == "0.3.3"
    model, history, converged = vb.train(x, lengths, p["k"], p["seed"], p["iterations"], p["tol"])
    assert converged
    # Preserve normalized log joint entries before exponentiation in the original routine.
    joint_logs = []
    def record_joint(a, *args, **kwargs):
        normalizer = logsumexp(a, *args, **kwargs)
        if a.ndim == 3:
            joint_logs.append(a - normalizer)
        return normalizer
    original = vb.logsumexp
    try:
        vb.logsumexp = record_joint
        _, gamma, _, _, path, xi = vb.infer(model, x, lengths, detail=True)
    finally:
        vb.logsumexp = original
    logxi = np.full_like(xi, -np.inf)
    allowed = np.ones(len(x), bool)
    allowed[np.cumsum(lengths)-1] = False
    logxi[allowed] = np.concatenate(joint_logs)
    fields = {key: val for key,val in vars(model).items()
              if isinstance(val, np.ndarray) and val.dtype.kind in "buif"}
    return dict(mean=model.means_posterior_, cov=model._covars_, start=model.startprob_,
                trans=model.transmat_, history=np.asarray(history), gamma=gamma, path=path, xi=xi,
                logxi=logxi, loglik=vb.loglik(model,x,lengths), converged=converged,
                lengths=lengths, clock=clock, seed=p["seed"], k=p["k"], fingerprint=fingerprint,
                **fields)


def verify(recovered, model, fit, data, gamma, ends):
    v = CFG["validation"]
    deviations = {}
    def compare(label, a, b):
        deviations[label] = float(np.max(np.abs(a-b)))
        np.testing.assert_allclose(a,b,atol=v["atol"],rtol=v["rtol"],err_msg=label)
    for key in ("mean","cov","start","trans"):
        np.testing.assert_array_equal(model[key], fit[key])
        compare(key, recovered[key], fit[key])
    compare("rawmean", data["mean"]+data["sd"]*recovered["mean"],fit["rawmean"])
    compare("history", recovered["history"], fit["history"])
    compare("gamma", recovered["gamma"],gamma)
    compare("fo", recovered["gamma"].mean(0),fit["fo"])
    compare("loglik", recovered["loglik"], fit["ll"])
    assert recovered["converged"] == fit["converged"]
    np.testing.assert_array_equal(recovered["path"],fit["path"])
    for key in ("clock", "lengths"):
        np.testing.assert_array_equal(recovered[key], data[key])
    xi = recovered["xi"]
    ix = np.flatnonzero(~ends)
    assert np.all(xi[ends]==0) and np.isfinite(xi).all() and (xi>=0).all()
    assert np.isfinite(recovered["logxi"][ix]).all()
    np.testing.assert_array_equal(np.exp(recovered["logxi"][ix]),xi[ix])
    metrics = []
    for scan in range(65):
        mask = data["clock"][:,0] == scan
        z = recovered["path"][mask]
        t = data["clock"][mask,1]
        cuts = np.r_[0, np.flatnonzero((np.diff(t)!=1)|(np.diff(z)!=0))+1,len(t)]
        duration = [np.diff(cuts)[z[cuts[:-1]]==k].mean()*2.1 if np.any(z==k) else np.nan for k in range(3)]
        sums = xi[mask].sum(0)
        metrics.append(np.r_[recovered["gamma"][mask].mean(0),duration,(sums/sums.sum(1,keepdims=True)).ravel()])
    np.testing.assert_allclose(metrics,fit["metrics"],atol=v["atol"],rtol=v["rtol"],equal_nan=True)
    deviations["metrics"] = float(np.nanmax(np.abs(np.array(metrics)-fit["metrics"])))
    errors = {"normalization":np.abs(xi[ix].sum((1,2))-1),
              "source":np.abs(xi[ix].sum(2)-recovered["gamma"][ix]),
              "target":np.abs(xi[ix].sum(1)-recovered["gamma"][ix+1])}
    errors = {k:float(val.max()) for k,val in errors.items()}
    assert max(errors.values()) <= v["marginal_atol"]
    write_json(OUT/"posterior_qc.json",dict(absolute_deviations=deviations,xi_errors=errors,
               iterations=len(recovered["history"]), path_equal=True, clock_equal=True, scans=65,
               xi_opportunities=len(ix), centers=len(xi), sequences=int(ends.sum()),
               logxi_min=float(recovered["logxi"][ix].min()), xi_underflows=int((xi[ix]==0).sum()),
               no_independent_reference=["xi","logxi","VB posterior hyperparameters"],
               complete_checkpoint_fields=sorted(recovered)))
    if not CHECKPOINT.exists():
        save_npz(CHECKPOINT, **recovered)
    print("Verified",len(ix),"joint posteriors",errors,"max deviations",deviations,flush=True)


def main():
    metadata("recovery")
    hashes = freeze_inputs()
    fp = sha(PRIVATE / "input_sha256.csv")
    with np.load(FROZEN) as model, np.load(FIT) as fit, np.load(THREE/"inputs.npz") as data:
        assert int(model["k"]) == 3 and int(model["seed"]) == 260812
        gamma, segment, ends = audit_time(data,model,fit,hashes)
        print("All 65 input clocks verified. Checkpoint reuse:", CHECKPOINT.exists(),flush=True)
        rec = recover(data["standardized"],data["lengths"],data["clock"],fp)
        verify(rec,model,fit,data,gamma,ends)
        from transition import compute
        compute(rec, data["raw"][:,78:156], segment, ends)


if __name__ == "__main__":
    with threadpool_limits(limits=1):
        main()
