"""Local paths, frozen inputs, reproducible metadata and patient-level inference."""
import hashlib
import json
import os
from pathlib import Path
import platform
import subprocess
import sys
from datetime import datetime
from importlib.metadata import version

import numpy as np
import pandas as pd
import yaml
from scipy.stats import rankdata, spearmanr

ROOT = Path(__file__).resolve().parent
REPO = ROOT.parent
WS = REPO.parent
ARCHIVE = WS / "STN-HMM-Reports-Checkout"
HIST = ARCHIVE / "BOLD_HMM_K3_PhiID"
OPT = ARCHIVE / "BOLD_HMM_Optimization_v2"
MOTOR = ARCHIVE / "BOLD_HMM_Motor_Transition"
BASE = WS / "WEiDA-TDE-HMM-Checkout/BOLD_Phase_WEiDA_TDE_HMM"
THREE = WS / "STN-ThreeFrame-Checkout/BOLD_ThreeFrame_HMM/private"
SINGLE = BASE.parent / "BOLD_SingleFrame_HMM/private/inputs.npz"
FROZEN = REPO / "BOLD_HMM_Optimization_v2/results/ThreeFrame_Candidate.npz"
FIT = OPT / "private/ThreeFrame_K3_seed260812_fold-1.npz"
CLINICAL = WS / "WEiDA-Behavior-ON-OFF/BOLD_Microstate_Behavior_ON_OFF/round6_senior105_window/private/behavior/clinical_pairs.csv"
HARD = REPO / "BOLD_HMM_Motor_Transition/results/ThreeFrame_K3_Hard_Occurrence_Spearman.csv"
RAW = WS / "STN-DBS_105_AAL78_20261117/PD_DBS_zcc/derivatives/fmripost"
MASK = WS / "WEiDA-A3-Pooled-20261130/BOLD_PhasePair_G1_Matrix/private/matrices"
MANIFEST = WS / "WEiDA_STN25_HC15_K4_20261117/input_manifest.csv"
PRIVATE, OUT, REPORT, FIG = [ROOT / p for p in ("private", "results", "reports", "figures")]
for folder in [PRIVATE, OUT, REPORT, FIG, PRIVATE / "build", PRIVATE / "chunks", PRIVATE / "scans"]:
    folder.mkdir(parents=True, exist_ok=True)
CFG = yaml.safe_load((ROOT / "config.yaml").read_text(encoding="utf8"))
EDGES = [f"S{i}→S{j}" for i in range(1, 4) for j in range(1, 4)]
ATOMS = [f"{a}→{b}" for a in CFG["atoms"] for b in CFG["atoms"]]
MIS = [f"{a}→{b}" for a in CFG["mi_sources"] for b in CFG["mi_targets"]]
sys.path[:0] = [str(BASE / ".deps"), str(BASE / "src"), str(HIST)]
sys.dont_write_bytecode = True


def sha(path):
    with Path(path).open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def write_json(path, data):
    path = Path(path)
    tmp = path.with_suffix(path.suffix + ".tmp")
    tmp.write_text(json.dumps(data, ensure_ascii=False, indent=2, default=str, allow_nan=False), encoding="utf8")
    tmp.replace(path)


def save_npz(destination, **arrays):
    tmp = destination.with_suffix(".partial.npz")
    np.savez_compressed(tmp, **arrays)
    tmp.replace(destination)


def csv(frame, path):
    frame.to_csv(path, index=False, na_rep="NA", encoding="utf-8-sig")


def git(*args):
    return subprocess.check_output(["git", "-c", "safe.directory=" + REPO.as_posix(),
                                    "-C", str(REPO), *args])


def roster():
    return pd.read_csv(BASE / "data_manifest/scans.csv")


def clinical():
    return pd.read_csv(CLINICAL).sort_values("patient_id").reset_index(drop=True)


def metadata(stage):
    now = datetime.now().astimezone().isoformat()
    files = [p for p in ROOT.iterdir() if p.suffix in (".py", ".cu", ".yaml", ".md")]
    record = dict(recorded=now, stage=stage, commit=git("rev-parse", "HEAD").decode().strip(),
                  reference=CFG["reference"], python=platform.python_version(),
                  platform=platform.platform(), dependencies={p: version(p) for p in
                  ["numpy", "scipy", "pandas", "hmmlearn", "scikit-learn", "matplotlib", "PyYAML"]},
                  files={p.name: sha(p) for p in sorted(files)})
    write_json(OUT / f"code_{stage}.json", record)
    return record


def freeze_inputs():
    docs = list((REPO / "BOLD_HMM_K3_PhiID/reports").glob("PhiID*.md"))
    hard_report = REPO / "BOLD_HMM_Motor_Transition/reports/ThreeFrame_K3_Hard_Occurrence_Report.md"
    ref = CFG["reference"]
    blob = git("show", ref + ":" + hard_report.relative_to(REPO).as_posix())
    assert hard_report.read_bytes().replace(b"\r\n", b"\n") == blob.replace(b"\r\n", b"\n")
    assert len(docs) >= 5
    paths = [FROZEN, FIT, SINGLE, HARD, CLINICAL, MANIFEST, hard_report, THREE / "inputs.npz",
             THREE / "windows.csv", MOTOR / "private/ThreeFrame_K3_Transition.csv",
             MOTOR / "results/Input_hashes.json", BASE / "configs/protocol.json",
             BASE / "data_manifest/scans.csv", BASE / "data_manifest/roi.csv", BASE / "src/vb.py",
             REPO / "BOLD_Phase_WEiDA_TDE_HMM/src/vb.py", OPT / "report.py", OPT / "fit.py",
             HIST / "test_math.py", HIST / "estimate.py", HIST / "results/audit.json", HIST / "audit.py",
             REPO / "BOLD_HMM_Motor_Transition/threeframe_k3_occurrence.py", *docs]
    for scan in roster().scan_id:
        paths.extend([OPT / "private/ThreeFrame_candidate_labels" / (scan + ".npz"),
                      RAW / scan / (scan + "_BOLD_AAL1ctx_MNI_basic36_sm6.csv"),
                      MASK / (scan + ".npz")])
    hashes = {p: sha(p) for p in paths}
    rec = pd.DataFrame([dict(file=str(p.relative_to(WS)), sha256=h) for p, h in hashes.items()])
    source = PRIVATE / "input_sha256.csv"
    if source.exists():
        old = pd.read_csv(source)
        assert dict(zip(old.file, old.sha256)) == dict(zip(rec.file, rec.sha256)), "Inputs changed"
    else:
        csv(rec, source)
    checksum = json.loads((MOTOR / "results/Input_hashes.json").read_text())
    expected = checksum["ThreeFrame_K3"]
    assert hashes[FROZEN] == expected["model_sha256"] and hashes[FIT] == expected["fit_sha256"]
    assert hashes[THREE / "inputs.npz"] == expected["input_sha256"]
    assert hashes[CLINICAL] == checksum["clinical_sha256"]
    vb_rel = "BOLD_Phase_WEiDA_TDE_HMM/src/vb.py"
    assert (BASE / "src/vb.py").read_bytes().replace(b"\r\n", b"\n") == git("show", ref + ":" + vb_rel).replace(b"\r\n", b"\n")
    write_json(OUT / "input_manifest.json", dict(count=len(rec), inventory_sha256=sha(source),
               training=expected, clinical_sha256=hashes[CLINICAL], vb=hashes[BASE / "src/vb.py"],
               old_report_matches_git=True, reference=ref))
    return hashes


def holm(p):
    a = np.asarray(p, float)
    finite = np.isfinite(a)
    ordered = np.where(finite, a, 1.)
    idx = np.argsort(ordered, kind="stable")
    result = np.empty_like(a)
    result[idx] = np.minimum(1, np.maximum.accumulate(ordered[idx] * np.arange(len(a), 0, -1)))
    return np.where(finite, result, np.nan)


def association(x, names, ys, family):
    x = np.asarray(x, float)
    assert np.isfinite(x).all() and x.shape[1] == len(names)
    params = CFG["statistics"]
    n, d = x.shape
    rng = np.random.default_rng(params["seed"])
    order = rng.random((params["permutations"], n)).argsort(axis=1)
    def ranks(v):
        a = rankdata(v, axis=0, method="average")
        a -= a.mean(axis=0)
        norms = np.linalg.norm(a, axis=0)
        return np.divide(a, norms, out=np.zeros_like(a), where=norms > 0)
    rx = ranks(x)
    rows = []
    for endpoint, y in ys.items():
        y = np.asarray(y, float)
        assert len(y) == n and np.isfinite(y).all()
        ry = ranks(y)
        rho = ry @ rx
        null = np.abs(ry[order] @ rx)
        p = (1 + (null >= np.abs(rho) - 1e-12).sum(0)) / (len(order) + 1)
        for k, name in enumerate(names):
            reason = ""
            if n < 3:
                reason = "insufficient_patients"
            elif np.ptp(x[:, k]) == 0 or np.ptp(y) == 0:
                reason = "constant_feature" if np.ptp(x[:, k]) == 0 else "constant_outcome"
            if reason:
                rho[k] = p[k] = np.nan
            else:
                np.testing.assert_allclose(rho[k], spearmanr(x[:, k], y).statistic, atol=1e-12)
            rows.append(dict(family=family, feature=name, endpoint=endpoint, n=n,
                             rho=rho[k], p_perm=p[k], reason=reason))
    result = pd.DataFrame(rows)
    result[f"holm{d}"] = result.groupby("endpoint", sort=False).p_perm.transform(holm)
    if len(ys) > 1:
        result[f"holm{len(result)}"] = holm(result.p_perm)
    return result


def improvements(c, endpoints):
    out = {}
    for name in endpoints:
        delta = (c[name + "_off"] - c[name + "_on"]).to_numpy()
        np.testing.assert_array_equal(delta, c[name + "_improvement"])
        out[name] = delta
    return out
