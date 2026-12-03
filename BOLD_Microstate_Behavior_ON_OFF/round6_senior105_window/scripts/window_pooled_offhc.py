"""Companion OFF–HC 12-edge test, using independent subjects and fixed group sizes."""
import json
from pathlib import Path

import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits

RUN = Path(__file__).resolve().parents[1]
STATES = ["M1", "M2", "M3", "M4"]
AXES = [(i, j) for i in STATES for j in STATES if i != j]


def sample_vectors(matrices):
    source = matrices[matrices.condition.isin(["OFF", "HC"])].copy()
    key = ["condition", "participant_id"]
    assert not source.duplicated(key + ["from_state", "to_state"]).any()
    vectors = source.pivot(index=key, columns=["from_state", "to_state"], values="p_weida")[AXES]
    vectors = pd.concat([vectors.xs(g).sort_index() for g in ("OFF", "HC")], keys=["OFF", "HC"])
    assert vectors.shape == (40, 12) and vectors.index.get_level_values(1).nunique() == 40
    assert np.isfinite(vectors.to_numpy()).all()
    return vectors


def statistic(off, hc, ridge):
    """Regularize the covariance of the independent mean difference, recomputed per permutation."""
    mean = off.mean(axis=-2) - hc.mean(axis=-2)
    dims = mean.shape[-1]
    covariance = np.zeros(mean.shape[:-1] + (dims, dims))
    for sample in (off, hc):
        n = sample.shape[-2]
        centered = sample - sample.mean(axis=-2, keepdims=True)
        covariance += centered.swapaxes(-2, -1) @ centered / (n * (n - 1))
    scale = np.trace(covariance, axis1=-2, axis2=-1) / dims
    shrunk = (1 - ridge) * covariance + ridge * scale[..., None, None] * np.eye(dims)
    solved = np.linalg.solve(shrunk, mean[..., None])[..., 0]
    return np.sum(mean * solved, axis=-1)


def offhc_companion():
    cfg = json.loads((RUN.parent / "round5/configs/protocol.json").read_text(encoding="utf-8"))
    rng = np.random.default_rng(cfg["seed"])
    orders = np.stack([rng.permutation(40) for _ in range(cfg["permutations"])])
    rows = []
    with threadpool_limits(limits=1):
        for window in ("main", "fd_s1"):
            frames = []
            for bank in ("pooled", "dynamics"):
                path = RUN / "private" / bank / (window + "_Matrices.csv")
                frames.append(sample_vectors(pd.read_csv(path, float_precision="round_trip")))
            pd.testing.assert_index_equal(frames[0].index, frames[1].index)
            for bank, frame in zip(("shared", "fivefold"), frames, strict=True):
                data = frame.to_numpy()
                observed = statistic(data[:25], data[25:], cfg["ridge"])
                # Check observed value using a separate literal covariance calculation.
                delta = data[:25].mean(axis=0) - data[25:].mean(axis=0)
                cov = np.cov(data[:25].T) / 25 + np.cov(data[25:].T) / 15
                shrunk = (1-cfg["ridge"]) * cov + cfg["ridge"] * np.trace(cov) / 12 * np.eye(12)
                np.testing.assert_allclose(observed, delta @ np.linalg.inv(shrunk) @ delta, rtol=1e-11)
                extreme = 0
                for batch in np.array_split(orders, 80):
                    null = statistic(data[batch[:, :25]], data[batch[:, 25:]], cfg["ridge"])
                    extreme += int(np.count_nonzero(null >= observed - 1e-12))
                rows.append(dict(window=window, bank=bank, contrast="OFF-HC", n_off=25, n_hc=15,
                                 dimensions=12, ridge=cfg["ridge"], permutations=len(orders), seed=cfg["seed"],
                                 statistic=observed, extreme_permutations=extreme,
                                 raw_p=(extreme+1)/(len(orders)+1), scope="supplementary_group_label_permutation",
                                 family="independent companion, one vector test per window"))
    result = pd.DataFrame(rows)
    result.to_csv(RUN / "results/Pooled_OFFHC_Companion_Omnibus.csv", index=False,
                  float_format="%.17g", lineterminator="\n")
    return result
