"""Unit checks for A3 fit instrumentation, correspondence, and gap-aware decoding."""

from hashlib import sha256
import os
from pathlib import Path
import sys
from types import SimpleNamespace

import numpy as np
import pytest
from threadpoolctl import threadpool_limits


sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
import pooled_model as pooled


@pytest.fixture(scope="module")
def frozen():
    workspace = Path(os.environ.get("WEIDA_POOLED_WORKSPACE", pooled.REPO.parent)).resolve()
    if not (workspace / "WEiDA-DBS-V4").is_dir():
        pytest.skip("The original frozen V4 implementation checkout is required")
    files = pooled.InputFiles()
    manifest = files.json(pooled.V4 / "workflow/Freeze_Manifest.json")
    return pooled.frozen_implementations(files, workspace, manifest)


def test_receipt_canonical_text_and_raw_bytes(tmp_path):
    path = tmp_path / "manifest.csv"
    body = b"a,b\r\n1,2\r\n"
    path.write_bytes(body)
    files = pooled.InputFiles()
    normalized_hash = sha256(body.replace(b"\r\n", b"\n")).hexdigest()
    assert files.read(path, normalized_hash) == body
    assert files.hashes[str(path.resolve())] == sha256(body).hexdigest()
    path.write_bytes(b"a,b\r\n1,3\r\n")
    with pytest.raises(ValueError, match="SHA-256 mismatch"):
        files.read(path, normalized_hash)


def test_peak_stack_and_corresponding_scan_mass(frozen):
    model, _, _, _ = frozen
    a = SimpleNamespace(units=np.arange(48).reshape(6, 8), peaks=np.array([0, 1, 3, 5]))
    b = SimpleNamespace(units=np.arange(48, 96).reshape(6, 8), peaks=np.array([0, 1, 2, 3, 4]))
    x, weights = model.peak_pool([a, b], np.array([1, 0]), np.array([0.5, 1.0]))
    np.testing.assert_array_equal(x[:5], b.units[b.peaks])
    np.testing.assert_array_equal(x[5:], a.units[a.peaks])
    np.testing.assert_allclose(weights[:5], 0.5 / 5)
    np.testing.assert_allclose(weights[5:], 1.0 / 4)


def test_g1_audit_retains_frozen_fit_and_all_start_dispositions(frozen):
    model, _, _, _ = frozen
    axes = np.eye(4, 8)
    x = np.vstack([axes, -axes])
    w = np.arange(1.0, len(x) + 1)
    with threadpool_limits(limits=1):
        audited, steps = pooled.fit_g1_with_audit(x, w, model)
        baseline = model.modified_kmeans(x, w)
    np.testing.assert_allclose(audited.maps, baseline.maps, atol=1e-14, rtol=0)
    np.testing.assert_allclose(audited.objective, baseline.objective, atol=1e-14, rtol=0)
    np.testing.assert_allclose(audited.objective, 1.0, atol=1e-14, rtol=0)
    assert audited.n_converged == baseline.n_converged
    assert audited.n_distinct_solutions == baseline.n_distinct_solutions
    assert len(steps) == 50 and sum(item["selected"] for item in steps) == 1
    assert all(item["power_iterations"] > 0 and np.isfinite(item["power_objective"]) for item in steps)
    assert any(item["polish_status"] == "ineligible" for item in steps)
    assert next(item for item in steps if item["selected"])["polished_objective"] == audited.objective


def test_hungarian_keeps_threshold_failures_and_reference_display_sign(frozen):
    model, _, _, _ = frozen
    axes = np.eye(8)
    reference = axes[:4]
    target = np.stack([axes[3], -axes[0], axes[4], axes[1]])
    shown, order, table = pooled.match_pooled(reference, target, model)
    np.testing.assert_array_equal(order, [1, 3, 2, 0])
    np.testing.assert_array_equal(table.qualified, [True, True, False, True])
    assert table.loc[0, "signed_correlation"] == -1
    assert table.loc[0, "abs_correlation"] == 1
    assert table.loc[2, "bidirectional_margin"] == 0
    np.testing.assert_array_equal(shown[0], reference[0])


def test_s1_original_normalizer_and_no_transitions_across_gaps(frozen, monkeypatch):
    model, _, readout, transition = frozen
    reference = np.eye(4, 8)
    order = np.array([1, 2, 0, 3])
    maps = reference[np.argsort(order)]
    expected = np.array([-1, 0, 0, 2, -1, 1, 3, 3, -1])
    visits = np.array([2, 0, 0, 2, 2, 1, 3, 3, 3])
    p = SimpleNamespace(units=reference[visits], amplitude=np.array([3., 1., 1., 1., 9., 1., 1., 1., 0.]),
                        valid=np.array([True, True, True, True, True, True, True, True, False]))
    common = expected >= 0
    fd = common.copy()
    fd[2] = False
    scan = SimpleNamespace(prepared=p, common=common, fd_censored=fd)
    inputs = SimpleNamespace(model=model, transition=transition, readout=readout, penalty=0.04)
    real = model.temporal_labels
    normalizers = []

    def normalizer_check(scores, gfp, mask, penalty, **kwargs):
        normalizers.append(kwargs["normalization"])
        return real(scores, gfp, mask, penalty, **kwargs)

    monkeypatch.setattr(model, "temporal_labels", normalizer_check)
    decoded = pooled.decode_scan(inputs, scan, maps, order)
    np.testing.assert_array_equal(decoded["common"][0], expected)
    np.testing.assert_array_equal(decoded["fd"][0], np.where(fd, expected, -1))
    np.testing.assert_allclose(normalizers, p.amplitude[p.valid].var() + p.amplitude[p.valid].mean() ** 2)
    metrics = decoded["common"][1]
    assert len(metrics.block_starts) == 2 and metrics.counts.sum() == 4
    assert metrics.counts[2, 1] == 0  # Invalid TR separates these two states.
    assert metrics.counts[0, 2] == 1 and metrics.counts[1, 3] == 1
    assert decoded["fd"][1].counts[0, 2] == 0
