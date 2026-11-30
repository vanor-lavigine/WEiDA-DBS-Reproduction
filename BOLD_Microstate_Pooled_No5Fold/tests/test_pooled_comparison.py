"""Regression tests of published comparison semantics and the frozen V7 axis."""

from pathlib import Path
import sys

import numpy as np
import pandas as pd
import pytest


EXPERIMENT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(EXPERIMENT / "scripts"))

from pooled_compare_network import CROSSWALK, NETWORK_CODE, frozen_crosswalk, v7_network
from pooled_comparison import Estimate, compare_pair, involved_states, rows_index
from pooled_reporting import table


def test_paired_estimates_preserve_effect_threshold_and_uncertainty():
    original = {"effect": -2.0, "fdr_q": .03, "raw_p": .01, "ci95_low": -3., "ci95_high": -1.}
    pooled = {"effect": -1.5, "fdr_q": .06, "raw_p": .02, "ci95_low": -2., "ci95_high": -.2}
    result = compare_pair(original, pooled, Estimate("effect"), True)
    assert result["效应方向是否一致"] == "是"
    assert result["效应量变化"] == .5
    assert result["显著性是否一致"] == "否"
    assert result["非五折95%CI上限"] == -.2


def test_gate_preserves_numbers_without_equating_unqualified_states():
    original = {"effect": 1.5, "fdr_q": .04}
    pooled = {"effect": 1.8, "fdr_q": .02}
    result = compare_pair(original, pooled, Estimate("effect"), False)
    assert np.isnan(result["效应量变化"])
    assert result["五折效应量"] == 1.5
    assert result["非五折效应量"] == 1.8
    assert result["效应方向是否一致"] == "NA"
    assert result["显著性是否一致"] == "NA"


def test_coverage_significance_respects_frozen_compositional_gate():
    old = {"effect": .02, "fdr_q": .01, "interpret_fdr": True}
    new = {"effect": .02, "fdr_q": .01, "interpret_fdr": False}
    result = compare_pair(old, new, Estimate("effect", significant="interpret_fdr"), True)
    assert result["显著性是否一致"] == "否"


def test_duplicated_keys_and_invalid_crosswalk_are_rejected():
    df = pd.DataFrame({"state": ["M1", "M1"], "effect": [1., 2.]})
    with pytest.raises(ValueError, match="Duplicate aggregate"):
        rows_index(df, ("state",), "aggregate-test")
    assert involved_states({"metric": "duration_4", "term": "delta_P41"}, ("metric", "term")) == {1, 4}
    repo = EXPERIMENT.parent
    module = v7_network(repo / NETWORK_CODE)
    overlap = pd.read_csv(repo / CROSSWALK)
    labels, weights = frozen_crosswalk(overlap, module.CATEGORIES)
    assert labels.roi_index.tolist() == list(range(1, 79))
    np.testing.assert_allclose(weights.sum(axis=1), 1, rtol=0, atol=1e-12)
    with pytest.raises(ValueError, match="missing parcels"):
        frozen_crosswalk(overlap.iloc[1:], module.CATEGORIES)


def test_markdown_escapes_pipe_in_template_correlation_cells():
    result = table(("Variable", "Value"), [("Match", "|r| > 0.6")])
    assert r"\|r\|" in result
