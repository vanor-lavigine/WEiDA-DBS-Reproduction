"""Check visit joins, provenance and real frozen-data replay of the pooled adapters."""

import os
from pathlib import Path
import sys

import numpy as np
import pandas as pd
import pytest


SCRIPTS = Path(__file__).resolve().parents[1] / "scripts"
sys.path.insert(0, str(SCRIPTS))

from pooled_statistics import (  # noqa: E402
    REPO, ROUNDS, STATES, V4, Receipts, configure_imports, coverage_pairs, frozen_clinical, read_csv,
    round1_to_3, round4, sha, source_tables, v4_statistics,
)
from pooled_stats_round5 import whole_vector  # noqa: E402


def test_keys_for_coverage_use_condition_specific_scan_id():
    scans = pd.DataFrame({
        "scan_id": ["on_b", "off_b", "on_a", "off_a"],
        "coverage_M1": [.1, .2, .3, .4], "coverage_M2": [.2]*4,
        "coverage_M3": [.2]*4, "coverage_M4": [.5, .4, .3, .2],
    })
    pairs = pd.DataFrame({"on_scan_id": ["on_a", "on_b"], "off_scan_id": ["off_a", "off_b"]})
    outcome = coverage_pairs(scans, pairs)
    np.testing.assert_allclose(outcome.delta_coverage_1, [-.1, -.1])
    np.testing.assert_allclose(outcome.delta_coverage_4, [.1, .1])
    with pytest.raises(KeyError):
        coverage_pairs(scans, pairs.assign(on_scan_id=["missing", "on_b"]))
    with pytest.raises(AssertionError):
        coverage_pairs(scans.assign(coverage_M4=0), pairs)


def test_archived_digest_resolves_full_path_before_duplicate_basename(tmp_path):
    subfolder = tmp_path / "round5"
    subfolder.mkdir()
    expected = subfolder / "Input_Hashes.json"
    expected.write_text("matching source\n", encoding="utf8")
    receipt = Receipts()
    archive = {"/previous/round5/Input_Hashes.json": sha(expected), "/previous/round4/Input_Hashes.json": "0"*64}
    assert receipt.read_archive(expected, archive) == expected
    expected.write_text("changed source\n", encoding="utf8")
    with pytest.raises(ValueError, match="changed during the run"):
        receipt.verify()


@pytest.fixture(scope="module")
def frozen():
    workspace = Path(os.environ.get("WEIDA_POOLED_WORKSPACE", REPO.parent)).resolve()
    transition = workspace / "WEiDA-Behavior-ON-OFF/BOLD_Microstate_Behavior_ON_OFF/private/round4/transition/results"
    v6 = workspace / "WEiDA-DBS-V6/V6_DBS_ON_OFF_Microstate_Dynamics/private/results/Frozen_Cohort_Features.csv"
    required = [transition / f"{name}.csv" for name in (
        "Transition_Counts_All_Scans", "Transition_Matrix_All_Scans", "Frozen_Clinical_Pairs",
    )] + [v6]
    if not all(path.is_file() for path in required):
        pytest.skip("Frozen private A3 caches are required for numerical reproduction")
    configure_imports(workspace)
    scans, matrices, scores, values = (read_csv(path) for path in required)
    return scans, matrices, scores, values


def test_v4_scalar_and_fd_round_trip_on_fivefold_values(frozen):
    scans, matrices, _, values = frozen
    imported = values[["scan", "fd", "switching_rate"] + [f"{kind}_{i}" for kind in ("gev", "dispersion") for i in range(1, 5)]]
    columns = {f"{kind}_{i}": f"{kind}_{state}" for kind in ("gev", "dispersion") for i, state in enumerate(STATES, 1)}
    combined = scans.merge(imported.rename(columns={"scan":"scan_id"} | columns), on="scan_id", validate="one_to_one")
    data = source_tables(combined, matrices).set_index("scan").sort_index()
    original = values.set_index("scan").sort_index()
    for name in ("duration_4", "coverage_4", "occurrence_2", "transition_4_1", "ilr_2"):
        np.testing.assert_allclose(data[name], original[name], atol=1e-13, rtol=0)
    table = v4_statistics(combined, matrices)["Scalar_Group_Comparisons"].set_index(["metric", "contrast"]).sort_index()
    registered = read_csv(V4 / "results/All_Scalar_Results.csv").set_index(["metric", "contrast"]).sort_index()
    pd.testing.assert_index_equal(table.index, registered.index)
    pd.testing.assert_series_equal(table.family_size, registered.family_size)
    np.testing.assert_allclose(table.effect_size, registered.effect_size, atol=1e-12, rtol=0)
    np.testing.assert_allclose(table.fd_cr1_effect, registered.fd_cr1_effect, atol=1e-12, rtol=0)
    for key in [("duration_4", "OFF-HC"), ("duration_2", "ON-OFF"), ("duration_4", "ON-OFF"), ("coverage_4", "ON-OFF")]:
        cols = ["raw_p", "fdr_p", "ci95_low", "ci95_high", "standardized_effect", "fd_permutation_p"]
        np.testing.assert_allclose(table.loc[key, cols].astype(float), registered.loc[key, cols].astype(float),
                                   atol=1e-12, rtol=0)


def test_transitions_replay_fivefold_registered_results(frozen):
    scans, matrices, scores, _ = frozen
    out = round4(scans, matrices, scores)
    original_results = ROUNDS / "round4/transition/results"
    for tablename, columns in (("Transition_Group_Comparisons", ["mean_diff", "raw_p", "fdr_q", "holm_p", "ci95_low", "ci95_high"]),
                               ("Transition_Clinical_Associations", ["rho", "raw_p", "fdr_q", "ci95_low", "ci95_high"])):
        original = read_csv(original_results / f"{tablename}.csv")
        np.testing.assert_allclose(out[tablename][columns], original[columns], atol=1e-12, rtol=0, equal_nan=True)
    vector, _ = whole_vector(matrices)
    cols = ["wald_statistic", "raw_p", "vector_norm", "vector_norm_ci95_low", "vector_norm_ci95_high"]
    frozen_p0 = read_csv(ROUNDS / "round5/results/Omnibus_Transition_Results.csv")
    np.testing.assert_allclose(vector["Omnibus_Transition_Results"][cols], frozen_p0[cols], atol=1e-12, rtol=0)


def assert_numeric_tables(candidate, folder):
    for name, table in candidate.items():
        expected = read_csv(folder / (name.removesuffix(".csv") + ".csv"))
        assert len(table) == len(expected)
        columns = table.select_dtypes(include="number").columns.intersection(expected.columns)
        np.testing.assert_allclose(table[columns], expected[columns], atol=1e-12, rtol=0, equal_nan=True,
                                   err_msg=f"Frozen numerical replay: {name}")


def test_fivefold_round1_to_3_reproduce_linked_model_free_statistics(frozen):
    scans, _, _, _ = frozen
    module, _, _, manual, full, dictionary, _, lock5 = frozen_clinical(REPO.parent, Receipts())
    paths = module / "private/results"
    main, quality = (read_csv(paths / f"{name}_Pairs.csv") for name in ("Main", "Quality"))
    r1, r2, r3, _, _ = round1_to_3(scans, main, quality, manual, full, dictionary)
    # Cohort/accounting reference has no fold-dependent estimate and is verified separately.
    r1.pop("Cohort_Flow")
    for tables, folder in ((r1, ROUNDS), (r2, ROUNDS / "round2"), (r3, ROUNDS / "round3")):
        assert_numeric_tables(tables, folder / "results")


def test_fivefold_m4_coverage_dynamics_row_ilr_and_clinical_replay(frozen):
    from m4_clinical import run_clinical
    from m4_dynamics import run_m4_dynamics
    from round5_io import CFG as round5_config
    from row_ilr import p2
    from transition_io import CFG as round4_config

    scans, matrices, _, _ = frozen
    _, scores, _, _, _, _, _, _ = frozen_clinical(REPO.parent, Receipts())
    reference = ROUNDS / "round4/transition/results"
    old_comparisons = read_csv(reference / "Transition_Group_Comparisons.csv")
    old_associations = read_csv(reference / "Transition_Clinical_Associations.csv")
    m4 = run_m4_dynamics(scans, matrices, old_comparisons, seed=round5_config["seed"],
                         bootstrap=round5_config["bootstrap_draws"])
    m4.pop("private_pairs")
    other = run_clinical(matrices, scores, old_associations, round4_config, round5_config)
    assert_numeric_tables(m4 | p2(matrices) | other, ROUNDS / "round5/results")
