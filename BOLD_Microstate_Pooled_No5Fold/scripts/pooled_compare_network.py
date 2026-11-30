"""Describe pooled templates with the frozen V7 AAL78/Yeo7 crosswalk."""

import importlib.util
import json
import sys

import numpy as np
import pandas as pd


V7 = "BOLD_Microstate_Mechanistic_Decomposition"
V4 = "V4_Microstate_Statistical_Significance"
CROSSWALK = f"{V7}/results/AAL78_Yeo7_Overlap.csv"
NETWORK_CODE = f"{V7}/scripts/network.py"
FOLD_TEMPLATES = f"{V4}/results/Fold_Templates.csv"
REFERENCE_TEMPLATES = f"{V4}/results/Reference_Templates.csv"
IDENTIFICATION = f"{V4}/workflow/source/V4_BOLD_Microstate_Reliability/configs/protocol.json"
FROZEN_NETWORK_FILES = (
    CROSSWALK, NETWORK_CODE, FOLD_TEMPLATES, REFERENCE_TEMPLATES, IDENTIFICATION,
    f"{V7}/results/Microstate_Network_Annotation.csv",
    f"{V7}/results/Microstate_Network_Stability.csv",
)
SHARES = (
    "absolute_weight", "squared_weight", "absolute_share_whole_template",
    "squared_share_whole_template", "absolute_share_among_yeo7", "squared_share_among_yeo7",
)


def v7_network(path):
    spec = importlib.util.spec_from_file_location("frozen_v7_network", path)
    module = importlib.util.module_from_spec(spec)
    previous = sys.dont_write_bytecode
    try:
        sys.dont_write_bytecode = True
        spec.loader.exec_module(module)
    finally:
        sys.dont_write_bytecode = previous
    return module


def frozen_crosswalk(table, categories):
    labels = (table[["roi_index", "roi", "hemisphere", "region"]].drop_duplicates()
              .sort_values("roi_index").rename(columns={"roi": "Name", "hemisphere": "Hemi", "region": "Region"}))
    if labels.roi_index.tolist() != list(range(1, 79)) or not labels.Name.is_unique:
        raise ValueError("Frozen V7 crosswalk must identify the 78 original AAL parcels in index order")
    if len(table) != len(labels) * len(categories) or set(table.category) != set(categories):
        raise ValueError("Frozen V7 crosswalk is missing parcels or annotation categories")
    fractions = (table.pivot(index="roi_index", columns="category", values="fraction_of_parcel")
                 .loc[labels.roi_index, list(categories)].to_numpy(dtype=float))
    if not np.isfinite(fractions).all() or np.any(fractions < 0):
        raise ValueError("Crosswalk fractions must be finite, nonnegative voxel fractions")
    np.testing.assert_allclose(fractions.sum(axis=1), 1, rtol=0, atol=1e-12)
    return labels, fractions


def top_rois(annotations):
    ordered = (annotations.loc[annotations.scope.eq("roi")]
               .sort_values(["fold", "state", "absolute_weight"], ascending=[True, True, False], kind="stable"))
    top = ordered.groupby(["fold", "state"], sort=False).head(10).copy()
    top.insert(2, "absolute_rank", top.groupby(["fold", "state"], sort=False).cumcount() + 1)
    return top[["fold", "state", "absolute_rank", "roi", "hemisphere", "region", "signed_roi_weight",
                "absolute_weight", "absolute_share_whole_template", "squared_share_whole_template"]]


def network_profiles(annotations):
    rows = annotations.loc[annotations.scope.eq("network"), ["fold", "state", "category", *SHARES]]
    keys = ["state", "category"]
    old = rows.loc[rows.fold.ne(-1)]
    old_range = old.groupby(keys, sort=False)[list(SHARES)].agg(["mean", "min", "max"])
    old_range.columns = [f"five_fold_{summary}_{name}" for name, summary in old_range.columns]
    reference = old.loc[old.fold.eq(0)].drop(columns="fold").set_index(keys).add_prefix("fold0_")
    current = rows.loc[rows.fold.eq(-1)].drop(columns="fold").set_index(keys).add_prefix("pooled_")
    combined = reference.join(old_range, validate="one_to_one").join(current, validate="one_to_one")
    for field in SHARES:
        combined[f"pooled_minus_five_fold_{field}"] = combined[f"pooled_{field}"] - combined[f"five_fold_mean_{field}"]
    return combined.reset_index()


def analyze_networks(repo, pooled, matching):
    network = v7_network(repo / NETWORK_CODE)
    labels, fractions = frozen_crosswalk(pd.read_csv(repo / CROSSWALK), network.CATEGORIES)
    roi_names = labels.Name.tolist()
    if list(pooled.columns) != ["state", *roi_names] or pooled.state.tolist() != [1, 2, 3, 4]:
        raise ValueError("Pooled template order differs from the 4 × 78 frozen atlas axis")
    if matching.state.tolist() != [1, 2, 3, 4] or not matching.reference_fold.eq(0).all():
        raise ValueError("Expected four pooled assignment records in fold-zero reference order")
    vectors = pooled[roi_names].to_numpy()
    np.testing.assert_allclose(np.linalg.norm(vectors, axis=1), 1, rtol=0, atol=1e-12)
    np.testing.assert_allclose(vectors.mean(axis=1), 0, rtol=0, atol=1e-12)
    original = network.templates(labels)
    pooled_v7 = pooled.assign(fold=-1, original_state=matching.pooled_original_state.to_numpy(),
                              stable=matching.qualified.to_numpy(dtype=bool))
    all_templates = pd.concat([original, pooled_v7], ignore_index=True)
    annotations = network.annotation(all_templates, labels, fractions)
    frozen_annotations = pd.read_csv(repo / V7 / "results/Microstate_Network_Annotation.csv")
    keys = ["fold", "state", "scope", "category", "roi"]
    cols = [*keys, "signed_roi_weight", *SHARES]
    pd.testing.assert_frame_equal(
        annotations.loc[annotations.fold.ne(-1), cols].reset_index(drop=True), frozen_annotations[cols],
        check_exact=False, rtol=1e-12, atol=1e-12,
    )
    gate = json.loads((repo / IDENTIFICATION).read_text(encoding="utf-8-sig"))["identification"]
    np.testing.assert_allclose(matching.min_abs_correlation, gate["min_abs_cosine"], rtol=0, atol=1e-12)
    np.testing.assert_allclose(matching.min_bidirectional_margin, gate["min_row_and_column_gap"], rtol=0, atol=1e-12)
    spatial = pd.DataFrame([
        item for fold in range(5)
        for item in network.comparison(all_templates, roi_names, fractions, -1, fold, gate, "pooled_to_frozen_fold")
    ])
    reference = spatial.loc[spatial.fold_j.eq(0)]
    np.testing.assert_allclose(reference.absolute_spatial_pearson, matching.abs_correlation, rtol=0, atol=1e-12)
    np.testing.assert_allclose(reference.hungarian_bidirectional_margin, matching.bidirectional_margin, rtol=0, atol=1e-12)
    np.testing.assert_array_equal(reference.hungarian_original_gate_pass, matching.qualified)
    # The pooled state labels always follow the fold-zero assignment, even if a gate fails.
    spatial["fold0_match_qualified"] = spatial.state.map(matching.set_index("state").qualified)
    profiles = network_profiles(annotations)
    profiles["fold0_match_qualified"] = profiles.state.map(matching.set_index("state").qualified)
    old_stability = pd.read_csv(repo / V7 / "results/Microstate_Network_Stability.csv")
    return {
        "roi_names": roi_names, "templates": all_templates,
        "annotations": annotations.loc[annotations.fold.eq(-1)].reset_index(drop=True),
        "top_rois": top_rois(annotations), "profiles": profiles, "spatial": spatial,
        "fivefold_stability": old_stability.loc[old_stability.comparison.eq("all_distinct_pairs")].copy(),
        "network_categories": network.CATEGORIES,
    }
