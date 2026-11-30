"""Independently recount pooled outputs and verify the publication bundle."""

import argparse
from collections import Counter
import re
from pathlib import Path

import numpy as np
import pandas as pd
from PIL import Image
from scipy.optimize import linear_sum_assignment
from scipy.stats import false_discovery_control
from statsmodels.stats.multitest import multipletests

from pooled_provenance import (
    EXPERIMENT, MANIFESTS, PRIVATE, REPO, V4, V6, digest, read_json, write_json,
)


RESULTS = EXPERIMENT / "results"
STATES = [f"M{k}" for k in range(1, 5)]
PUBLIC_REPORTS = (
    "Pooled_No5Fold_Methods.md",
    "Pooled_No5Fold_Results.md",
    "FiveFold_vs_No5Fold_Critical_Comparison.md",
    "Final_Recommendation.md",
)
PUBLIC_COMPARISONS = (
    "A3_FiveFold_vs_Pooled_Comparison.csv",
    "A3_Key_Results.csv",
    "Pooled_Network_Annotation.csv",
    "Pooled_Network_Top_ROIs.csv",
    "Pooled_Network_Profile_Comparison.csv",
    "Pooled_Template_Spatial_Comparison.csv",
)
IDENTIFIER = re.compile(r"\bsub[-_](?:HC|STN(?:on|off)?)[-_]?\d+\b", re.IGNORECASE)
MD_LINK = re.compile(r"\[[^\]\n]+\]\(([^)\n]+)\)")
IDENTIFYING_COLUMNS = {
    "patient_id", "participant_id", "scan_id", "subject_id", "on_scan_id", "off_scan_id",
    "patient_name", "scan_datetime", "on_scan_datetime", "off_scan_datetime",
}


def require(expr, reason):
    if not expr:
        raise ValueError(reason)


def csv(path):
    return pd.read_csv(path, encoding="utf-8-sig", float_precision="round_trip")


def equal(first, second, *, tol=1e-12):
    np.testing.assert_allclose(first, second, rtol=0, atol=tol, equal_nan=True)


def template_checks(config):
    maps = csv(RESULTS / "Pooled_Templates.csv").set_index("state", verify_integrity=True)
    require(maps.index.tolist() == [1, 2, 3, 4] and maps.shape == (4, 78)
            and np.isfinite(maps.to_numpy()).all(), "Pooled template shape or values differ")
    equal(np.linalg.norm(maps, axis=1), np.ones(4))
    equal(maps.mean(axis=1), np.zeros(4))
    fold_tables = csv(REPO / "V4_Microstate_Statistical_Significance/results/Fold_Templates.csv")
    reference = fold_tables.loc[fold_tables.fold.eq(0)].set_index("state").loc[maps.index, maps.columns]
    matching = csv(RESULTS / "Pooled_Template_Matching.csv").set_index("state", verify_integrity=True)
    raw = matching[[f"abs_correlation_to_pooled_raw_M{k}" for k in maps.index]].to_numpy()
    rows, columns = linear_sum_assignment(-raw)
    scores = raw[rows, columns]
    equal(scores, matching.abs_correlation)
    equal(scores, np.abs(np.diag(reference.to_numpy() @ maps.to_numpy().T)))
    candidates = raw.copy()
    candidates[rows, columns] = -np.inf
    margins = scores - np.maximum(candidates.max(axis=1), candidates.max(axis=0)[columns])
    equal(margins, matching.bidirectional_margin)
    gate = config["matching"]
    passed = (scores >= gate["min_abs_cosine"]) & (margins >= gate["min_row_and_column_gap"])
    require(np.array_equal(matching.pooled_original_state, columns + 1)
            and np.array_equal(matching.qualified, passed)
            and matching.reference_fold.eq(gate["reference_fold"]).all(),
            "Pooled template assignment or gate flags differ")
    qc = read_json(RESULTS / "Pooled_Training_QC.json")
    require(qc["shared_template_banks"] == config["training_banks"]
            and qc["lambda"] == config["lambda"]
            and qc["training_includes_all_evaluation_scans"]
            and not qc["independent_evaluation"]
            and qc["participant_weights"] == config["scan_weights"],
            "Model QC differs from the effective protocol")
    for key, setting in config["g1_settings"].items():
        require(qc["g1_config"][key] == setting, f"G1 setting differs: {key}")
    audit = pd.DataFrame(qc["initializations"])
    require(len(audit) == audit.initialization.nunique() == config["g1_settings"]["n_init"]
            and audit.selected.sum() == 1 and audit.polished_objective.notna().any(),
            "Initialization diagnostics are incomplete")
    selected = audit.loc[audit.selected, "polished_objective"].iloc[0]
    equal(selected, qc["final_weighted_squared_projection_objective"])
    require(selected >= audit.polished_objective.max() - 1e-12, "Selected G1 solution is not the frozen maximizer")
    return {
        "shared_template_shape": list(maps.shape),
        "fixed_initializations": len(audit),
        "qualified_states": [STATES[index] for index in np.flatnonzero(passed)],
    }


def verify_features(scan, states, tr, suffix=""):
    valid_count = np.count_nonzero(states > 0)
    frames = np.bincount(states, minlength=5)[1:]
    run_starts = (states > 0) & (states != np.r_[0, states[:-1]])
    episodes = np.bincount(states[run_starts], minlength=5)[1:]
    durations = np.divide(tr * frames, episodes, where=episodes > 0, out=np.full(4, np.nan))
    for metric, values in (("duration_seconds", durations), ("coverage", frames / valid_count),
                           ("occurrence_per_second", episodes / (valid_count * tr))):
        equal(values, [getattr(scan, f"{metric}{suffix}_{state}") for state in STATES])
    if not suffix:
        equal(frames, [getattr(scan, f"frames_{state}") for state in STATES])
        equal(episodes, [getattr(scan, f"episodes_{state}") for state in STATES])


def scan_checks(workspace, config, cohort):
    scans = csv(PRIVATE / "Pooled_Scan_Features.csv")
    matrices = csv(PRIVATE / "Pooled_Transition_Matrices.csv")
    weights = csv(PRIVATE / "Pooled_Peak_Weights.csv")
    expected = {condition: cohort[condition] for condition in ("HC", "ON", "OFF")}
    require(scans.condition.value_counts().to_dict() == expected
            and scans.scan_id.is_unique and scans.participant_id.nunique() == cohort["participants"],
            "Pooled scan or participant counts differ from the frozen cohort")
    require(len(weights) == len(scans) and set(weights.scan_id) == set(scans.scan_id)
            and weights.scan_id.is_unique and (weights.gfp_peaks >= 4).all(),
            "GFP peak weight table has missing or invalid scans")
    equal(weights.condition.map(config["scan_weights"]), weights.scan_weight)
    equal(weights.gfp_peaks * weights.peak_weight, weights.scan_weight)
    require(len(matrices) == len(scans) * 16 and set(matrices.scan_id) == set(scans.scan_id)
            and not matrices.duplicated(["scan_id", "from_state", "to_state"]).any(),
            "Individual matrices do not contain 16 unique cells per scan")
    frozen_pairs = csv(workspace / V6 / "private/manifests/ON_OFF_Pair_Manifest.csv")
    patients = scans.loc[scans.condition.isin(["ON", "OFF"])]
    observed_pairs = patients.pivot(index="participant_id", columns="condition", values="scan_id").sort_index()
    prior = frozen_pairs.set_index("participant_id", verify_integrity=True).sort_index()
    require(len(observed_pairs) == cohort["pd_pairs"] and observed_pairs.index.equals(prior.index)
            and observed_pairs.ON.eq(prior.on_scan_id).all()
            and observed_pairs.OFF.eq(prior.off_scan_id).all(),
            "Pooled ON/OFF pairs differ from locked V6 identities")
    seq_dir = PRIVATE / "Pooled_State_Sequences"
    require({path.stem for path in seq_dir.glob("*.csv")} == set(scans.scan_id),
            "Pooled sequence files differ from frozen scan keys")
    motion = read_json(workspace / V4 / "private/frozen_dvars.json")
    transition_groups = matrices.groupby("scan_id", sort=False)
    clock = np.arange(config["acquired_trs"])
    n_valid = n_fd = n_edges = 0
    for scan in scans.itertuples(index=False):
        seq = csv(seq_dir / f"{scan.scan_id}.csv")
        states = seq.state.to_numpy(dtype=int)
        fd_states = seq.fd_censored_state.to_numpy(dtype=int)
        require(len(seq) == len(clock) and np.array_equal(seq.frame, clock)
                and np.isin(states, range(5)).all() and np.isin(fd_states, range(5)).all(),
                "A pooled sequence fails the acquired clock or allowed labels")
        equal(seq.time_seconds, clock * config["tr_seconds"])
        with np.load(workspace / V4 / "private/frames/A3" / f"{scan.scan_id}.npz", allow_pickle=False) as archive:
            common = archive["labels"] >= 0
        require(np.array_equal(states > 0, common) and np.array_equal(seq.valid, common),
                "Pooled and frozen common windows differ")
        fd_window = common.copy()
        rule = config["fd"]
        fd = np.asarray(motion[scan.scan_id]["framewise_displacement"], dtype=float)
        require(fd.shape == clock.shape, "The frozen FD record does not follow the acquired clock")
        for frame in np.flatnonzero(fd > rule["strict_threshold_mm"]):
            fd_window[max(0, frame - rule["preceding_trs"]):frame + rule["following_trs"] + 1] = False
        require(np.array_equal(fd_states > 0, fd_window) and np.array_equal(seq.fd_valid, fd_window),
                "The separately decoded FD window or gaps differ from the frozen rule")
        keep_pairs = common[:-1] & common[1:]
        counts = np.bincount(4 * (states[:-1][keep_pairs] - 1) + states[1:][keep_pairs] - 1,
                             minlength=16).reshape(4, 4)
        rows = transition_groups.get_group(scan.scan_id).set_index(["from_state", "to_state"]).loc[
            pd.MultiIndex.from_product([STATES, STATES])
        ]
        require(rows.condition.eq(scan.condition).all() and rows.participant_id.eq(scan.participant_id).all(),
                "An individual transition matrix has inconsistent scan identifiers")
        equal(rows["count"], counts.ravel())
        denominator = counts.sum(1, keepdims=True)
        p_weida = np.divide(counts, denominator, where=denominator > 0, out=np.full((4, 4), np.nan))
        exit_counts = counts.copy()
        np.fill_diagonal(exit_counts, 0)
        exits = exit_counts.sum(1, keepdims=True)
        p_exit = np.divide(exit_counts, exits, where=exits > 0, out=np.full((4, 4), np.nan))
        np.fill_diagonal(p_exit, np.nan)
        equal(rows.p_weida, p_weida.ravel())
        equal(rows.p_exit, p_exit.ravel())
        blocks = np.count_nonzero(common & ~np.r_[False, common[:-1]])
        require(scan.valid_trs == common.sum() and scan.valid_trs_fd == fd_window.sum()
                and scan.n_blocks == blocks and scan.n_adjacent == counts.sum() == common.sum() - blocks,
                "Common or quality window exposure does not account for every adjacent frame")
        verify_features(scan, states, config["tr_seconds"])
        verify_features(scan, fd_states, config["tr_seconds"], suffix="_fd")
        n_valid += int(common.sum())
        n_fd += int(fd_window.sum())
        n_edges += int(counts.sum())
    size = {
        "scans": len(scans),
        "participants": scans.participant_id.nunique(),
        "verified_pairs": len(observed_pairs),
        "same_window_scans": len(scans),
        "acquired_trs_per_scan": len(clock),
        "common_valid_trs": n_valid,
        "fd_valid_trs": n_fd,
        "adjacent_common_tr_pairs": n_edges,
        "scans_with_valid_transition_recount": len(scans),
        "condition_counts": expected,
    }
    receipt = read_json(REPO / "V6_DBS_ON_OFF_Microstate_Dynamics/manifests/Input_Audit.json")
    require(n_valid == receipt["valid_trs"] and len(scans) == receipt["scans"],
            "The pooled exposure differs from the published V6 A3 receipt")
    return size


def verify_family(table, size, raw="raw_p", adjusted="fdr_q", *, holm=None):
    require(len(table) == size, f"An expected family of {size} has {len(table)} slots")
    p = table[raw]
    require(p.dropna().between(0, 1).all(), "P-value outside [0,1]")
    q = false_discovery_control(p.fillna(1).to_numpy(), method="bh")
    equal(table.loc[p.notna(), adjusted], q[p.notna().to_numpy()])
    if holm is not None:
        adjusted_holm = multipletests(p.fillna(1).to_numpy(), method="holm")[1]
        equal(table.loc[p.notna(), holm], adjusted_holm[p.notna().to_numpy()])


def statistical_checks():
    files = {
        "clinical_paired_R1": ("round1/Clinical_Paired_Results", 5),
        "duration_paired_R1": ("round1/Duration_Paired_Results", 4),
        "duration_clinical_R1": ("round1/Duration_Motor_Associations", 20),
        "coverage_rate_R3": ("round3/Coverage_Clinical_Rate_Associations", 20),
        "coverage_absolute_R3": ("round3/Coverage_Clinical_Absolute_Associations", 20),
        "clinical_transition_R4": ("round4/Transition_Clinical_Associations", 80),
        "clinical_transition_R5": ("round5/M4_Clinical_Associations", 80),
    }
    audit = {}
    for family, (file, size) in files.items():
        verify_family(csv(RESULTS / (file + ".csv")), size)
        audit[family] = size
    sensitivities = csv(RESULTS / "round1/Association_Sensitivities.csv")
    require(sensitivities["sample"].nunique() == 2, "Expected two historical Round1 sensitivity subsets")
    for name, group in sensitivities.groupby("sample"):
        verify_family(group, 20)
        audit[f"duration_clinical_R1_{name}"] = 20
    off = csv(RESULTS / "OFF_HC_Scalar_Comparisons.csv")
    require(set(off.variant) == {"original_common", "fd_censor_s1"}, "OFF–HC duration windows differ")
    for name, group in off.groupby("variant"):
        verify_family(group, 4)
        audit[f"OFF_HC_duration_{name}"] = 4
    scalar = csv(RESULTS / "Scalar_Group_Comparisons.csv")
    require(len(scalar) == 99, "V4 scalar family inventory differs")
    for name, group in scalar.groupby("correction_family"):
        require(group.family_size.nunique() == 1, "A V4 family declares multiple sizes")
        size = int(group.family_size.iloc[0])
        verify_family(group, size, adjusted="fdr_p", holm="holm_p")
        audit[f"V4 {name}"] = size
    transitions = csv(RESULTS / "round4/Transition_Group_Comparisons.csv")
    no_diagonal = transitions.from_state.ne(transitions.to_state)
    require(set(transitions.method) == {"WEiDA", "ExitConditional"}
            and transitions.loc[~no_diagonal, "raw_p"].isna().all()
            and (~no_diagonal).sum() == 12, "Round4 transition families or diagonal scope differ")
    for name, table in transitions.loc[no_diagonal].groupby("method"):
        require(table.contrast.value_counts().to_dict() == {"OFF-HC": 12, "ON-OFF": 12, "ON-HC": 12},
                "A Round4 comparison is missing off-diagonal paths")
        verify_family(table, 36, holm="holm_p")
        audit[f"R4_{name}"] = 36
    for name, file, size, adjusted in (
        ("R5_Wald", "Omnibus_Transition_Results", 1, "fdr_q"),
        ("R5_ILR", "Transition_ILR_Omnibus", 5, "fdr_q"),
        ("R5_motion", "Transition_Motion_Sensitivity", 8, "bh_q"),
        ("R5_joint", "M4_Joint_Response_Analysis", 1, "fdr_q"),
        ("R5_baseline", "M4_Baseline_Adjusted_Models", 7, "fdr_q"),
    ):
        frame = csv(RESULTS / f"round5/{file}.csv")
        verify_family(frame.loc[frame.family_size.eq(size)], size, adjusted=adjusted, holm="holm_p")
        audit[name] = size
    wald = csv(RESULTS / "round5/Omnibus_Transition_Results.csv").iloc[0]
    require(wald.dimensions == 12 and wald.n_pairs == 25 and wald.permutations == 10000
            and wald.ridge == 0.10, "Round5 primary test dimensions, draws, or fixed shrinkage differ")
    equal(wald.raw_p, (1 + wald.extreme_permutations) / (1 + wald.permutations))
    sensitivity = csv(RESULTS / "round5/Omnibus_Transition_Sensitivity.csv")
    require({0.0, 0.05, 0.10, 0.20}.issubset(set(sensitivity.ridge.dropna())),
            "A frozen fixed-ridge sensitivity is missing")
    round5 = read_json(RESULTS / "Pooled_Statistics_QC.json")
    order = round5["motion_order"]
    require(order["on_first"] == 24 and order["off_first"] == 0 and order["order_unknown"] == 1
            and order["round4_both_same_visit"] == 0 and not order["order_effect_identifiable"],
            "Order or synchronous score limitation differs from the frozen audit")
    return {"verified_test_family_slots": audit, "primary_wald_dimensions": int(wald.dimensions)}


def publication_checks():
    reports = [EXPERIMENT / "reports" / name for name in PUBLIC_REPORTS]
    comparisons = [RESULTS / name for name in PUBLIC_COMPARISONS]
    for path in (*reports, *comparisons):
        require(path.is_file() and path.stat().st_size > 100, f"Public output missing or empty: {path.name}")
    for path in reports:
        for target in MD_LINK.findall(path.read_text(encoding="utf-8")):
            if target.startswith(("https://", "http://", "#")):
                continue
            require((path.parent / target.split("#", 1)[0]).is_file(),
                    f"Broken result link in {path.name}: {target}")
    full = csv(RESULTS / "A3_FiveFold_vs_Pooled_Comparison.csv")
    required_columns = {
        "指标", "对比组", "五折均值", "非五折均值", "五折效应量", "非五折效应量",
        "五折原始P", "非五折原始P", "五折校正P", "非五折校正P", "效应方向是否一致",
        "效应量变化", "显著性是否一致", "95%CI", "解释",
    }
    require(required_columns.issubset(full.columns) and len(full) > 0 and full["解释"].notna().all(),
            "The full comparison table lacks its required schema or explanations")
    key = csv(RESULTS / "A3_Key_Results.csv")
    require(len(key) == 10, "Key result table needs ten rows")
    figures = sorted((EXPERIMENT / "figures").glob("Figure_*.png"))
    require(len(figures) == 7, "Expected seven verified comparison figures")
    for path in figures:
        with Image.open(path) as figure:
            require(figure.width >= 500 and figure.height >= 350, f"Figure resolution too small: {path.name}")
            figure.verify()
    count = Counter()
    for folder in (RESULTS, MANIFESTS, EXPERIMENT / "reports"):
        for path in sorted(folder.rglob("*")):
            if not path.is_file():
                continue
            require(not path.is_symlink() and path.stat().st_size > 0, f"Invalid public output: {path.name}")
            if path.suffix in {".csv", ".md", ".json", ".tsv"}:
                data = path.read_text(encoding="utf-8-sig")
                require(not IDENTIFIER.search(data), f"Possible participant identifier in {path.name}")
            if path.suffix in {".csv", ".tsv"}:
                table = pd.read_csv(path, sep="\t" if path.suffix == ".tsv" else ",", nrows=0)
                require(not IDENTIFYING_COLUMNS.intersection(table.columns.str.lower()),
                        f"Participant-level column in public {path.name}")
            if path.name not in {"Pooled_Run_Manifest.json", "Pooled_Verification.json"}:
                count[folder.name] += 1
    return {"reports": len(reports), "comparison_figures": len(figures), "key_results": len(key),
            "comparison_result_rows": len(full),
            "additional_public_inventory_counts": dict(count)}


def verify_model(workspace):
    protocol = read_json(EXPERIMENT / "configs/protocol.json")
    return {**template_checks(protocol["analysis"]), **scan_checks(workspace, protocol["analysis"], protocol["cohort"])}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workspace", type=Path, required=True)
    parser.add_argument("--model-only", action="store_true")
    args = parser.parse_args()
    audit = verify_model(args.workspace.resolve())
    if not args.model_only:
        audit.update(statistical_checks())
        audit.update(publication_checks())
    output = (PRIVATE / "Pooled_Model_Verification.json" if args.model_only
              else MANIFESTS / "Pooled_Verification.json")
    write_json(output, audit)
    print(f"Verified {audit['scans']} scans, {audit['verified_pairs']} pairs and {audit['same_window_scans']} windows.")


if __name__ == "__main__":
    main()
