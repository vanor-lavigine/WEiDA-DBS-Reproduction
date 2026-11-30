"""Connect pooled counts and gap-aware labels to the frozen Round 5 kernels."""

from io import BytesIO
import json

import numpy as np
import pandas as pd


def whole_vector(matrices):
    from omnibus import adjust, design, omnibus_result, paired_cells, shrink_covariance
    from round5_io import CFG, NONDIAGONAL

    on, off = paired_cells(matrices, NONDIAGONAL, "p_weida")
    change = on - off
    delta = change.to_numpy(float)
    n, dimensions = delta.shape
    edges = [f"{a}->{b}" for a, b in NONDIAGONAL]
    vector = pd.DataFrame({
        "edge": edges, "from_state": [a for a, _ in NONDIAGONAL], "to_state": [b for _, b in NONDIAGONAL],
        "n_pairs": change.notna().sum().to_numpy(), "mean_on": on.mean().to_numpy(), "mean_off": off.mean().to_numpy(),
        "mean_difference": change.mean().to_numpy(), "ci95_low": np.nan, "ci95_high": np.nan,
    })
    covariance_table = pd.DataFrame({
        "edge_i": np.repeat(edges, dimensions), "edge_j": np.tile(edges, dimensions),
        "n_pairs": n, "sample_covariance": np.nan, "shrunk_covariance": np.nan, "pearson_r": np.nan,
    })
    any_undefined = not np.isfinite(delta).all()
    if any_undefined:
        ridges = [{"ridge": rho, "n_pairs": int(np.isfinite(delta).all(axis=1).sum()), "dimensions": dimensions,
                   "raw_p": np.nan, "status": "undefined_transition_profile_among_registered_pairs"}
                  for rho in CFG["ridge_sensitivity"]]
    else:
        observed, randomized, bootstrap = design(delta, 105)
        ridges = [omnibus_result(observed, randomized, bootstrap, rho, n) | {"status": "ok"}
                  for rho in CFG["ridge_sensitivity"]]
        average, covariance = observed
        low, high = np.quantile(bootstrap[0], (.025, .975), axis=0)
        vector = vector.assign(mean_difference=average, ci95_low=low, ci95_high=high)
        covariance_table = covariance_table.assign(
            sample_covariance=covariance.ravel(), shrunk_covariance=shrink_covariance(covariance, CFG["ridge"]).ravel(),
            pearson_r=np.corrcoef(delta, rowvar=False).ravel(),
        )
    sensitivity = pd.DataFrame(ridges).assign(scope=lambda x: np.where(x.ridge.eq(CFG["ridge"]),
                                                                       "fixed_primary", "fixed_sensitivity"))
    primary = adjust(sensitivity.loc[sensitivity.scope.eq("fixed_primary")].copy()).assign(
        contrast="ON-OFF", method="Round5 pooled A3 WEiDA non-diagonal",
    )
    return {
        "Omnibus_Transition_Results": primary, "Omnibus_Transition_Vector": vector,
        "Omnibus_Transition_Covariance": covariance_table, "Omnibus_Transition_Sensitivity": sensitivity,
    }, change


def mask_only_quality(pairs, scans, module, workspace, private, receipts, lock5, frozen):
    from motion_sensitivity import STATES, MASK_MODE, _counts, _retained

    old = module / "private/imaging_v10/manifests/Input_Hashes.json"
    lock = json.loads(receipts.read_archive(old, lock5).read_bytes())["file_sha256"]
    # Only the listed, exact hashes from the frozen V10 receipt may provide FD and duration exposure.
    def read_v10(name):
        matches = [(name_path, checksum) for name_path, checksum in lock.items()
                   if name_path.replace("\\", "/").endswith("/" + name)]
        if len({checksum for _, checksum in matches}) != 1:
            raise ValueError(f"Expected one frozen V10 input digest for {name}")
        from pathlib import Path

        from motion_sensitivity import _read

        path, expected = next(((path, expected) for path, expected in matches if Path(path).is_file()), matches[0])
        return _read(path, workspace, receipts.files, expected)

    fd_snapshot = json.loads(read_v10("frozen_dvars.json"))
    history = pd.read_csv(BytesIO(read_v10("V4_Scan_Metrics.csv")), float_precision="round_trip")
    history = history.loc[history.method.eq("A3") & history.window.eq("fd_censor")].set_index("scan", verify_integrity=True)
    exposures = module.parent / "BOLD_Microstate_M1_Robustness/results/Scan_Window_Summary.csv"
    old_exposure = pd.read_csv(receipts.read_archive(exposures, lock5))
    old_exposure = old_exposure.loc[old_exposure["mode"].eq(MASK_MODE)].set_index("condition")
    scans = scans.set_index("scan_id", verify_integrity=True)
    quality_rows, quality_meta = [], []
    for pair in pairs.itertuples(index=False):
        for side in ("on", "off"):
            condition = side.upper()
            scan = getattr(pair, side + "_scan_id")
            labels = pd.read_csv(receipts.record(private / "Pooled_State_Sequences" / f"{scan}.csv"))
            np.testing.assert_array_equal(labels.frame, np.arange(210))
            if not labels.state.isin(range(5)).all():
                raise ValueError("Pooled quality mask uses labels outside 0–4")
            canonical = labels.state.to_numpy(int) - 1
            displacement = np.asarray(fd_snapshot[scan]["framewise_displacement"], float)
            dvars = np.asarray(fd_snapshot[scan]["std_dvars"], float)
            if (displacement.shape != dvars.shape or displacement.shape != canonical.shape or
                    not np.isnan(displacement[0]) or not np.isfinite(displacement[1:]).all() or (displacement[1:] < 0).any()):
                raise ValueError("Locked V10 FD or DVARS array does not match the 210-TR clock")
            frozen_visit = frozen.loc[pair.participant_id]
            np.testing.assert_allclose([np.nanmean(displacement), np.nanmean(dvars)],
                                       [frozen_visit[f"{side}_mean_fd"], frozen_visit[f"{side}_std_dvars"]],
                                       atol=1e-12, rtol=0)
            count, n_retained, n_blocks = _counts(_retained(displacement, canonical))
            previous = history.loc[scan]
            if (previous.fold != pair.fold or previous.subject != pair.participant_id or previous.condition != condition
                    or previous.n_labeled_frames != n_retained or scans.loc[scan, "valid_trs_fd"] != n_retained):
                raise ValueError("Pooled retained frames differ from the original V4/V10 quality mask")
            denominator = count.sum(axis=1, keepdims=True)
            probability = np.divide(count, denominator, where=denominator > 0, out=np.full((4, 4), np.nan))
            quality_meta.append({"participant_id": pair.participant_id, "scan_id": scan, "condition": condition,
                                 "original_frames": int((canonical >= 0).sum()), "retained_frames": n_retained,
                                 "valid_blocks": n_blocks, "adjacency_pairs": int(count.sum())})
            quality_rows.extend(
                {"participant_id": pair.participant_id, "scan_id": scan, "condition": condition, "fold": pair.fold,
                 "from_state": source, "to_state": target, "count": int(count[i, j]), "p_weida": probability[i, j]}
                for i, source in enumerate(STATES) for j, target in enumerate(STATES)
            )
    counts = pd.DataFrame(quality_meta)
    totals = counts.groupby("condition")[["original_frames", "retained_frames", "valid_blocks"]].sum()
    np.testing.assert_array_equal(totals, old_exposure.loc[totals.index, [
        "original_frames_total", "retained_frames_total", "contiguous_blocks_total",
    ]])
    return pd.DataFrame(quality_rows), counts


def motion_order(scans, matrices, pairs, module, workspace, private, lock4, lock5, receipts):
    from motion_sensitivity import (EDGES, MASK_MODE, PATHS, _descriptives, _metadata, _models, _quality_changes)
    from round5_io import CFG

    pairs = pairs.sort_values("participant_id", ignore_index=True)
    for relative in ("private/round4/audit/Scan_Order_Audit.csv", "private/round4/audit/Clinical_Scan_Visit_Matching.csv",
                     "private/results/Main_Pairs.csv", "private/results/Date_Verified_Pairs.csv"):
        receipts.read_archive(module / relative, lock5)
    metadata, frozen = _metadata(pairs, module, workspace, receipts.files, lock4)
    original = _quality_changes(matrices, pairs)
    if not metadata.index.equals(original.index):
        raise ValueError("Pooled transition and motion metadata participant keys differ")
    seed, perm, boots = (CFG[key] for key in ("seed", "permutations", "bootstrap_draws"))
    if np.isfinite(original.to_numpy()).all():
        models = _models(original, metadata, seed, perm, boots)
    else:
        registered = [("omnibus_12", "adjusted_intercept"), ("omnibus_12", "covariate_association"),
                      ("P41", "adjusted_intercept"), ("P44", "adjusted_intercept")]
        models = pd.DataFrame([
            {"analysis": analysis, "covariate": covariate, "endpoint": endpoint,
             "n": int(original.loc[:, EDGES if endpoint == "omnibus_12" else [PATHS[endpoint]]].dropna().shape[0]),
             "raw_p": np.nan, "bh_q": np.nan, "holm_p": np.nan, "correction_slot": True, "family_size": 8,
             "status": "undefined_transition_profile_among_registered_pairs"}
            for covariate in ("FD", "std_DVARS") for endpoint, analysis in registered
        ])
    quality, exposure = mask_only_quality(pairs, scans, module, workspace, private, receipts, lock5, frozen)
    quality_delta = _quality_changes(quality, pairs)
    quality_rows = _descriptives(quality_delta, original, metadata.index, MASK_MODE, seed, boots)
    motion = pd.concat([models, pd.DataFrame(quality_rows)], ignore_index=True)

    verified = metadata.index[metadata.order.ne("unverified")]
    subsets = [("all_frozen_pairs", metadata.index), ("verified_scan_order", verified),
               ("legacy_date_verified", metadata.index[metadata.legacy_date_verified]),
               ("round4_both_conditions_same_day", metadata.index[metadata.round4_both_same_day])]
    order_rows = []
    for scenario, group in subsets:
        rows = _descriptives(original, original, group, scenario, seed, boots)
        for row in rows:
            for label, value in (("on_first", "ON first"), ("off_first", "OFF first"), ("order_unverified", "unverified")):
                row[label] = int(metadata.loc[group, "order"].eq(value).sum())
        order_rows.extend(rows)
    interval = metadata.interval_hours.dropna()
    order_rows.extend([
        {"analysis": "scan_interval", "endpoint": "OFF_minus_ON_interval_hours", "n": len(interval), "status": "ok",
         "units": "hours", "effect": float(interval.median()), "interval_min": float(interval.min()),
         "interval_max": float(interval.max()), "note": "median and observed range, temporal order consistent"},
        {"analysis": "order_causal_effect", "endpoint": "omnibus_12", "n": 0, "status": "not_identifiable",
         "note": "all 24 verified orders ON first; one unknown; no opposite-order contrast"},
    ])
    terms = ["original_frames", "retained_frames", "valid_blocks", "adjacency_pairs"]
    audit = {
        "n_pairs": len(pairs), "on_first": int(metadata.order.eq("ON first").sum()),
        "off_first": int(metadata.order.eq("OFF first").sum()), "order_unknown": int(metadata.order.eq("unverified").sum()),
        "order_effect_identifiable": False, "legacy_date_verified": int(metadata.legacy_date_verified.sum()),
        "round4_both_same_day": int(metadata.round4_both_same_day.sum()),
        "round4_both_same_visit": int(metadata.round4_both_same_visit.sum()),
        "head_motion_available_pairs": int(metadata[["FD", "std_DVARS"]].notna().all(axis=1).sum()),
        "std_dvars_source": "mean standardized DVARS (ON minus OFF), fixed V6 variable",
        "quality": {"status": "pooled labels on verified V4/V10 mask-only exposure", "mode": MASK_MODE,
                    "scans": len(exposure), "counts": exposure.groupby("condition")[terms].sum().to_dict("index")},
        "motion_family_slots": 8,
    }
    return motion, pd.DataFrame(order_rows), {
        "Transition_Motion_Order_Pairs": metadata.reset_index(), "Transition_Quality_Exposure": exposure,
        "Transition_Quality_Pooled_Labels_Matrix": quality,
    }, audit


def round5(scans, matrices, scores, module, workspace, private, lock4, lock5, round4, receipts):
    from m4_clinical import run_clinical
    from m4_dynamics import run_m4_dynamics
    from round5_io import CFG
    from row_ilr import p2
    from transition_io import CFG as cfg4

    pairs = scores[["patient_id", "on_scan_id", "off_scan_id", "fold"]].rename(columns={"patient_id": "participant_id"})
    p0, delta = whole_vector(matrices)
    delta.columns = [f"{i}->{j}" for i, j in delta.columns]
    counts = matrices.assign(edge=matrices.from_state + "_" + matrices.to_state).pivot(
        index="scan_id", columns="edge", values="count",
    ).add_prefix("N_").reset_index()
    m4 = run_m4_dynamics(scans.merge(counts, on="scan_id", validate="one_to_one"), matrices,
                         round4["Transition_Group_Comparisons"], seed=CFG["seed"], bootstrap=CFG["bootstrap_draws"])
    private_tables = {"Omnibus_Patient_Vectors": delta.reset_index(), "M4_Dynamics_Patient_Pairs": m4.pop("private_pairs")}
    ilr = p2(matrices)
    motion, order, motion_private, audit = motion_order(scans, matrices, pairs, module, workspace, private, lock4, lock5, receipts)
    clinical = run_clinical(matrices, scores, round4["Transition_Clinical_Associations"], cfg4, CFG)
    return p0 | m4 | ilr | {"Transition_Motion_Sensitivity": motion, "Transition_Order_Sensitivity": order} | clinical, \
        private_tables | motion_private, audit
