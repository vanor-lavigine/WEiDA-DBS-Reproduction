"""Train one shared A3 state bank and backfit the frozen 210-TR acquisition clocks."""

import argparse
from dataclasses import dataclass
import gzip
from hashlib import sha256
import importlib
from io import BytesIO
import json
import os
from pathlib import Path
import subprocess
import sys

import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits


EXPERIMENT = Path(__file__).resolve().parents[1]
REPO = EXPERIMENT.parent
BRANCH = "experiment/a3-pooled-no5fold-20261130"
V4 = REPO / "V4_Microstate_Statistical_Significance"
V6 = REPO / "V6_DBS_ON_OFF_Microstate_Dynamics"
ONOFF = REPO / "BOLD_Microstate_Behavior_ON_OFF"
K = 4
TR = 2.1
ACQUIRED_TRS = 210
STATES = ("M1", "M2", "M3", "M4")
COUNTS = {"HC": 15, "OFF": 25, "ON": 25}
PAIR_COLUMNS = ["participant_id", "on_scan_id", "off_scan_id", "on_valid_frames", "off_valid_frames"]
MOTION_COLUMNS = ["fd", "qc_fd", "high_fd_fraction", "mean_std_dvars", "median_std_dvars",
                  "mean_raw_dvars", "n_dvars", "rank4_residual_fraction",
                  "median_relative_roi_roughness", "p90_relative_roi_roughness"]
TEXT_SUFFIXES = {".py", ".csv", ".md", ".json", ".yml"}


class InputFiles:
    """Record raw checksums and accept line-ending normalization for locked text."""

    def __init__(self):
        self.hashes = {}

    def read(self, path, expected=None):
        path = path.resolve(strict=True)
        body = path.read_bytes()
        actual = sha256(body).hexdigest()
        if expected is not None and actual != expected:
            if path.suffix.lower() not in TEXT_SUFFIXES or sha256(body.replace(b"\r\n", b"\n")).hexdigest() != expected:
                raise ValueError(f"Frozen SHA-256 mismatch: {path}")
        self.hashes[str(path)] = actual
        return body

    def json(self, path, expected=None):
        return json.loads(self.read(path, expected))

    def csv(self, path, expected=None, **kwargs):
        return pd.read_csv(BytesIO(self.read(path, expected)), float_precision="round_trip", **kwargs)


@dataclass(frozen=True)
class FrozenScan:
    scan_id: str
    participant_id: str
    condition: str
    fold: int
    source_input_trs: int
    motion: dict
    prepared: object
    common: np.ndarray
    fd_censored: np.ndarray


@dataclass(frozen=True)
class FrozenInputs:
    model: object
    readout: object
    transition: object
    scans: list[FrozenScan]
    reference: np.ndarray
    roi_names: list[str]
    penalty: float
    hashes: dict[str, str]
    audit: dict


def import_frozen(name, expected):
    module = importlib.import_module(name)
    if Path(module.__file__).resolve() != expected.resolve():
        raise ImportError(f"Resolved {name} outside its frozen file: {expected}")
    return module


def frozen_implementations(files, workspace, freeze):
    historical = workspace / "WEiDA-DBS-V4"
    v3 = historical / "V3_BOLD_Microstate_Method_Optimization"
    reliability = historical / "V4_BOLD_Microstate_Reliability"
    historical_v4 = historical / V4.name
    for entry in freeze["local_dependencies"]:
        files.read(workspace / entry["path"], entry["sha256"])
    public = {row["path"]: row["sha256"] for row in freeze["public_files"]}
    files.read(historical_v4 / "scripts/micro_inputs.py", public["scripts/micro_inputs.py"])
    old_transition = ONOFF / "round4/transition"
    transition_file = old_transition / "scripts/transition_sources.py"
    receipt = files.json(old_transition / "results/Transition_Run_Manifest.json")
    files.read(transition_file, receipt["scripts_sha256"][transition_file.name])

    # The frozen Numba kernels use disk caching. Direct it away from the old worktrees.
    cache = EXPERIMENT / "private/numba"
    cache.mkdir(parents=True, exist_ok=True)
    os.environ["NUMBA_CACHE_DIR"] = str(cache)
    os.environ["WEIDA_105_ROOT"] = str(workspace)
    sys.dont_write_bytecode = True
    sys.path[:0] = [str(reliability / "scripts"), str(v3 / "scripts"),
                    str(historical_v4 / "scripts"), str(transition_file.parent)]
    model = import_frozen("v4_models", reliability / "scripts/v4_models.py")
    source = import_frozen("input_data", v3 / "scripts/input_data.py")
    readout = import_frozen("micro_inputs", historical_v4 / "scripts/micro_inputs.py")
    transition = import_frozen("transition_sources", transition_file)
    return model, source, readout, transition


def baseline_sources(workspace):
    """Authenticate original inputs and replay the frozen mask for every real scan."""
    files = InputFiles()
    freeze = files.json(V4 / "workflow/Freeze_Manifest.json")
    public = {entry["path"]: entry["sha256"] for entry in freeze["public_files"]}
    archived = {entry["path"]: entry["sha256"] for entry in freeze["local_archive_files"]}
    model, source, readout, transition = frozen_implementations(files, workspace, freeze)
    protocol = files.json(V4 / "configs/protocol.json", public["configs/protocol.json"])
    receipts = files.json(ONOFF / "round2/results/Round2_Run_Manifest.json")["checks"]["v6_sources"]["verified_sha256"]
    v6_protocol = files.json(V6 / "configs/protocol.json", receipts["V6 protocol.json"])
    v6_audit = files.json(V6 / "manifests/Input_Audit.json", receipts["V6 Input_Audit.json"])
    penalty = protocol["lambda"]
    if (v6_protocol["baseline"] != transition.V6_BASELINE or model.METHODS["A3"] != ("G1", "S1")
            or protocol["reference_fold"] != 0 or penalty != 0.04 or source.BANDS["F1"] is not None
            or model.CONFIG["cohort"]["normalization"] != "N0"
            or model.CONFIG["cohort"]["polarity"] != "insensitive"
            or model.CONFIG["participant_weight"] != {"HC": 1, "OFF": 0.5, "ON": 0.5}
            or any(model.CONFIG["g1"][key] != val for key, val in
                   {"seed": 961407, "n_init": 50, "max_iter": 240}.items())):
        raise ValueError("The archived A3 fit, template-matching and backfit settings differ")

    hist = workspace / "WEiDA-DBS-V4"
    archive = hist / "V4_BOLD_Microstate_Reliability/private"
    def pinned(path):
        return archived[path.relative_to(workspace).as_posix()]

    gate = hist / "V3_BOLD_Microstate_Method_Optimization/manifests/provenance_gate.json"
    provenance = files.json(gate, pinned(gate))
    if not provenance["pd_comparable"] or not provenance["hc_comparable"]:
        raise ValueError("The original V3 provenance decision does not admit this cohort")
    v6_private = workspace / "WEiDA-DBS-V6" / V6.name / "private"
    cohort = files.csv(v6_private / "results/Frozen_Cohort_Features.csv", receipts["Frozen_Cohort_Features.csv"])
    pairs = files.csv(v6_private / "manifests/ON_OFF_Pair_Manifest.csv", receipts["ON_OFF_Pair_Manifest.csv"],
                      usecols=PAIR_COLUMNS)
    original = files.csv(hist / V4.name / "private/Subject_Level_Microstate_Features.csv",
                         v6_audit["original_feature_table_sha256"])
    clock = files.csv(source.FROZEN, receipts["input_manifest.csv"]).set_index("scan")
    transition.check_scan_keys(cohort, original, clock, pairs)
    cohort = cohort.set_index("scan", verify_integrity=True)
    atlas = workspace / "WEiDA-DBS-V3/V3_BOLD_Microstate_Method_Optimization/manifests/ROI_Axis.csv"
    roi_names = files.csv(atlas, pinned(atlas)).AAL78.tolist()
    prior = files.csv(V4 / "results/Fold_Templates.csv", public["results/Fold_Templates.csv"])
    if (len(roi_names) != 78 or len(set(roi_names)) != 78 or prior.columns[4:].tolist() != roi_names
            or not v6_audit["template_sha256"] == receipts["Fold_Templates.csv"] == public["results/Fold_Templates.csv"]):
        raise ValueError("The published template checksum or AAL78 axis differs")
    reference = prior.loc[prior.fold.eq(0)].sort_values("state")
    if reference.state.tolist() != [1, 2, 3, 4] or not reference.stable.eq(True).all():
        raise ValueError("Missing qualified reference fold 0 states")
    reference = reference[roi_names].to_numpy(float)
    banks = archive / "V4_Maps.npz"
    with np.load(BytesIO(files.read(banks, pinned(banks))), allow_pickle=False) as stored:
        g0, g1 = stored["G0"], stored["G1"]
    for value in (g0, g1):
        if value.shape != (5, K, len(roi_names)) or not np.isfinite(value).all():
            raise ValueError("Frozen template bank shape or values differ")
    np.testing.assert_allclose(reference, g1[0], atol=1e-14, rtol=0)

    stage_path = hist / "V3_BOLD_Microstate_Method_Optimization/manifests/stage_a_input_hashes.json"
    stage = files.json(stage_path)
    for path in (source.HISTORY, source.AUDIT, source.ARCHIVE / "_transfer/source-sha256.json",
                 source.ARCHIVE / "_transfer/hc-source-sha256.json"):
        files.read(path, stage[path.name])
    scans = sorted(source.load_scans(), key=lambda scan: scan["scan"])
    np.testing.assert_array_equal([scan["scan"] for scan in scans], sorted(cohort.index))
    np.testing.assert_array_equal(model.folds(scans, seed=model.CONFIG["fivefold_seed"]),
                                  cohort.loc[[scan["scan"] for scan in scans], "fold"])
    with gzip.open(source.AUDIT, "rt", encoding="utf-8") as stream:
        motion_by_scan = {row["label"]: np.asarray(row["confounds"]["motion_fd"], float)
                          for row in json.load(stream)["scans"] if row.get("confounds")}

    label_entry, = [item for item in freeze["local_archive_collections"]
                    if item["role"] == "A3 archived leave-out backfits"]
    labels_root = workspace / label_entry["path"]
    label_files = list(labels_root.glob(label_entry["glob"]))
    if len(label_files) != label_entry["count"] or {path.stem for path in label_files} != set(cohort.index):
        raise ValueError(f"Expected exactly 65 frozen windows in {labels_root}")
    old_feature_path = archive / "V4_Scan_Metrics.csv"
    old_fd = files.csv(old_feature_path, pinned(old_feature_path), low_memory=False)
    old_fd = old_fd.loc[old_fd.method.eq("A3") & old_fd.window.eq("fd_censor")].set_index("scan", verify_integrity=True)
    label_digest = sha256()
    roi_digest = sha256()
    window_digest = sha256()
    result = []
    for scan in scans:
        name = scan["scan"]
        row = cohort.loc[name]
        if (row.condition, row.subject) != (scan["condition"], scan["subject"]):
            raise ValueError("Frozen ROI scan and V6 identity or group disagree")
        np.testing.assert_allclose(scan["fd"], row[["fd", "qc_fd"]].to_numpy(float), atol=1e-14, rtol=0)
        roi_file = (source.ARCHIVE / "PD_DBS_zcc/derivatives/fmripost" / name
                    / f"{name}_BOLD_AAL1ctx_MNI_basic36_sm6.csv")
        roi_hash = sha256(files.read(roi_file, scan["roi_sha256"])).digest()
        roi_digest.update(roi_file.name.encode("utf-8") + b"\0" + roi_hash)
        label_path = labels_root / f"{name}.npz"
        label_bytes = files.read(label_path)
        label_digest.update(label_path.name.encode("utf-8") + b"\0" + sha256(label_bytes).digest())
        # Prepare each scan on its original acquisition clock, before selecting GFP peaks.
        p = model.prepare(source.transform(scan["x"], "F1"), "N0")
        h = int(row.fold)
        old_scores = np.abs(p.units @ g1[h].T)
        common = (model.peak_labels(p, np.abs(p.units @ g0[h].T)) >= 0)
        common &= model.peak_labels(p, old_scores) >= 0
        norm = np.mean(p.amplitude[p.valid] ** 2)
        with np.load(BytesIO(label_bytes), allow_pickle=False) as saved:
            if saved["labels"].shape != (ACQUIRED_TRS,):
                raise ValueError("The archived labels do not preserve 210 acquisition frames")
            frozen_common = saved["labels"] >= 0
            np.testing.assert_array_equal(common, frozen_common, err_msg="Original common window changed")
            np.testing.assert_array_equal(model.temporal_labels(old_scores, p.amplitude, frozen_common,
                                                                penalty, normalization=norm), saved["labels"])
            np.testing.assert_allclose(p.amplitude, saved["gfp"], atol=1e-12, rtol=0)
            np.testing.assert_allclose(old_scores, saved["corr"], atol=1e-12, rtol=0)
        fd_censored = frozen_common & model.fd_mask(motion_by_scan[name])
        if (not np.all(p.valid[frozen_common]) or frozen_common.sum() != row.valid_frames
                or fd_censored.sum() != old_fd.at[name, "n_labeled_frames"]):
            raise ValueError("Original common or motion-censored exposure differs")
        window_digest.update(np.packbits(frozen_common).tobytes())
        result.append(FrozenScan(name, row.subject, row.condition, h, int(row.input_frames),
                                 {key: row[key] for key in MOTION_COLUMNS}, p, frozen_common, fd_censored))

    if (label_digest.hexdigest() != label_entry["sha256"] or label_entry["sha256"] != v6_audit["labels"]["sha256"]
            or sum(int(scan.common.sum()) for scan in result) != v6_audit["valid_trs"]):
        raise ValueError("Frozen A3 clock or label collection SHA-256 differs")
    audit = {
        "scans": len(result), "scans_per_condition": COUNTS, "participants": cohort.subject.nunique(),
        "verified_on_off_pairs": len(pairs), "acquired_trs_per_scan": ACQUIRED_TRS,
        "common_valid_trs": int(v6_audit["valid_trs"]),
        "fd_censored_valid_trs": sum(int(scan.fd_censored.sum()) for scan in result),
        "original_fold_array_replayed_for_identity_audit": True,
        "frozen_common_window_and_s1_replayed_scans": len(result),
        "frozen_fd_censor_exposure_replayed_scans": len(result),
        "archived_label_collection_sha256": label_digest.hexdigest(),
        "common_window_collection_sha256": window_digest.hexdigest(),
        "roi_input_collection_sha256": roi_digest.hexdigest(),
        "published_fold_templates_sha256_lf": public["results/Fold_Templates.csv"],
    }
    return FrozenInputs(model, readout, transition, result, reference, roi_names, penalty, files.hashes, audit)


def fit_g1_with_audit(x, w, model):
    """Instrument the frozen batched G1 loop, retaining its kernels and selection order."""
    cfg = model.CONFIG["g1"]
    max_iter = cfg["max_iter"]
    prob = w / w.sum()
    rng = np.random.default_rng(cfg["seed"])
    seeds = np.array([rng.choice(len(x), K, p=prob, replace=False) for _ in range(cfg["n_init"])])
    xs = np.ascontiguousarray(x, dtype=np.float32)
    weights = np.asarray(prob, np.float32)
    active_ids = np.arange(len(seeds))
    centers = xs[seeds]
    previous = np.full((len(x), len(seeds)), -1, np.int16)
    obj_old = np.full(len(seeds), np.nan)
    partitions = {}
    starts = [{"initialization": i + 1, "polished_objective": None, "selected": False}
              for i in active_ids.tolist()]
    for step in range(1, max_iter + 1):
        n_active = len(centers)
        if n_active == 0:
            break
        projections = (xs @ centers.reshape(-1, xs.shape[1]).T).reshape(len(xs), n_active, K)
        directions, labels, sizes, obj, changed = model._projection_updates(projections, weights, previous)
        update = (directions.reshape(len(xs), -1).T @ xs).reshape(centers.shape)
        norm = np.linalg.norm(update, axis=2, keepdims=True)
        good = (sizes > 0).all(1) & (norm[:, :, 0] > 0).all(1)
        update /= np.maximum(norm, np.finfo(np.float32).tiny)
        diff = np.linalg.norm(update - centers, axis=2).max(axis=1)
        close = np.abs(obj - obj_old) <= cfg["relative_objective_tolerance"] * np.maximum(obj, 1e-12)
        done = good & ((changed == 0) | ((diff <= cfg["axis_tolerance"]) & close))
        for index in np.flatnonzero(done):
            canonical = model._partition(labels[:, index])
            key = canonical.tobytes()
            if key not in partitions:
                partitions[key] = (canonical, [])
            partitions[key][1].append(int(active_ids[index]))
        for index in np.flatnonzero(done | ~good | (step == max_iter)):
            if not good[index]:
                status = "empty_cluster_or_zero_update"
            elif done[index]:
                status = "assignment_stable" if changed[index] == 0 else "axis_and_objective_tolerances"
            else:
                status = "iteration_limit"
            starts[active_ids[index]].update(power_iterations=step, power_status=status,
                                             power_objective=float(obj[index]), changed_assignments=int(changed[index]),
                                             largest_axis_update=float(diff[index]))
        active = good & ~done
        if not active.any():
            break
        centers, previous, obj_old = update[active], labels[:, active].copy(), obj[active]
        active_ids = active_ids[active]

    best = None
    best_score = -np.inf
    winner = None
    polished = 0
    converged = sum(len(ids) for _, ids in partitions.values())
    for partition, (labels, ids) in enumerate(partitions.values(), start=1):
        exact = model._exact_axes(x, w, labels, max_iter)
        for index in ids:
            starts[index].update(power_partition=partition, polished_objective=None if exact is None else exact[1],
                                 polish_status="failed" if exact is None else "converged")
        if exact is not None:
            polished += 1
            maps, score = exact
            if score > best_score + 1e-12:
                best, best_score, winner = maps, score, ids[0]
    if best is None:
        raise RuntimeError(f"G1 had no converged weighted solution ({converged}/{len(seeds)} power starts)")
    starts[winner]["selected"] = True
    for item in starts:
        item.setdefault("polish_status", "ineligible")
    return model.Fit(model.orient_axes(best), converged, best_score, polished), starts


def match_pooled(reference, maps, model):
    """Use the archived absolute Hungarian match, with its bidirectional ambiguity gate."""
    order, matched, margin, qualified = model.pair_match(reference, maps)
    score = reference @ maps.T
    assigned_signed = score[np.arange(K), order]
    signs = np.where(assigned_signed < 0, -1, 1)
    identification = model.CONFIG["identification"]
    matching = pd.DataFrame({
        "state": np.arange(1, K + 1), "pooled_original_state": order + 1, "reference_fold": 0,
        "signed_correlation": assigned_signed, "display_polarity": signs, "abs_correlation": matched,
        "bidirectional_margin": margin, "qualified": qualified,
        "min_abs_correlation": identification["min_abs_cosine"],
        "min_bidirectional_margin": identification["min_row_and_column_gap"],
        **{f"abs_correlation_to_pooled_raw_M{i+1}": np.abs(score[:, i]) for i in range(K)},
    })
    return maps[order] * signs[:, None], order, matching


def decode_scan(inputs, scan, maps, order):
    p = scan.prepared
    scores = np.abs(p.units @ maps.T)
    norm = np.mean(p.amplitude[p.valid] ** 2)
    canonical = np.argsort(order)
    aligned_scores = scores[:, order]
    decoded = {}
    for key, mask in (("common", scan.common), ("fd", scan.fd_censored)):
        # Original tie convention is in training order, followed by state relabeling.
        raw = inputs.model.temporal_labels(scores, p.amplitude, mask, inputs.penalty, normalization=norm)
        labels = np.where(raw < 0, -1, canonical[raw])
        np.testing.assert_array_equal(labels >= 0, mask)
        metrics = inputs.transition.measure_scan(labels)
        values = inputs.readout.scheme((labels, aligned_scores, p.amplitude), np.arange(K))
        decoded[key] = labels, metrics, dict(zip(inputs.readout.FEATURES, values))
    return decoded


def describe_scan(scan, decoded):
    _, main, main_readout = decoded["common"]
    _, fd, fd_readout = decoded["fd"]
    keys = {"scan_id": scan.scan_id, "participant_id": scan.participant_id, "condition": scan.condition,
            "fold": scan.fold}
    n_valid = int(main.frames.sum())
    features = dict(keys, acquired_trs=ACQUIRED_TRS, source_input_trs=scan.source_input_trs, valid_trs=n_valid,
                    n_blocks=len(main.block_starts), n_adjacent=int(main.counts.sum()),
                    interior_unlabeled=int(main.block_ends[-1] - main.block_starts[0] + 1 - n_valid),
                    block_start_tr_zero_based=json.dumps(main.block_starts.tolist()),
                    block_end_tr_inclusive_zero_based=json.dumps(main.block_ends.tolist()),
                    exposure_seconds=n_valid * TR, valid_trs_fd=int(fd.frames.sum()),
                    switching_rate=main_readout["switching_rate"], switching_rate_fd=fd_readout["switching_rate"],
                    **scan.motion)
    for key, values in [("frames", main.frames), ("episodes", main.episodes), ("enters", main.enters),
                        ("exits", main.exits), ("starts", main.starts), ("ends", main.ends)]:
        features.update({f"{key}_{state}": val for state, val in zip(STATES, values)})
    for suffix, metrics, readout in (("", main, main_readout), ("_fd", fd, fd_readout)):
        for key, values in [("duration_seconds", metrics.durations), ("coverage", metrics.coverages),
                            ("occurrence_per_second", metrics.occurrences)]:
            features.update({f"{key}{suffix}_{state}": value for state, value in zip(STATES, values)})
        for key in ("gev", "dispersion"):
            features.update({f"{key}{suffix}_{state}": readout[f"{key}_{i+1}"] for i, state in enumerate(STATES)})
        for key in ("ilr", "sorted_ilr"):
            features.update({f"{key}{suffix}_{i}": readout[f"{key}_{i}"] for i in range(1, K)})
    matrices = [dict(keys, from_state=STATES[i], to_state=STATES[j], count=int(main.counts[i, j]),
                     p_weida=main.p_weida[i, j], p_exit=main.p_exit[i, j])
                for i, j in np.ndindex(K, K)]
    return features, matrices


def write_json(path, value):
    path.write_text(json.dumps(value, indent=2, ensure_ascii=False, allow_nan=False) + "\n",
                    encoding="utf-8", newline="\n")


def check_branch():
    observed = subprocess.check_output(
        ["git", "-c", f"safe.directory={REPO.as_posix()}", "-C", str(REPO), "branch", "--show-current"],
        text=True,
    ).strip()
    if observed != BRANCH:
        raise RuntimeError(f"Run on {BRANCH} (found {observed or 'detached HEAD'})")


def run_model(workspace, *, preflight=False):
    check_branch()
    workspace = Path(workspace).resolve(strict=True)
    with threadpool_limits(limits=1):
        inputs = baseline_sources(workspace)
        if preflight:
            return inputs.audit
        model = inputs.model
        prepared = [scan.prepared for scan in inputs.scans]
        weights = np.array([model.CONFIG["participant_weight"][scan.condition] for scan in inputs.scans])
        peaks, peak_weights = model.peak_pool(prepared, np.arange(len(prepared)), weights)
        counts = np.array([len(p.peaks) for p in prepared])
        np.testing.assert_allclose(np.add.reduceat(peak_weights, np.r_[0, counts.cumsum()[:-1]]),
                                   weights, atol=1e-14, rtol=0)
        np.testing.assert_allclose(np.linalg.norm(peaks, axis=1), 1, atol=1e-14, rtol=0)
        np.testing.assert_allclose(peaks.mean(axis=1), 0, atol=1e-14, rtol=0)
        print(f"Verified 65 original masks, 25 pairs and {len(peaks)} normalized peaks. Fitting shared G1.", flush=True)
        fit, starts = fit_g1_with_audit(peaks, peak_weights, model)
        parity = model.modified_kmeans(peaks, peak_weights)
        np.testing.assert_allclose(fit.maps, parity.maps, atol=1e-12, rtol=0)
        np.testing.assert_allclose(fit.objective, parity.objective, atol=1e-12, rtol=0)
        if (fit.n_converged, fit.n_distinct_solutions) != (parity.n_converged, parity.n_distinct_solutions):
            raise ValueError("G1 convergence audit differs from the frozen implementation")
        maps, order, matching = match_pooled(inputs.reference, fit.maps, model)
        if maps.shape != (K, len(inputs.roi_names)) or not np.isfinite(maps).all():
            raise ValueError("The shared template bank is not a finite 4×78 matrix")
        np.testing.assert_allclose(np.linalg.norm(maps, axis=1), 1, atol=1e-14, rtol=0)
        decoded = [decode_scan(inputs, scan, fit.maps, order) for scan in inputs.scans]
    public = EXPERIMENT / "results"
    private = EXPERIMENT / "private"
    sequences = private / "Pooled_State_Sequences"
    sequences.mkdir(parents=True, exist_ok=True)
    public.mkdir(parents=True, exist_ok=True)
    frames = np.arange(ACQUIRED_TRS)
    scan_rows, transition_rows, weight_rows = [], [], []
    for scan, values, count, weight in zip(inputs.scans, decoded, counts, weights):
        table, transitions = describe_scan(scan, values)
        scan_rows.append(table)
        transition_rows.extend(transitions)
        weight_rows.append({"scan_id": scan.scan_id, "condition": scan.condition, "gfp_peaks": count,
                            "scan_weight": weight, "peak_weight": weight / count})
        sequence = pd.DataFrame({"frame": frames, "time_seconds": frames * TR,
                                 "valid": scan.common, "state": values["common"][0] + 1,
                                 "fd_valid": scan.fd_censored, "fd_censored_state": values["fd"][0] + 1})
        sequence.to_csv(sequences / f"{scan.scan_id}.csv", index=False, lineterminator="\n")
    features = pd.DataFrame(scan_rows)
    matrix = pd.DataFrame(transition_rows)
    if (len(features) != 65 or len(matrix) != 65 * K * K or features.condition.value_counts().to_dict() != COUNTS
            or not (features.n_adjacent == features.valid_trs - features.n_blocks).all()
            or int(features.valid_trs.sum()) != inputs.audit["common_valid_trs"]
            or {path.stem for path in sequences.glob("*.csv")} != set(features.scan_id)):
        raise ValueError("Pooled cohort, transition size or original exposure failed verification")
    features.to_csv(private / "Pooled_Scan_Features.csv", index=False, lineterminator="\n")
    matrix.to_csv(private / "Pooled_Transition_Matrices.csv", index=False, lineterminator="\n")
    pd.DataFrame(weight_rows).to_csv(private / "Pooled_Peak_Weights.csv", index=False, lineterminator="\n")
    templates = pd.DataFrame(maps, columns=inputs.roi_names)
    templates.insert(0, "state", np.arange(1, K + 1))
    templates.to_csv(public / "Pooled_Templates.csv", index=False, lineterminator="\n")
    matching.to_csv(public / "Pooled_Template_Matching.csv", index=False, lineterminator="\n")
    qualified = matching.loc[matching.qualified, "state"].tolist()
    audit = {
        **inputs.audit, "shared_template_banks": 1, "template_shape": [K, len(inputs.roi_names)],
        "evaluation_scans": len(decoded),
        "training_includes_all_evaluation_scans": True, "independent_evaluation": False,
        "atlas": "AAL78", "tr_seconds": TR, "frozen_bold_band_hz": [0.01, 0.08],
        "band_policy": "F1, use the preprocessed input band; linear detrend and center",
        "normalization": "N0", "polarity": "invariant",
        "training_peak_count": len(peaks), "training_total_weight": float(peak_weights.sum()),
        "training_peaks_by_condition": {
            condition: int(sum(count for scan, count in zip(inputs.scans, counts) if scan.condition == condition))
            for condition in COUNTS
        },
        "g1_config": model.CONFIG["g1"], "participant_weights": model.CONFIG["participant_weight"],
        "power_converged_starts": fit.n_converged, "distinct_polished_partitions": fit.n_distinct_solutions,
        "final_weighted_squared_projection_objective": fit.objective, "initializations": starts,
        "archived_g1_function_parity_verified": True, "matching_reference_fold": 0,
        "qualified_states": qualified, "all_states_qualified": len(qualified) == K,
        "lambda": inputs.penalty, "consecutive_valid_tr_pairs": int(features.n_adjacent.sum()),
        "pooled_windows_equal_to_frozen_scans": len(decoded),
        "sequence_rows": len(decoded) * ACQUIRED_TRS, "valid_blocks": int(features.n_blocks.sum()),
        "undefined_weida_source_rows": int(matrix.loc[matrix.from_state.eq(matrix.to_state), "p_weida"].isna().sum()),
        "undefined_exit_source_rows": int(matrix.groupby(["scan_id", "from_state"]).p_exit.count().eq(0).sum()),
    }
    write_json(private / "Pooled_Model_Input_SHA256.json", {"file_sha256": inputs.hashes})
    write_json(public / "Pooled_Training_QC.json", audit)
    print(f"Shared G1/S1 complete. Objective {fit.objective:.9f}. Qualified matched states {qualified}.", flush=True)
    return audit


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workspace", type=Path, default=REPO.parent,
                        help="parent of the frozen V4/V6 worktrees and private 105 ROI copies")
    parser.add_argument("--preflight", action="store_true",
                        help="authenticate the frozen 65 inputs and verify clocks without training")
    options = parser.parse_args()
    audit = run_model(options.workspace, preflight=options.preflight)
    if options.preflight:
        print(json.dumps(audit, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
