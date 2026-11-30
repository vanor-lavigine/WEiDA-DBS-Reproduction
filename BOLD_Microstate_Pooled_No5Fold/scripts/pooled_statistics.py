"""Run the frozen statistical kernels on the independently generated pooled outputs."""

import argparse
from hashlib import sha256
from importlib import util
from itertools import takewhile
import json
import os
from pathlib import Path
import subprocess
import sys


for variable in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[variable] = "1"
sys.dont_write_bytecode = True

import numpy as np
import pandas as pd
from scipy.linalg import helmert


ROOT = Path(__file__).resolve().parents[1]
REPO = ROOT.parent
ROUNDS = REPO / "BOLD_Microstate_Behavior_ON_OFF"
V4 = REPO / "V4_Microstate_Statistical_Significance"
OFFHC_COMMIT = "97e471a3fea058d469c60a023d8f028d3ad82b6d"
EXPERIMENT_BRANCH = "experiment/a3-pooled-no5fold-20261130"
STATES = ("M1", "M2", "M3", "M4")
SCAN_KEYS = ["scan_id", "participant_id", "condition", "fold"]
PAIR_KEYS = ["patient_id", "on_scan_id", "off_scan_id", "fold"]
TR = 2.1


def require(condition, message):
    if not condition:
        raise ValueError(message)


def sha(path, canonical=False):
    raw = Path(path).read_bytes()
    return sha256(raw.replace(b"\r\n", b"\n") if canonical else raw).hexdigest()


def read_csv(path, **kwargs):
    return pd.read_csv(path, float_precision="round_trip", **kwargs)


def read_json(path):
    return json.loads(Path(path).read_text(encoding="utf-8-sig"))


def git(*args):
    return subprocess.check_output(["git", "-c", f"safe.directory={REPO.as_posix()}", "-C", str(REPO), *args])


def collection_hash(lock):
    return sha256("".join(digest + "\n" for digest in sorted(lock.values())).encode("ascii")).hexdigest()


class Receipts:
    def __init__(self):
        self.files = {}

    def record(self, path, expected=None, *, allow_lf=False):
        path = Path(path).resolve()
        actual = sha(path)
        require(expected is None or actual == expected or (allow_lf and sha(path, canonical=True) == expected),
                f"Frozen input SHA-256 differs for {path}")
        require(self.files.get(str(path), actual) == actual, f"Input changed during the run: {path}")
        self.files[str(path)] = actual
        return path

    def read_archive(self, path, archive):
        """Require a unique locked digest by exact archived path suffix."""
        path = Path(path).resolve()
        suffix = path.as_posix().lower().split("/")[::-1]
        matches = [(sum(1 for _ in takewhile(lambda ab: ab[0] == ab[1],
                                          zip(suffix, name.replace("\\", "/").lower().split("/")[::-1]))), digest)
                   for name, digest in archive.items()]
        longest = max((length for length, _ in matches), default=0)
        expected = {digest for length, digest in matches if longest > 0 and length == longest}
        require(len(expected) == 1, f"Missing or ambiguous locked digest for {path}")
        return self.record(path, expected.pop())

    def verify(self):
        for path, expected in self.files.items():
            require(sha(path) == expected, f"Input changed during the run: {path}")


def at_path(name, path):
    spec = util.spec_from_file_location(name, path)
    module = util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


def configure_imports(workspace):
    v3_support = workspace / "WEiDA-DBS-V3/V3_BOLD_Microstate_Method_Optimization/scripts"
    source = V4 / "workflow/source"
    sys.path[:0] = list(map(str, (
        ROUNDS / "scripts", ROUNDS / "round2/scripts", ROUNDS / "round3/scripts",
        ROUNDS / "round4/transition/scripts", ROUNDS / "round5/scripts", V4 / "scripts",
        REPO / "V4_WEiDA_Statistical_Framework_Microstate/scripts",
        source / "V3_BOLD_Microstate_Method_Optimization/scripts",
        source / "V4_BOLD_Microstate_Reliability/scripts", v3_support, REPO / "experiments/bold_microstates_v1",
    )))


def frozen_clinical(workspace, receipts):
    from coverage_inputs import _read_clinical, _read_round2_lock

    clinical = workspace / "WEiDA-Behavior-ON-OFF" / ROUNDS.name
    archive_paths = {
        "round2": ROUNDS / "round2/results/Round2_Run_Manifest.json",
        "round4": ROUNDS / "round4/transition/results/Transition_Run_Manifest.json",
        "round5": ROUNDS / "round5/results/Round5_Run_Manifest.json",
    }
    manifests = {name: read_json(receipts.record(path)) for name, path in archive_paths.items()}
    round2_lock, lock2 = _read_round2_lock(workspace, ROUNDS, manifests["round2"])
    receipts.record(round2_lock)
    score_path = receipts.read_archive(clinical / "private/results/Main_Pairs.csv", lock2)
    receipts.read_archive(clinical / "private/Input_Hashes.json", lock2)
    lock4 = read_json(receipts.record(clinical / "private/round4/transition/Transition_Input_Hashes.json"))["file_sha256"]
    lock5 = read_json(receipts.record(clinical / "round5/private/Round5_Input_Hashes.json"))["file_sha256"]
    for archive, prior in ((lock4, manifests["round4"]), (lock5, manifests["round5"])):
        require(collection_hash(archive) == prior["input_collection_sha256"],
                "Archived private transition input collection does not match its public receipt")
    scores, eligibility = _read_clinical(score_path)
    clinical_meta = ["study_code", "on_assessment_date", "off_assessment_date", "on_medication_state", "off_medication_state"]
    scores = scores.merge(read_csv(score_path, usecols=PAIR_KEYS + clinical_meta), on=PAIR_KEYS, validate="one_to_one")
    score_copy = read_csv(receipts.read_archive(clinical / "private/round4/transition/results/Frozen_Clinical_Pairs.csv", lock5))
    pd.testing.assert_frame_equal(scores[score_copy.columns].sort_values("patient_id", ignore_index=True),
                                  score_copy.sort_values("patient_id", ignore_index=True),
                                  check_dtype=False, atol=1e-12, rtol=0)
    dates = read_csv(receipts.read_archive(clinical / "private/results/Date_Verified_Pairs.csv", lock5),
                     usecols=PAIR_KEYS + ["date_verified"])
    require(dates.date_verified.eq(True).all() and len(dates) == 22, "The frozen verified-date set differs")
    joined = scores.merge(dates, on=PAIR_KEYS, how="left", validate="one_to_one")
    require(int(joined.date_verified.eq(True).sum()) == len(dates), "Clinical and verified-date keys differ")
    scores = joined.assign(date_verified=joined.date_verified.eq(True))

    manual = read_csv(receipts.read_archive(
        clinical / "private/clinical/clinical_identity/results/STN_scores_long.csv", lock2,
    ))
    # The 27 scored-only pairs are reference summaries, never imaging or association input.
    full_path = clinical / "private/clinical/Clinical_Score_Pairs_27.csv"
    full = read_csv(receipts.record(full_path))
    require(len(full) == 27, "Unexpected clinically scored-only reference count")
    first_manifest = read_json(receipts.record(ROUNDS / "results/Run_Manifest.json"))
    dictionary_path = ROUNDS / "results/Score_Item_Dictionary.csv"
    dictionary = read_csv(receipts.record(dictionary_path, first_manifest["public_outputs_sha256"][
        "results/Score_Item_Dictionary.csv"], allow_lf=True))
    require(len(dictionary) == 33, "The frozen manual scoring dictionary no longer has 33 total items")
    return clinical, scores, eligibility, manual, full, dictionary, lock4, lock5


def pooled_pairs(scans, clinical, *, quality=False):
    from behavior_stats import matched_pairs

    stem = "duration_seconds_fd" if quality else "duration_seconds"
    durations = [f"{stem}_{state}" for state in STATES]
    visits = clinical[PAIR_KEYS].copy()
    for side in ("on", "off"):
        rows = scans.loc[scans.condition.eq(side.upper()), ["participant_id", "scan_id", "fold", *durations]]
        columns = {name: f"duration_{index}_{side}" for index, name in enumerate(durations, 1)}
        keys = ["patient_id", f"{side}_scan_id", "fold"]
        side_data = rows.rename(columns=dict(zip(["participant_id", "scan_id", "fold"], keys)) | columns)
        visits = visits.merge(side_data, on=keys, how="outer", validate="one_to_one", indicator=True)
        require(visits.pop("_merge").eq("both").all(), "Imaging and clinical patient, visit or original fold differs")
    visits = visits.drop(columns="fold")
    paired = matched_pairs(clinical, visits)
    require(len(paired) == 25 and paired.date_verified.sum() == 22, "Expected all 25 historical imaging/clinical pairs")
    return paired


def coverage_pairs(scans, pairs):
    pairs = pairs.copy()
    columns = [f"coverage_{state}" for state in STATES]
    scan = scans.set_index("scan_id", verify_integrity=True)
    for side in ("on", "off"):
        features = scan.loc[pairs[f"{side}_scan_id"], columns].to_numpy()
        np.testing.assert_allclose(features.sum(axis=1), 1, atol=1e-12, rtol=0)
        for index, values in enumerate(features.T, 1):
            pairs[f"coverage_{index}_{side}"] = values
    for index in range(1, 5):
        pairs[f"delta_coverage_{index}"] = pairs[f"coverage_{index}_on"] - pairs[f"coverage_{index}_off"]
    return pairs


def write_csv(path, table):
    require(table is not None, f"Missing computed output: {path.name}")
    path.parent.mkdir(parents=True, exist_ok=True)
    pending = path.with_suffix(path.suffix + ".pending")
    table.to_csv(pending, index=False, na_rep="NA", float_format="%.17g", lineterminator="\n")
    pending.replace(path)


def write_json(path, data):
    path.parent.mkdir(parents=True, exist_ok=True)
    pending = path.with_suffix(path.suffix + ".pending")
    pending.write_text(json.dumps(data, ensure_ascii=False, indent=2, allow_nan=False) + "\n", encoding="utf-8", newline="\n")
    pending.replace(path)


def emit(tables, path):
    for name, table in tables.items():
        write_csv(path / (name.removesuffix(".csv") + ".csv"), table)


def source_tables(scans, matrices):
    data = scans.rename(columns={"scan_id": "scan", "participant_id": "subject", "valid_trs": "valid_frames"}).copy()
    metric_names = {"duration": "duration_seconds", "coverage": "coverage", "occurrence": "occurrence_per_second",
                    "gev": "gev", "dispersion": "dispersion"}
    for kind, stem in metric_names.items():
        for i, state in enumerate(STATES, 1):
            data[f"{kind}_{i}"] = data[f"{stem}_{state}"]
    matrix = matrices.assign(edge=lambda x: "transition_" + x.from_state.str[-1] + "_" + x.to_state.str[-1])
    transition = matrix.pivot(index="scan_id", columns="edge", values="p_weida").reset_index().rename(columns={"scan_id": "scan"})
    data = data.merge(transition, on="scan", validate="one_to_one")
    frames = data[[f"frames_{state}" for state in STATES]].to_numpy()
    for kind, x in (("ilr", frames), ("sorted_ilr", np.sort(frames, axis=1))):
        coordinates = np.log(x + .5) @ helmert(4).T
        for i, values in enumerate(coordinates.T, 1):
            data[f"{kind}_{i}"] = values
    return data


def v4_statistics(scans, matrices):
    from micro_inference import (SETTINGS, UniqueResampling, composition_tests, exploratory_correction,
                                 gate_coverage, link_global, scalar_tests, shared_effects)

    data = source_tables(scans, matrices)
    resampling = UniqueResampling(SETTINGS["seed"], SETTINGS["permutations"], SETTINGS["fixed_feature_ci_draws"])
    scalars = scalar_tests(data, resampling)
    comp = composition_tests(data, resampling)
    shared = shared_effects(scalars)
    exploratory = exploratory_correction(scalars, comp, shared)
    return {
        "Scalar_Group_Comparisons": link_global(gate_coverage(scalars, comp), exploratory),
        "Coverage_ILR_Results": link_global(comp, exploratory),
        "Shared_PD_Direction_Results": link_global(shared, exploratory),
        "Exploratory_Global_Corrections": exploratory,
    }


def offhc_statistics(scans, workspace, receipts):
    source = workspace / "WEiDA-Behavior-OFFHC/BOLD_Microstate_Behavior_OFF_HC"
    for name in ("scripts/run_behavior_offhc.py", "configs/protocol.json", "configs/test_registry.csv"):
        path = Path(source.name) / name
        blob = git("show", f"{OFFHC_COMMIT}:{path.as_posix()}")
        receipts.record(source / name, sha256(blob.replace(b"\r\n", b"\n")).hexdigest(), allow_lf=True)
    old = at_path("offhc_frozen_runner", source / "scripts/run_behavior_offhc.py")
    registry = old.read_csv(old.REGISTRY)
    old.verify_registry(registry)
    resampling = old.Resampling(old.CFG["seed"], 0, old.CFG["bootstrap_draws"])
    out = []
    for window, rows in registry.loc[registry.comparison.eq("OFF-HC")].groupby("window", sort=False):
        values = []
        for item in rows.itertuples(index=False):
            state = item.duration.split("_")[-1]
            stem = "duration_seconds" if window == "original_common" else "duration_seconds_fd"
            samples = [scans.loc[scans.condition.eq(group)].sort_values("participant_id")[f"{stem}_M{state}"]
                       for group in ("OFF", "HC")]
            values.append({**item._asdict(), **old.group_test(*samples, resampling)})
        out.append(old.fdr(pd.DataFrame(values), old.CFG["group_family"]))
    return pd.concat(out, ignore_index=True)


def round1_to_3(scans, pairs, quality_pairs, manual, full, dictionary):
    from behavior_stats import association, descriptive_clinical, main_comparisons, registry_check
    from brain import brain
    from coverage_stats import associate, clinical_eligibility, coverage_summary
    from round2_io import CFG as cfg2

    registry_check()
    main = association(pairs, "main")
    date = association(pairs.loc[pairs.date_verified], "date_verified")
    quality = association(quality_pairs, "fd_censor_s1")
    sensitivity = pd.concat([date, quality], ignore_index=True).merge(
        main[["state", "behavior", "rho", "fdr_q"]].rename(columns={"rho":"main_rho", "fdr_q":"main_fdr_q"}),
        on=["state", "behavior"], validate="many_to_one",
    )
    score_summary = main_comparisons(pairs, "clinical")
    duration = main_comparisons(pairs, "duration")
    tables1 = {
        "Clinical_Paired_Results": score_summary, "Duration_Paired_Results": duration,
        "Duration_Motor_Associations": main, "Association_Sensitivities": sensitivity,
        "Clinical_Reference_Descriptives": descriptive_clinical(full),
        "Cohort_Flow": pd.DataFrame([{"clinical_reference": len(full), "imaging": len(pairs),
                                       "eligible_clinical_linkage": len(pairs), "main": len(pairs),
                                       "date_verified": len(pairs.loc[pairs.date_verified]),
                                       "quality": len(quality_pairs), "primary_pairs_without_exact_image": 0}]),
    }
    pd.testing.assert_frame_equal(tables1["Clinical_Reference_Descriptives"],
                                  read_csv(ROUNDS / "results/Clinical_Reference_Descriptives.csv"),
                                  check_dtype=False, atol=1e-12, rtol=0)

    old_clinical = at_path("pooled_round2_clinical", ROUNDS / "round2/scripts/clinical.py")
    clinical = old_clinical.analyze_clinical(pairs, dictionary, score_summary, manual)
    reference_cfg = cfg2["m4_reference"]
    hc = scans.loc[scans.condition.eq("HC")].sort_values("scan_id").duration_seconds_M4.to_numpy()
    patterns, states, reference, brain_private, audit = brain(
        pairs, duration, hc, tolerance=reference_cfg["zero_tolerance_s"],
        draws=reference_cfg["draws"], seed=reference_cfg["seed"],
    )
    tables2 = {"Clinical_Response_Profile": clinical.profile, "Clinical_Improvement_Composition": clinical.composition,
               "M2_M4_Response_Patterns": patterns, "M2_M4_Duration_Change_Summary": states,
               "M4_HC_Reference_Summary": reference}

    coverage = coverage_pairs(scans, pairs)
    rate, absolute, eligible = associate(coverage)
    tables3 = {"Coverage_Clinical_Rate_Associations": rate, "Coverage_Clinical_Absolute_Associations": absolute,
               "Coverage_Change_Summary": coverage_summary(coverage), "Clinical_Rate_Eligibility": clinical_eligibility(coverage)}
    private = {"Main_Pairs": pairs, "Quality_Pairs": quality_pairs,
               "Clinical_Changes_Paired": clinical.private, "M2_M4_Changes_Paired": brain_private,
               "Coverage_Clinical_Pairs": coverage, "Association_Eligible_Pairs": eligible}
    return tables1, tables2, tables3, private, audit


def round4(scans, matrices, scores):
    from transition_io import CFG, verify_registry
    from transition_stats import clinical_associations, group_statistics
    from transition_summaries import describe_quality, hc_reference, summarize_m4

    verify_registry()
    group, comparisons, corrections = group_statistics(matrices, CFG)
    associations = clinical_associations(matrices, scores, CFG)
    return {
        "Transition_Probability_WEiDA": group.loc[group.method.eq("WEiDA")],
        "Transition_Probability_ExitConditional": group.loc[group.method.eq("ExitConditional")],
        "Transition_Group_Comparisons": comparisons,
        "Transition_Statistical_Corrections": corrections,
        "M4_Transition_Summary": summarize_m4(group, comparisons, scans, matrices),
        "Transition_Clinical_Associations": associations,
        "Transition_QC_Summary": describe_quality(scans),
        "Transition_HC_Reference": hc_reference(group, comparisons),
    }


def validate_model_stats_input(scans, matrices):
    require(len(scans) == scans.scan_id.nunique() == 65 and scans.participant_id.nunique() == 40,
            "Expected 65 unique scans, 40 unique people")
    require(scans.condition.value_counts().to_dict() == {"ON": 25, "OFF": 25, "HC": 15},
            "Unexpected cohort counts in pooled features")
    require(scans.acquired_trs.eq(210).all() and scans.n_adjacent.eq(scans.valid_trs - scans.n_blocks).all(),
            "210-TR exposure or within-block adjacency failed")
    require(len(matrices) == 65*16 and not matrices.duplicated(["scan_id", "from_state", "to_state"]).any(),
            "The 65 full state matrices are incomplete")
    pd.testing.assert_frame_equal(matrices[SCAN_KEYS].drop_duplicates().sort_values("scan_id", ignore_index=True),
                                  scans[SCAN_KEYS].sort_values("scan_id", ignore_index=True))
    for key in ("from_state", "to_state"):
        require(set(matrices[key]) == set(STATES), "The matrix state axis differs from M1–M4")
    np.testing.assert_array_equal(matrices.groupby("scan_id")["count"].sum(), scans.set_index("scan_id").sort_index().n_adjacent)


def family_check(v4, offhc, r1, r3, r4, r5):
    from round5_io import CFG as cfg5

    corrected = r4["Transition_Statistical_Corrections"]
    r5_families = {
        "P0_primary": len(r5["Omnibus_Transition_Results"]),
        "P2_ILR": len(r5["Transition_ILR_Omnibus"]),
        "P3_motion": int(r5["Transition_Motion_Sensitivity"].correction_slot.eq(True).sum()),
        "P4_historical_spearman": len(r5["M4_Clinical_Associations.csv"]),
        "P4_joint": len(r5["M4_Joint_Response_Analysis.csv"]),
        "P4_baseline": int(r5["M4_Baseline_Adjusted_Models.csv"].hypothesis.eq(True).sum()),
    }
    require(r5_families == cfg5["families"], "Round5 registered family sizes differ")
    r4_families = corrected.groupby("method").size().to_dict() | {"Clinical_WEiDA": len(r4["Transition_Clinical_Associations"])}
    require(r4_families == {"WEiDA": 36, "ExitConditional": 36, "Clinical_WEiDA": 80}, "Round4 registered family sizes differ")
    require(len(v4) == 99, "Expected all 99 V4 scalar contrast slots")
    families = v4.groupby("correction_family").size().to_dict()
    expected = {f"{metric}: {suffix}": count for metric in ("Duration", "Coverage", "Occurrence")
                for suffix, count in (("paired", 4), ("HC contrasts", 8))}
    require({k: families.get(k) for k in expected} == expected and len(offhc) == 8,
            "Duration, Coverage or Occurrence family sizes differ")
    require(len(r1["Clinical_Paired_Results"]) == 5 and len(r1["Duration_Paired_Results"]) == 4 and
            len(r1["Duration_Motor_Associations"]) == 20 and len(r1["Association_Sensitivities"]) == 40 and
            len(r3["Coverage_Clinical_Rate_Associations"]) == len(r3["Coverage_Clinical_Absolute_Associations"]) == 20,
            "Round 1 or 3 registered family sizes differ")
    return {"V4_scalar": {"all": len(v4), **families}, "OFF_HC_duration": offhc.groupby("window").size().to_dict(),
            "round1": {"clinical": 5, "duration": 4, "duration_motor": 20, "date_verified": 20, "fd_censor_s1": 20},
            "round3": {"coverage_rate": 20, "coverage_absolute_same_cases": 20}, "round4": r4_families,
            "round5": r5_families}


def run_statistics(workspace):
    from pooled_stats_round5 import round5

    require(git("branch", "--show-current").decode("utf-8").strip() == EXPERIMENT_BRANCH,
            "Run the pooled statistics on the dedicated experiment branch")
    workspace = Path(workspace).resolve()
    configure_imports(workspace)
    receipts = Receipts()
    root_private = ROOT / "private"
    results = ROOT / "results"
    data = root_private / "statistics"
    scans = read_csv(receipts.record(root_private / "Pooled_Scan_Features.csv"))
    matrices = read_csv(receipts.record(root_private / "Pooled_Transition_Matrices.csv"))
    validate_model_stats_input(scans, matrices)
    clinical, scores, eligibility, manual, full, dictionary, lock4, lock5 = frozen_clinical(workspace, receipts)
    pairs, quality_pairs = pooled_pairs(scans, scores), pooled_pairs(scans, scores, quality=True)
    print("Verified 65 scans, 25 paired patient/ON/OFF/frozen-fold keys and the frozen clinical scores.", flush=True)

    for src in (ROUNDS / "results/Clinical_Reference_Descriptives.csv", V4 / "configs/protocol.json",
                ROUNDS / "configs/protocol.json", ROUNDS / "configs/test_registry.csv",
                ROUNDS / "round2/configs/protocol.json", ROUNDS / "round3/configs/protocol.json",
                ROUNDS / "round4/transition/configs/protocol.json", ROUNDS / "round4/transition/configs/test_registry.csv",
                ROUNDS / "round5/configs/protocol.json"):
        receipts.record(src)
    scalar_tables = v4_statistics(scans, matrices)
    offhc = offhc_statistics(scans, workspace, receipts)
    emit(scalar_tables | {"OFF_HC_Scalar_Comparisons": offhc}, results)
    print("Completed V4 99 scalar contrasts, Coverage ILR and two OFF–HC Duration windows.", flush=True)

    r1, r2, r3, private, reference_audit = round1_to_3(scans, pairs, quality_pairs, manual, full, dictionary)
    for no, tables in enumerate((r1, r2, r3), 1):
        emit(tables, results / f"round{no}")
    emit(private, data)
    print("Completed Rounds 1–3.", flush=True)

    r4 = round4(scans, matrices, scores)
    emit(r4, results / "round4")
    print("Completed Round 4 with all two-method BH36/Holm36 and clinical BH80 slots.", flush=True)

    r5, r5_private, acquisition = round5(scans, matrices, scores, clinical, workspace, root_private,
                                        lock4, lock5, r4, receipts)
    families = family_check(scalar_tables["Scalar_Group_Comparisons"], offhc, r1, r3, r4, r5)
    emit(r5, results / "round5")
    emit(r5_private, data)
    receipts.verify()
    public = {
        "scans": len(scans), "groups": scans.condition.value_counts().to_dict(), "patient_pairs": len(pairs),
        "clinical_eligibility": eligibility, "m4_hc_reference": reference_audit, "motion_order": acquisition,
        "families": families, "consumed_input_file_count": len(receipts.files),
        "input_collection_sha256": collection_hash(receipts.files),
    }
    write_json(root_private / "Pooled_Statistics_Input_Hashes.json", {"file_sha256": dict(sorted(receipts.files.items()))})
    write_json(results / "Pooled_Statistics_QC.json", public)
    print("Completed Round 5 and verified all registered family sizes and input hashes.", flush=True)
    return public


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workspace", type=Path, default=REPO.parent)
    return run_statistics(parser.parse_args().workspace)


if __name__ == "__main__":
    main()
