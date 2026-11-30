"""Run the pinned pooled A3 experiment and verify its publishable artifacts."""

import argparse
from datetime import datetime, timezone
import os
from pathlib import Path
import subprocess
import sys
from xml.etree import ElementTree

from pooled_provenance import (
    EXPERIMENT, MANIFESTS, PRIVATE, REPO, check_experiment_branch, digest,
    lock_collection, preflight, read_json, versions, write_json,
)
from verify_pooled import publication_checks, statistical_checks, verify_model


PUBLIC_RUN = MANIFESTS / "Pooled_Run_Manifest.json"
PRIVATE_RUN = PRIVATE / "Pooled_Run_Private_SHA256.json"
VERIFICATION = MANIFESTS / "Pooled_Verification.json"
STAGES = ("pooled_model.py", "pooled_statistics.py", "pooled_comparison.py")
PRIVATE_TABLES = (
    "Pooled_Scan_Features.csv", "Pooled_Transition_Matrices.csv", "Pooled_Peak_Weights.csv",
    "Pooled_Model_Input_SHA256.json", "Pooled_Statistics_Input_Hashes.json",
    "Frozen_FiveFold_Private_Input_SHA256.json", "Pooled_Preflight_Paths.json",
)
THREAD_OPTIONS = {
    "OPENBLAS_NUM_THREADS": "1", "MKL_NUM_THREADS": "1", "OMP_NUM_THREADS": "1",
    "NUMEXPR_NUM_THREADS": "1", "NUMBA_NUM_THREADS": "1",
}


def now():
    return datetime.now(timezone.utc).isoformat(timespec="seconds")


def run_python(arguments, env):
    return subprocess.run(
        [sys.executable, "-X", "utf8", "-B", *map(str, arguments)],
        cwd=REPO, env=env, check=True, timeout=1800,
    )


def runtime_env():
    paths = {
        "MPLCONFIGDIR": PRIVATE / "matplotlib",
        "NUMBA_CACHE_DIR": PRIVATE / "numba",
    }
    for path in paths.values():
        path.mkdir(parents=True, exist_ok=True)
    return {**os.environ, **THREAD_OPTIONS, **{key: str(value) for key, value in paths.items()},
            "PYTHONDONTWRITEBYTECODE": "1", "PYTHONHASHSEED": "0", "GIT_OPTIONAL_LOCKS": "0"}


def public_outputs():
    groups = ("configs", "figures", "manifests", "reports", "results", "scripts", "tests")
    paths = [path for group in groups for path in (EXPERIMENT / group).rglob("*")
             if path.is_file() and path != PUBLIC_RUN
             and "__pycache__" not in path.parts and path.suffix != ".pyc"]
    paths += [EXPERIMENT / name for name in (".gitattributes", ".gitignore", "README.md")]
    return {path.relative_to(EXPERIMENT).as_posix(): digest(path) for path in sorted(paths)}


def private_artifacts():
    paths = [PRIVATE / name for name in PRIVATE_TABLES]
    paths.extend((PRIVATE / "Pooled_State_Sequences").glob("*.csv"))
    paths.extend(path for path in (PRIVATE / "statistics").rglob("*.csv") if path.is_file())
    return {path.relative_to(PRIVATE).as_posix(): digest(path) for path in sorted(paths)}


def input_receipts():
    inputs = {}
    for stage, filename in (("model", "Pooled_Model_Input_SHA256.json"),
                            ("statistics", "Pooled_Statistics_Input_Hashes.json")):
        mapping = read_json(PRIVATE / filename)["file_sha256"]
        if not mapping:
            raise ValueError(f"No exact stage receipt for {stage}")
        for name, expected in mapping.items():
            if digest(Path(name)) != expected:
                raise ValueError(f"An authenticated {stage} input changed after the run")
        inputs[stage] = {"input_files": len(mapping), "collection_sha256": lock_collection(mapping.values())}
    return inputs


def validate(workspace):
    return {**verify_model(workspace), **statistical_checks(), **publication_checks()}


def run_tests(env, workspace):
    report = PRIVATE / "Pooled_Pytest.xml"
    test_path = f"{EXPERIMENT.name}/tests"
    args = ("-m", "pytest", "-q", "-p", "no:cacheprovider", test_path)
    run_python([*args, "--junitxml", report], {**env, "WEIDA_POOLED_WORKSPACE": str(workspace)})
    root = ElementTree.parse(report).getroot()
    suites = list(root.iter("testsuite"))
    totals = {key: sum(int(suite.attrib.get(key, "0")) for suite in suites)
              for key in ("tests", "skipped", "failures", "errors")}
    if not totals["tests"] or any(totals[key] for key in ("skipped", "failures", "errors")):
        raise ValueError("Full experiment verification requires all unit and frozen-parity tests to pass")
    return "python -X utf8 -B " + " ".join(args), totals


def verify_run(workspace):
    protocol = read_json(EXPERIMENT / "configs/protocol.json")
    check_experiment_branch(protocol)
    audit = validate(workspace)
    recorded = read_json(PUBLIC_RUN)
    if recorded["status"] != "complete_verified":
        raise ValueError("The last publication manifest does not record a completed verified run")
    if public_outputs() != recorded["public_sha256"]:
        raise ValueError("A public experiment file is missing, changed, or unrecorded")
    protected = private_artifacts()
    if (protected != read_json(PRIVATE_RUN)["private_artifact_sha256"]
            or lock_collection(protected.values()) != recorded["private_artifact_collection_sha256"]):
        raise ValueError("A private experiment file is missing, changed, or unrecorded")
    if input_receipts() != recorded["stage_inputs"]:
        raise ValueError("Stage inputs differ from the completed run receipt")
    return audit


def run(workspace):
    protocol = read_json(EXPERIMENT / "configs/protocol.json")
    check_experiment_branch(protocol)
    started = now()
    env = runtime_env()
    lock_path = PRIVATE / ".run.lock"
    with lock_path.open("x", encoding="ascii") as lock:
        lock.write(str(os.getpid()) + "\n")
    state_path = PRIVATE / "Pooled_Execution_Status.json"
    phase = "preflight"
    commands = []
    try:
        write_json(state_path, {"status": "running", "phase": phase, "started_utc": started})
        preflight(workspace)
        for script in STAGES:
            phase = script
            write_json(state_path, {"status": "running", "phase": phase, "started_utc": started})
            stage = Path(EXPERIMENT.name) / "scripts" / script
            commands.append(f"python -X utf8 -B {stage.as_posix()} --workspace <frozen-workspace>")
            run_python([stage, "--workspace", workspace], env)
        phase = "unit_tests"
        print("Running unit and frozen-parity tests.", flush=True)
        test_command, test_result = run_tests(env, workspace)
        commands.append(test_command)
        phase = "verification"
        audit = {**validate(workspace), "unit_and_frozen_parity_tests": test_result}
        write_json(VERIFICATION, audit)
        stage_inputs = input_receipts()
        protected = private_artifacts()
        write_json(PRIVATE_RUN, {"private_artifact_sha256": protected, "stage_receipts": PRIVATE_TABLES[3:5]})
        write_json(PUBLIC_RUN, {
            "status": "complete_verified",
            "frozen_commit": protocol["frozen_commit"],
            "freeze_branch": protocol["freeze_branch"],
            "experiment_branch": protocol["experiment_branch"],
            "started_utc": started,
            "completed_utc": now(),
            "commands": commands,
            "runtime_versions": versions(),
            "thread_limits_for_reproducibility": THREAD_OPTIONS,
            "stage_inputs": stage_inputs,
            "public_sha256": public_outputs(),
            "private_artifact_count": len(protected),
            "private_artifact_collection_sha256": lock_collection(protected.values()),
            "verification": "manifests/Pooled_Verification.json",
        })
        write_json(state_path, {"status": "complete_verified", "completed_utc": now()})
        return audit
    except Exception:
        write_json(state_path, {"status": "failed", "phase": phase, "started_utc": started, "failed_utc": now()})
        raise
    finally:
        lock_path.unlink()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workspace", type=Path, required=True, help="parent of the frozen project worktrees")
    modes = parser.add_mutually_exclusive_group()
    modes.add_argument("--preflight-only", action="store_true")
    modes.add_argument("--verify-only", action="store_true")
    args = parser.parse_args()
    workspace = args.workspace.resolve()
    if args.preflight_only:
        result = preflight(workspace)["local_preflight"]
        print(f"Preflight passed for {result['local_roi_inputs']} ROI files and {result['local_a3_windows']} A3 windows.")
        return
    audit = verify_run(workspace) if args.verify_only else run(workspace)
    print(f"Verified {audit['scans']} scans, {audit['verified_pairs']} pairs, "
          f"{len(audit['verified_test_family_slots'])} test families, and {audit['comparison_figures']} figures.")


if __name__ == "__main__":
    main()
