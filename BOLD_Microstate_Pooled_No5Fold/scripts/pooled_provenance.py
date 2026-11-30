"""Authenticate the experiment's frozen Git and private data inputs."""

from collections import Counter
import csv
from hashlib import file_digest, sha256
from importlib import metadata
import json
from pathlib import Path, PureWindowsPath
import re
import subprocess
import sys
from tempfile import NamedTemporaryFile


EXPERIMENT = Path(__file__).resolve().parents[1]
REPO = EXPERIMENT.parent
PRIVATE = EXPERIMENT / "private"
MANIFESTS = EXPERIMENT / "manifests"
FROZEN_ON = "WEiDA-Behavior-ON-OFF/BOLD_Microstate_Behavior_ON_OFF"
FROZEN_OFF = "WEiDA-Behavior-OFFHC/BOLD_Microstate_Behavior_OFF_HC"
V4 = "WEiDA-DBS-V4/V4_BOLD_Microstate_Reliability"
V6 = "WEiDA-DBS-V6/V6_DBS_ON_OFF_Microstate_Dynamics"
TRANSFER = "STN-DBS_105_AAL78_20261117"
ROSTER = "WEiDA_STN25_HC15_K4_20261117/input_manifest.csv"
REQUIRED_FILES = (
    ROSTER,
    f"{TRANSFER}/_transfer/source-sha256.json",
    f"{TRANSFER}/_transfer/hc-source-sha256.json",
    "V100脑深部刺激WEiDA复现_20261118/代码与辅助/两套预处理对照/105处理阶段实时核验.json.gz",
    "WEiDA-DBS-V4/reports/bold_microstates_v1/eeg_replacement_105/results.json",
    f"{V4}/private/V4_Maps.npz",
    f"{V4}/private/V4_Scan_Metrics.csv",
    f"{V4}/private/frozen_dvars.json",
    f"{V6}/private/results/Frozen_Cohort_Features.csv",
    f"{V6}/private/manifests/ON_OFF_Pair_Manifest.csv",
    f"{FROZEN_ON}/private/results/Main_Pairs.csv",
    f"{FROZEN_ON}/private/results/Date_Verified_Pairs.csv",
    f"{FROZEN_ON}/private/round3/results/Coverage_Clinical_Pairs.csv",
    f"{FROZEN_ON}/private/round4/transition/results/Frozen_Clinical_Pairs.csv",
    f"{FROZEN_ON}/private/round4/audit/Scan_Order_Audit.csv",
    f"{FROZEN_ON}/private/round4/audit/Clinical_Scan_Visit_Matching.csv",
)
ON = "BOLD_Microstate_Behavior_ON_OFF"
PUBLISHED_LOCKS = {
    "Round1": ("private/Input_Hashes.json", "results/Run_Manifest.json", "source_file_count"),
    "Round2": ("private/round2/Round2_Input_Hashes.json", "round2/results/Round2_Run_Manifest.json",
               "verified_input_file_count"),
    "Round3": ("private/round3/Round3_Input_Hashes.json", "round3/results/Round3_Run_Manifest.json",
               "verified_input_file_count"),
    "Round4": ("private/round4/transition/Transition_Input_Hashes.json",
               "round4/transition/results/Transition_Run_Manifest.json", "verified_input_files"),
    "Round5": ("round5/private/Round5_Input_Hashes.json", "round5/results/Round5_Run_Manifest.json",
               "verified_inputs"),
}
EXTRA_LOCKS = {
    "Round4_timing": f"{FROZEN_ON}/private/round4/audit/Clinical_Timing_Input_Hashes.json",
    "OFF_HC_duration": f"{FROZEN_OFF}/private/manifests/Behavior_Run_Input_Hashes.json",
    "V10_quality": f"{FROZEN_ON}/private/imaging_v10/manifests/Input_Hashes.json",
}
PRIVATE_RESULT_DIRS = (
    f"{FROZEN_ON}/private/results",
    f"{FROZEN_ON}/private/round2/results",
    f"{FROZEN_ON}/private/round3/results",
    f"{FROZEN_ON}/private/round4/transition/results",
    f"{FROZEN_ON}/round5/private/results",
)
TEXT_SUFFIXES = {".csv", ".json", ".m", ".md", ".py", ".r", ".sh", ".svg", ".tsv", ".txt", ".yaml", ".yml"}


def read_json(path):
    return json.loads(path.read_text(encoding="utf-8-sig"))


def digest(path):
    with path.open("rb") as stream:
        return file_digest(stream, "sha256").hexdigest()


def write_json(path, value):
    path.parent.mkdir(parents=True, exist_ok=True)
    with NamedTemporaryFile(mode="w", dir=path.parent, delete=False, encoding="utf-8", newline="\n") as stream:
        temp = Path(stream.name)
        json.dump(value, stream, indent=2, ensure_ascii=False, allow_nan=False)
        stream.write("\n")
    temp.replace(path)


def git(checkout, *args, input_bytes=None):
    return subprocess.run(
        ["git", "-c", f"safe.directory={checkout.as_posix()}", "-C", str(checkout), *args],
        input=input_bytes, check=True, capture_output=True,
    ).stdout


def lock_collection(hashes):
    return sha256("".join(value + "\n" for value in sorted(hashes)).encode("ascii")).hexdigest()


def check_experiment_branch(protocol):
    branch = git(REPO, "branch", "--show-current").decode().strip()
    if branch != protocol["experiment_branch"]:
        raise ValueError(f"Run this experiment on {protocol['experiment_branch']}")
    frozen = protocol["frozen_commit"]
    git(REPO, "merge-base", "--is-ancestor", frozen, "HEAD")
    tracked_changes = git(
        REPO, "diff", "--name-only", "-z", frozen, "--", ".", f":(exclude){EXPERIMENT.name}/**"
    )
    if tracked_changes:
        raise ValueError("Tracked files outside the experiment differ from the frozen base")
    git(REPO, "check-ignore", f"{EXPERIMENT.name}/private/probe.csv")


def blob_hashes(checkout, entries):
    """Compute exact Git-blob SHA256, independent of working tree line endings."""
    ids = sorted(set(entries.values()))
    packed = git(checkout, "cat-file", "--batch", input_bytes=("\n".join(ids) + "\n").encode("ascii"))
    hashes = {}
    at = 0
    for object_id in ids:
        line_end = packed.index(b"\n", at)
        found, file_type, size = packed[at:line_end].decode("ascii").split()
        if found != object_id or file_type != "blob":
            raise ValueError("Frozen Git inventory contains a non-blob object")
        begin = line_end + 1
        end = begin + int(size)
        hashes[object_id] = sha256(memoryview(packed)[begin:end]).hexdigest()
        at = end + 1
    if at != len(packed):
        raise ValueError("Frozen Git inventory stream is incomplete")
    return {name: hashes[object_id] for name, object_id in entries.items()}


def baseline_git_inventory(workspace, protocol):
    records = {}
    configs = {}
    for source in protocol["frozen_references"]:
        checkout = REPO if source["checkout"] == "." else workspace / source["checkout"]
        entries = {}
        tree_bytes = git(checkout, "ls-tree", "-r", "-z", source["commit"], "--", *source["roots"])
        for line in tree_bytes.decode("utf-8").strip("\0").split("\0"):
            info, name = line.split("\t", 1)
            _, kind, object_id = info.split()
            if kind == "blob":
                entries[name] = object_id
        if not entries:
            raise ValueError(f"Missing tracked baseline files for {source['role']}")
        hashes = blob_hashes(checkout, entries)
        for name, value in hashes.items():
            path = checkout / name
            if path.is_file() and digest(path) == value:
                continue
            if (path.is_file() and (path.suffix.lower() in TEXT_SUFFIXES or path.name.startswith(".git"))
                    and sha256(path.read_bytes().replace(b"\r\n", b"\n")).hexdigest() == value):
                continue
            raise ValueError(f"A tracked baseline input differs from {source['commit']}: {name}")
        records[source["role"]] = {
            "commit": source["commit"],
            "tree": git(checkout, "rev-parse", source["commit"] + "^{tree}").decode().strip(),
            "git_blob_byte_sha256": hashes,
        }
        if "published_report_commit" in source:
            records[source["role"]]["published_report_commit"] = source["published_report_commit"]
        configs[source["role"]] = {
            name: read_json(checkout / name)
            for name in hashes
            if name.endswith(".json") and "configs" in Path(name).parts
        }
    return records, configs


def receipt_path(workspace, recorded):
    """Relocate a frozen Windows receipt when its workspace has moved."""
    path = Path(recorded)
    if path.is_absolute() and path.is_relative_to(workspace):
        return path
    parts = PureWindowsPath(recorded).parts
    if "神经调控数据" in parts:
        return workspace.joinpath(*parts[parts.index("神经调控数据") + 1:])
    return path if path.is_absolute() else workspace / path


def historical_private_inventory(workspace):
    locks = {}
    summaries = {}
    checked = {}
    for section, relative in {
        **{section: f"{FROZEN_ON}/{entry[0]}" for section, entry in PUBLISHED_LOCKS.items()},
        **EXTRA_LOCKS,
    }.items():
        path = workspace / relative
        stored = read_json(path)
        mapping = stored.get("file_sha256", stored)
        if not all(isinstance(x, str) and re.fullmatch(r"[0-9a-f]{64}", x) for x in mapping.values()):
            raise ValueError(f"{section} contains a malformed frozen SHA256 receipt")
        collection = lock_collection(mapping.values())
        if section in PUBLISHED_LOCKS:
            _, public, count_field = PUBLISHED_LOCKS[section]
            receipt = read_json(REPO / ON / public)
            if len(mapping) != receipt[count_field] or collection != receipt["input_collection_sha256"]:
                raise ValueError(f"{section} private receipt differs from the frozen published digest")
        failures = {}
        counts = Counter()
        for name, expected in mapping.items():
            source = receipt_path(workspace, name)
            if source not in checked:
                checked[source] = digest(source) if source.is_file() else None
            current = checked[source]
            reason = ("missing_on_this_host" if current is None else
                      "byte_sha256_match" if current == expected else "different_byte_sha256")
            counts[reason] += 1
            if reason != "byte_sha256_match":
                failures[name] = {"status": reason, "observed_sha256": current}
        locks[section] = {"original_file_sha256": mapping, "archive_availability_notes": failures}
        summaries[section] = {
            "input_files_in_receipt": len(mapping),
            "original_receipt_collection_sha256": collection,
            "original_receipt_file_sha256": digest(path),
            "authenticated_against_published_collection": section in PUBLISHED_LOCKS,
            "historical_file_availability": dict(counts),
        }
    return locks, summaries


def preflight_files(workspace, protocol):
    required = list(REQUIRED_FILES)
    required.extend(f"{FROZEN_ON}/{value[0]}" for value in PUBLISHED_LOCKS.values())
    required.extend(EXTRA_LOCKS.values())
    roster_path = workspace / ROSTER
    roi_names, window_names = [], []
    if roster_path.is_file():
        with roster_path.open(encoding="utf-8-sig", newline="") as stream:
            roster = list(csv.DictReader(stream))
        counts = Counter(row["condition"] for row in roster)
        target = protocol["cohort"]
        identities = {c: {row["pair_id"] for row in roster if row["condition"] == c} for c in ("2", "3")}
        if (counts != {"1": target["HC"], "2": target["OFF"], "3": target["ON"]}
                or len({row["scan"] for row in roster}) != target["scans"]
                or identities["2"] != identities["3"] or len(identities["2"]) != target["pd_pairs"]):
            raise ValueError("Frozen roster fails the expected counts or ON/OFF pairing")
        for row in roster:
            scan = row["scan"]
            if not re.fullmatch(r"sub-[A-Za-z0-9_-]+", scan):
                raise ValueError("Invalid path component in frozen roster")
            roi_names.append(f"{TRANSFER}/PD_DBS_zcc/derivatives/fmripost/{scan}/"
                             f"{scan}_BOLD_AAL1ctx_MNI_basic36_sm6.csv")
            window_names.append(f"{V4}/private/frames/A3/{scan}.npz")
    exact = {*required, *roi_names, *window_names}
    missing = sorted(name for name in exact if not (workspace / name).is_file())
    write_json(PRIVATE / "Pooled_Preflight_Paths.json",
               {"required_workspace_files": sorted(exact), "missing_workspace_files": missing})
    if missing:
        raise FileNotFoundError(f"{len(missing)} required files are missing. See private/Pooled_Preflight_Paths.json")
    return {
        "required_workspace_files": len(exact),
        "local_roi_inputs": len(roi_names),
        "local_a3_windows": len(window_names),
        "frozen_pd_pair_keys_present": len(identities["2"]),
    }


def versions():
    packages = []
    for line in (EXPERIMENT / "configs/requirements.txt").read_text(encoding="utf-8").splitlines():
        package, _ = line.split("==", 1)
        packages.append(package)
    found = {package: metadata.version(package) for package in packages}
    return {"python": sys.version.split()[0], **found}


def preflight(workspace):
    protocol = read_json(EXPERIMENT / "configs/protocol.json")
    check_experiment_branch(protocol)
    input_counts = preflight_files(workspace, protocol)
    refs, configs = baseline_git_inventory(workspace, protocol)
    locks, summaries = historical_private_inventory(workspace)
    private_results = {str(path.relative_to(workspace)): digest(path)
                       for folder in PRIVATE_RESULT_DIRS
                       for path in sorted((workspace / folder).glob("*.csv"))}
    write_json(PRIVATE / "Frozen_FiveFold_Private_Input_SHA256.json",
               {"input_receipts": locks, "private_result_sha256": private_results})
    result = {
        "freeze_branch": protocol["freeze_branch"],
        "frozen_commit": protocol["frozen_commit"],
        "frozen_tracked_files": refs,
        "frozen_configuration_snapshots": configs,
        "historical_private_input_receipts": summaries,
        "historical_private_results": {
            "file_count": len(private_results),
            "collection_sha256": lock_collection(private_results.values()),
        },
        "local_preflight": input_counts,
        "runtime_versions": versions(),
    }
    write_json(MANIFESTS / "Frozen_FiveFold_Baseline.json", result)
    return result
