"""Reconcile 105 scans with original human assessments and audit both visit clocks."""

from hashlib import sha256
from pathlib import Path
import importlib.util
import json
import os
import sys

sys.dont_write_bytecode = True
for variable in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[variable] = "1"

import numpy as np
import pandas as pd


RUN = Path(__file__).resolve().parents[1]
BASE = RUN.parent
WORKSPACE = BASE.parent.parent
OFF_MODULE = WORKSPACE / "WEiDA-Behavior-OFFHC/BOLD_Microstate_Behavior_OFF_HC"
AUTHOR = WORKSPACE / "WEiDA_105_作者全流程_20261201"
PRIVATE = RUN / "private/behavior"
RESULTS = RUN / "results"
ENDPOINTS = ("total", "rigidity", "bradykinesia", "tremor", "gait_balance")
STATES = tuple(f"M{i}" for i in range(1, 5))
KEYS = ["patient_id", "on_scan_id", "off_scan_id"]
HASHES = {}
os.environ["MPLCONFIGDIR"] = str(PRIVATE / "matplotlib")

for relative in ("scripts", "round2/scripts", "round3/scripts", "round4/transition/scripts",
                 "round4/audit/scripts", "round5/scripts"):
    sys.path.append(str(BASE / relative))

from behavior_stats import main_comparisons, registry_check
from hc_sources_audit import load_hc_scores
from scan_sources_audit import load_scan_times
from score_sources_audit import load_score_audit
from timing_rules import link_visits, scan_order
from transition_sources import measure_scan


def module_from_file(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    source = importlib.util.module_from_spec(spec)
    sys.modules[name] = source
    spec.loader.exec_module(source)
    return source


def require(condition, message):
    if not condition:
        raise ValueError(message)


def tracked(path):
    path = Path(path).resolve()
    digest = sha256(path.read_bytes()).hexdigest()
    if path in HASHES and HASHES[path] != digest:
        raise ValueError(f"Source changed during analysis: {path.name}")
    HASHES[path] = digest
    return path


def read_csv(path, **kwargs):
    return pd.read_csv(tracked(path), float_precision="round_trip", **kwargs)


def save(table, path):
    path.parent.mkdir(parents=True, exist_ok=True)
    target = path.with_suffix(".pending")
    table.to_csv(target, index=False, na_rep="NA", float_format="%.17g", lineterminator="\n")
    target.replace(path)


def save_json(obj, path):
    def numerical(value):
        if isinstance(value, np.generic):
            return value.item()
        raise TypeError(type(value).__name__)
    path.parent.mkdir(parents=True, exist_ok=True)
    target = path.with_suffix(".pending")
    target.write_text(json.dumps(obj, indent=2, ensure_ascii=False, allow_nan=False,
                                 default=numerical) + "\n", encoding="utf-8")
    target.replace(path)


def author_roster():
    data = read_csv(AUTHOR / "imaging/input_manifest_dbs.csv")
    named = data.condition.map({1:"HC", 2:"OFF", 3:"ON"})
    from_scan = data.scan.str.extract(r"^sub-(HC|STNoff|STNon)\d+$", expand=False).map(
        {"HC":"HC", "STNoff":"OFF", "STNon":"ON"})
    require(named.notna().all() and named.equals(from_scan), "105 source coding conflicts with scan labels")
    return data.assign(condition=named)


def exact_join(left, right, keys):
    joined = left.merge(right, on=keys, how="outer", validate="one_to_one", indicator=True)
    require(joined.pop("_merge").eq("both").all(), f"Unmatched records for {keys}")
    return joined


def clinical_inputs():
    registry_check()
    pairs = read_csv(BASE / "private/clinical/Clinical_Imaging_Pairs_25.csv")
    all_clinical = read_csv(BASE / "private/clinical/Clinical_Score_Pairs_27.csv")
    frozen = read_csv(BASE / "private/results/Main_Pairs.csv")[KEYS + ["fold"]]
    pairs = exact_join(pairs, frozen, KEYS).sort_values("patient_id", ignore_index=True)
    require(len(pairs) == 25 and all(pairs[k].is_unique for k in KEYS + ["study_code"]),
            "Ambiguous frozen pairs")
    items = read_csv(BASE / "private/clinical/clinical_identity/results/STN_scores_long.csv")
    dictionary = read_csv(BASE / "results/Score_Item_Dictionary.csv")
    before = pd.read_csv(BASE / "results/Clinical_Paired_Results.csv", float_precision="round_trip")
    profile_module = module_from_file("r6_round2_score_components", BASE / "round2/scripts/clinical.py")
    clinical_table = main_comparisons(pairs, "clinical")
    np.testing.assert_allclose(before.set_index("endpoint").loc[clinical_table.endpoint, "fdr_q"],
                               clinical_table.fdr_q, rtol=1e-12, atol=1e-14)
    clinical = profile_module.analyze_clinical(pairs, dictionary, clinical_table, items)
    require(clinical.audit["composition_status"] == "verified_from_archived_manual_items",
            "Unverified score partition")
    author = read_csv(AUTHOR / "clinical/paired_inputs_pseudonyms.csv")
    links = read_csv(AUTHOR / "clinical/workbook_row_links_pseudonyms.csv")
    author = exact_join(author, links, ["research_pair"])
    roster = author_roster()
    raw_column = next(c for c in links if c.startswith("PD开关机fMRI评分_202011_gr_20201228.xlsx:"))
    for condition in ("off", "on"):
        pairs[f"{condition}_key"] = pairs[f"{condition}_scan_id"].str.casefold()
        author[f"{condition}_key"] = author[f"{condition.upper()}_scan"].str.casefold()
    verified = exact_join(pairs, author, ["on_key", "off_key"])
    for side_idx, cond in enumerate(("off", "on")):
        side = cond.upper()
        np.testing.assert_array_equal(verified[f"{cond}_key"], verified[f"{side}_scan"].str.casefold())
        np.testing.assert_array_equal(verified[f"total_{cond}"], verified[f"UPDRS_III_{side}"])
        historical = items.loc[items.dbs_condition.eq(side) & items.participant_id.notna()].set_index(
            "scan_id", verify_integrity=True)
        corresponding = historical.loc[verified[f"{cond}_scan_id"]]
        np.testing.assert_array_equal(corresponding.study_code, verified.study_code)
        raw_row = verified[raw_column].str.split("/").str[side_idx].astype(int)
        np.testing.assert_array_equal(corresponding.source_row.astype(int), raw_row)
        by_scan = roster.loc[roster.condition.eq(side)].set_index("scan", verify_integrity=True)
        np.testing.assert_array_equal(by_scan.loc[verified[f"{cond}_scan_id"], "pair_id"],
                                      verified.patient_id)
    off_reference = read_csv(OFF_MODULE / "private/inputs/Off_Scores.csv")
    compared = exact_join(pairs, off_reference.rename(columns={"key": "off_scan_id"}), ["off_scan_id"])
    for endpoint in ENDPOINTS:
        np.testing.assert_array_equal(compared[f"{endpoint}_off"],
                                      compared["motor_total" if endpoint == "total" else endpoint])
    off_dates = compared.set_index("patient_id").visit_status_y.eq("verified_identity_condition_visit")
    pairs["date_verified_off"] = pairs.patient_id.map(off_dates)

    scans, _, scan_hash = load_scan_times(WORKSPACE, BASE, PRIVATE)
    score_rows, score_audit, scores_hash = load_score_audit(WORKSPACE, BASE, pairs)
    hc, _, hc_hash = load_hc_scores(WORKSPACE, BASE, PRIVATE)
    for table in (scan_hash, scores_hash, hc_hash):
        for path, digest in table.items():
            require(sha256(Path(path).read_bytes()).hexdigest() == digest, "Audit source digest mismatch")
            HASHES[Path(path).resolve()] = digest
    require(score_rows[["identity_confirmed", "condition_confirmed", "score_source_confirmed"]].all().all(),
            "An original item/identity/DBS assessment could not be reconciled")
    visits, groups = link_visits(score_rows, scans, len(pairs))
    orders = scan_order(scans)
    require(set(hc.scan_id.str.casefold()) == set(roster.loc[roster.condition.eq("HC"), "scan"].str.casefold()),
            "Health control imaging/score audit domains disagree")
    require(hc.motor_score.isna().all() and not hc.measured_zero_verified.any(),
            "HC assessment evidence differs from prior record")
    same_day = groups.set_index("patient_id")[["ON", "OFF"]].eq("Confirmed same day").all(axis=1)
    pairs["strict_both_same_day"] = pairs.patient_id.map(same_day)
    facts = dict(
        matched_author_pairs=len(verified), original_stn_clinical_pairs=len(all_clinical),
        exact_author_totals=2*len(verified), author_original_excel_rows_verified=2*len(verified),
        original_item_comparisons=score_audit["raw_stn_rows_dual_source_exact"],
        matched_33_item_records=score_audit["frozen_score_rows_archived_33_items_and_total_exact"],
        old_comparison_workbook_byte_hash_still_equal=score_audit["comparison_archive_sha_match"],
        on_off_date_verified=int(pairs.date_verified.sum()), off_only_date_verified=int(pairs.date_verified_off.sum()),
        both_same_day=int(same_day.sum()), confirmed_same_visit_both=int(groups.group.eq("A").sum()),
        order_summary=orders.scan_order.value_counts().to_dict(), timing_groups=groups.group.value_counts().to_dict(),
        clinical_hc_covered=len(hc), hc_documented_scores=int(hc.motor_assessment_documented.sum()),
        clinical_scale="33 manual items; official version unconfirmed",
        manual_components=clinical.audit, zero_off_rates={m:int(pairs[f"{m}_off"].eq(0).sum()) for m in ENDPOINTS},
    )
    save(pairs, PRIVATE / "clinical_pairs.csv")
    save(visits, PRIVATE / "visit_audit.csv")
    save(clinical_table, RESULTS / "Behavior_Clinical_Paired.csv")
    save(clinical.profile, RESULTS / "Behavior_Clinical_Response_Profile.csv")
    save(clinical.composition, RESULTS / "Behavior_Clinical_Composition.csv")
    return pairs, all_clinical, facts


def read_window_metrics():
    inv = read_csv(RUN / "private/scans.csv")
    require(inv.scan.is_unique and inv.author_scan_id.is_unique and
            inv.condition.value_counts().to_dict() == {"HC":15,"ON":25,"OFF":25},
            "Window scan inventory differs from the 105 cohort")
    reference = author_roster()
    for cond in ("ON", "OFF", "HC"):
        a = inv.loc[inv.condition.eq(cond)]
        b = reference.loc[reference.condition.eq(cond)]
        require(set(a.author_scan_id.str.casefold()) == set(b.scan.str.casefold()), "105 scan IDs differ")
    metrics, edges = [], []
    for row in inv.itertuples(index=False):
        archive = tracked(RUN / "private/frames" / (row.scan + ".npz"))
        with np.load(archive, allow_pickle=False) as data:
            for mode, key in (("main","labels"),("fd_s1","labels_qc")):
                labels = data[key]
                require(labels.shape == (210,) and np.isin(labels, [-1, 1, 2, 3, 4]).all(), "Invalid label clock")
                measured = measure_scan(np.where(labels>0, labels.astype(int)-1, -1))
                flags = dict(window=mode, scan_id=row.scan, participant_id=row.subject, condition=row.condition,
                             fold=row.fold)
                record = dict(**flags, valid_frames=int((labels>0).sum()))
                for i in range(4):
                    boundaries = np.diff(np.r_[0, labels == i+1, 0])
                    lengths = np.flatnonzero(boundaries == -1) - np.flatnonzero(boundaries == 1)
                    # Preserve the operation order of the frozen V3 state-feature writer.
                    duration = float(np.mean(lengths*2.1)) if len(lengths) else np.nan
                    np.testing.assert_allclose(duration, measured.durations[i], atol=1e-12, rtol=0, equal_nan=True)
                    record[f"duration_{i+1}"] = duration
                    record[f"coverage_{i+1}"] = measured.coverages[i]
                    for j in range(4):
                        edges.append(dict(**flags, from_state=STATES[i], to_state=STATES[j],
                                          count=int(measured.counts[i, j]), p_weida=measured.p_weida[i, j],
                                          p_exit=measured.p_exit[i, j]))
                metrics.append(record)
    return pd.DataFrame(metrics), pd.DataFrame(edges)


def joined_window(pairs, metrics, mode):
    measures = [f"{metric}_{i}" for metric in ("duration", "coverage") for i in range(1,5)]
    frame = pairs.copy()
    for cond in ("off", "on"):
        group = metrics.loc[metrics.window.eq(mode) & metrics.condition.eq(cond.upper()),
                            ["participant_id", "scan_id", "fold", *measures]]
        group = group.rename(columns={"participant_id":"patient_id","scan_id":f"{cond}_scan_id",
                                      **{name:f"{name}_{cond}" for name in measures}})
        frame = exact_join(frame, group, ["patient_id", f"{cond}_scan_id", "fold"])
    for i in range(1,5):
        frame[f"duration_{i}_change"] = frame[f"duration_{i}_on"] - frame[f"duration_{i}_off"]
        frame[f"delta_coverage_{i}"] = frame[f"coverage_{i}_on"] - frame[f"coverage_{i}_off"]
    for side in ("on", "off"):
        cover = frame[[f"coverage_{i}_{side}" for i in range(1,5)]]
        finite = cover.notna().all(axis=1)
        require((cover.loc[~finite].isna().all(axis=1)).all(), "Partial coverage closure")
        np.testing.assert_allclose(cover.loc[finite].sum(axis=1), 1., atol=1e-12, rtol=0)
    return frame.sort_values("patient_id", ignore_index=True)
