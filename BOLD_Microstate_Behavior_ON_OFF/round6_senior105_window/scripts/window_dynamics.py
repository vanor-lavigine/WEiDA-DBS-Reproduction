"""Recount the two annotated 105 windows on the acquisition clock and run archived inference."""
import argparse
from hashlib import sha256
from importlib.util import module_from_spec, spec_from_file_location
import json
import os
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
MODULE = ROOT.parent
REPO = MODULE.parent
WORK = REPO.parent
PRIVATE = ROOT / "private/dynamics"
PUBLIC = ROOT / "results"
STATES = ("M1", "M2", "M3", "M4")
WINDOWS = ("main", "fd_s1")
for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[key] = "1"
os.environ["NUMBA_CACHE_DIR"] = str(PRIVATE / "numba")
os.environ["MPLCONFIGDIR"] = str(PRIVATE / "matplotlib")
sys.dont_write_bytecode = True

import numpy as np
import pandas as pd

V4 = REPO / "V4_Microstate_Statistical_Significance"
V6 = REPO / "V6_DBS_ON_OFF_Microstate_Dynamics"
SOURCE = V4 / "workflow/source"
POOLED = WORK / "WEiDA-A3-Pooled-20261130/BOLD_Microstate_Pooled_No5Fold/scripts"
PATHS = [MODULE / "scripts", MODULE / "round2/scripts", MODULE / "round4/transition/scripts",
         MODULE / "round5/scripts", V4 / "scripts", REPO / "V4_WEiDA_Statistical_Framework_Microstate/scripts",
         SOURCE / "V4_BOLD_Microstate_Reliability/scripts", SOURCE / "V3_BOLD_Microstate_Method_Optimization/scripts",
         WORK / "WEiDA-DBS-V3/V3_BOLD_Microstate_Method_Optimization/scripts",
         REPO / "experiments/bold_microstates_v1", V6 / "scripts",
         REPO / "V5_Microstate_Nonsignificant_Endpoint_Optimization/scripts", POOLED]
sys.path[:0] = [str(p) for p in PATHS]

from transition_sources import measure_scan
from micro_inputs import FEATURES, scheme
from transition_stats import group_statistics
from transition_summaries import describe_quality, hc_reference, summarize_m4
from transition_io import CFG as TRANSITION_CFG, verify_registry
from round5_io import CFG as R5
from behavior_stats import main_comparisons
from brain import brain
from row_ilr import p2
from pooled_statistics import source_tables, v4_statistics
from pooled_stats_round5 import whole_vector
from m4_dynamics import run_m4_dynamics
from motion_sensitivity import _metadata, _models, _quality_changes, _descriptives, _retained
from v5_data import counts_episodes


def require(test, reason):
    if not test:
        raise ValueError(reason)


def csv_read(path):
    return pd.read_csv(path, float_precision="round_trip")


def save(table, path):
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_suffix(".pending")
    table.to_csv(temporary, index=False, encoding="utf-8-sig", na_rep="NA", lineterminator="\n")
    temporary.replace(path)


def private_path(window, what):
    return PRIVATE / f"{window}_{what}.csv"


def json_write(value, path):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(value, indent=2, ensure_ascii=False, allow_nan=False) + "\n", encoding="utf-8")


def import_offhc():
    path = WORK / "WEiDA-Behavior-OFFHC/BOLD_Microstate_Behavior_OFF_HC/scripts/run_behavior_offhc.py"
    spec = spec_from_file_location("senior105_offhc_stats", path)
    module = module_from_spec(spec)
    spec.loader.exec_module(module)
    module.verify_registry(module.read_csv(module.REGISTRY))
    return module


def raw_data(scan, archive):
    labels = {}
    for window, key in zip(WINDOWS, ("labels", "labels_qc")):
        stored = archive[key]
        require(stored.shape == (210,) and np.issubdtype(stored.dtype, np.integer)
                and np.isin(stored, [-1, 1, 2, 3, 4]).all(), "Expected 210 acquisition-indexed, 1–4 state labels")
        labels[window] = np.where(stored > 0, stored - 1, -1)
    fd = archive["fd"]
    require(fd.shape == (210,) and np.isnan(fd[0]) and np.isfinite(fd[1:]).all(), "FD acquisition clock")
    mask_only = _retained(fd, labels["main"])
    np.testing.assert_array_equal(mask_only >= 0, labels["fd_s1"] >= 0)
    labels["fd_mask_only"] = mask_only
    scores, gfp = np.abs(archive["corr"]), archive["gfp"]
    require(scores.shape == (210,4) and gfp.shape == (210,), "Spatial score or GFP clock")
    keys = dict(scan_id=scan.scan, participant_id=scan.subject, condition=scan.condition, fold=int(scan.fold))
    covariates = {}
    for key in ("fd", "dvars", "std_dvars"):
        series = archive[key]
        require(series.shape == (210,) and np.isfinite(series[1:]).all(), "Confound time series missing")
        covariates[key] = float(np.nanmean(series))
    return keys, labels, covariates, scores, gfp


def measure(keys, labels, covariates, scores, gfp):
    tr = measure_scan(labels)
    valid = labels >= 0
    require(valid.any() and np.isfinite(scores[valid]).all() and np.isfinite(gfp[valid]).all(),
            "An annotated scan is empty or has non-finite features")
    readout = dict(zip(FEATURES, scheme((labels, scores, gfp), np.arange(4))))
    row = dict(keys, acquired_trs=210, valid_trs=int(valid.sum()), n_blocks=len(tr.block_starts),
               n_adjacent=int(tr.counts.sum()), interior_unlabeled=int(tr.block_ends[-1] - tr.block_starts[0] + 1 - valid.sum()),
               switching_rate=readout["switching_rate"], **covariates)
    for stem, arr in (("frames", tr.frames), ("episodes", tr.episodes), ("enters",tr.enters), ("exits",tr.exits),
                      ("starts",tr.starts), ("ends",tr.ends), ("duration_seconds",tr.durations), ("coverage",tr.coverages),
                      ("occurrence_per_second",tr.occurrences)):
        row.update({f"{stem}_{s}": v for s,v in zip(STATES, arr)})
    for k, state in enumerate(STATES,1):
        np.testing.assert_allclose(readout[f"duration_{k}"], tr.durations[k-1], equal_nan=True)
        for stem in ("gev", "dispersion"):
            row[f"{stem}_{state}"] = readout[f"{stem}_{k}"]
    counts, episodes, internal = counts_episodes(labels)
    np.testing.assert_array_equal(counts, tr.counts)
    for index in range(4):
        for name, lengths in (("window", episodes[index]), ("edge", internal[index])):
            for stat, quantile in (("median", .5), ("p75", .75)):
                row[f"dwell_{name}_{stat}_{index+1}"] = np.quantile(lengths, quantile) if lengths else np.nan
    row["dwell_edge_mean_4"] = np.mean(internal[3]) if internal[3] else np.nan
    for i,j in np.ndindex(4,4):
        row[f"N_{STATES[i]}_{STATES[j]}"] = int(tr.counts[i,j])
    matrices = [dict(keys, from_state=STATES[i], to_state=STATES[j], count=int(tr.counts[i,j]),
                     p_weida=tr.p_weida[i,j], p_exit=tr.p_exit[i,j]) for i,j in np.ndindex(4,4)]
    return row, matrices


def collect():
    roster = csv_read(ROOT / "private/scans.csv").sort_values("scan")
    require(len(roster)==65 and roster.scan.is_unique and roster.subject.nunique()==40 and
            roster.groupby("subject").fold.nunique().eq(1).all() and
            roster.groupby("condition").size().to_dict()=={"HC":15, "ON":25, "OFF":25}, "Frozen five-fold roster")
    tables = {window:([],[]) for window in (*WINDOWS,"fd_mask_only")}
    receipts = {}
    for scan in roster.itertuples(index=False):
        path = ROOT / f"private/frames/{scan.scan}.npz"
        receipts[path.name] = sha256(path.read_bytes()).hexdigest()
        with np.load(path, allow_pickle=False) as archive:
            keys, labels, covariates, scores, gfp = raw_data(scan, archive)
            for window, tag in labels.items():
                features, matrix = measure(keys, tag, covariates, scores, gfp)
                tables[window][0].append(features)
                tables[window][1].extend(matrix)
    for window,(features,matrix) in tables.items():
        features, matrix = pd.DataFrame(features), pd.DataFrame(matrix)
        require(len(matrix)==1040 and
                not matrix.duplicated(["scan_id","from_state","to_state"]).any(), "Transition keys")
        np.testing.assert_array_equal(matrix.groupby("scan_id")["count"].sum(),
                                      features.set_index("scan_id").sort_index().n_adjacent)
        save(features, private_path(window,"Scans"))
        save(matrix, private_path(window,"Matrices"))
    json_write(receipts, PRIVATE / "Frame_SHA256.json")


def pair_data(scans):
    patients = scans.loc[scans.condition.isin(("ON","OFF"))]
    require(not patients.duplicated(["condition","participant_id"]).any(), "Duplicate patient visits")
    result = pd.DataFrame(index=pd.Index(sorted(patients.participant_id.unique()), name="patient_id"))
    for side in ("on","off"):
        visit = patients.loc[patients.condition.eq(side.upper())].set_index("participant_id").reindex(result.index)
        require(visit.scan_id.notna().all(), "Unmatched patient condition or scan")
        if "fold" in result:
            np.testing.assert_array_equal(result.fold, visit.fold)
        result["fold"] = visit.fold
        result[f"{side}_scan_id"] = visit.scan_id
        for k,state in enumerate(STATES,1):
            result[f"duration_{k}_{side}"] = visit[f"duration_seconds_{state}"]
    for k in range(1,5):
        result[f"duration_{k}_change"] = result[f"duration_{k}_on"] - result[f"duration_{k}_off"]
    return result.reset_index()


def clinical_duration(scans):
    offhc = import_offhc()
    bootstrap = offhc.Resampling(offhc.CFG["seed"], 0, offhc.CFG["bootstrap_draws"])
    rows=[]
    for k,state in enumerate(STATES,1):
        vectors = [scans.loc[scans.condition.eq(c)].sort_values("participant_id")[f"duration_seconds_{state}"]
                   for c in ("OFF","HC")]
        rows.append(dict(state=state, duration=f"duration_{k}", contrast="OFF-HC", family_size=4,
                         **offhc.group_test(*vectors,bootstrap)))
    offhc_results = offhc.fdr(pd.DataFrame(rows),4)
    pairs = pair_data(scans)
    duration = main_comparisons(pairs, "duration")
    hc = scans.loc[scans.condition.eq("HC")].sort_values("scan_id").duration_seconds_M4.to_numpy()
    cfg = json.loads((MODULE/"round2/configs/protocol.json").read_text(encoding="utf-8"))["m4_reference"]
    patterns, stats, reference, _, _ = brain(pairs, duration, hc, tolerance=cfg["zero_tolerance_s"],
                                            draws=cfg["draws"], seed=cfg["seed"])
    return {"Duration_OFFHC":offhc_results, "Duration_ONOFF":duration, "M2_M4_Patterns":patterns,
            "M2_M4_Statistics":stats, "M4_HC_Reference":reference}


def transitions(scans, matrices):
    verify_registry()
    group, comparisons, corrections = group_statistics(matrices, TRANSITION_CFG)
    require(corrections.groupby("method").size().to_dict()=={"ExitConditional":36,"WEiDA":36}, "BH36/Holm36 family")
    tables = {"Transition_Groups": group, "Transition_Contrasts": comparisons, "Transition_Corrections": corrections,
              "Transition_Exposure":describe_quality(scans), "Transition_HC_Reference":hc_reference(group, comparisons),
              "M4_Transition_Summary":summarize_m4(group, comparisons, scans, matrices)}
    omnibus, _ = whole_vector(matrices)
    omnibus["Omnibus_Transition_Results"]["method"] = "A3 five-fold, 12 WEiDA-denominator probabilities"
    m4 = run_m4_dynamics(scans, matrices, comparisons, seed=R5["seed"],bootstrap=R5["bootstrap_draws"])
    del m4["private_pairs"]
    ilr = p2(matrices)
    require(len(ilr["Transition_ILR_Omnibus"])==5, "Row-wise ILR family")
    return tables | omnibus | m4 | ilr


def read_motion_meta(scans):
    keys = pair_data(scans).rename(columns={"patient_id":"participant_id"})[
        ["participant_id","on_scan_id","off_scan_id","fold"]]
    origin = json.loads((MODULE/"private/round4/transition/Transition_Input_Hashes.json").read_text(encoding="utf-8-sig"))
    metadata, _ = _metadata(keys, MODULE, WORK, {}, origin["file_sha256"])
    for key, from_source in (("FD","fd"),("std_DVARS","std_dvars"),("raw_DVARS","dvars")):
        visits = scans.loc[scans.condition.isin(["ON","OFF"])].pivot(index="participant_id",columns="condition",values=from_source)
        np.testing.assert_allclose(metadata[key], (visits.ON - visits.OFF).reindex(metadata.index), rtol=0, atol=1e-10)
    return keys, metadata


def motion_tests(scans, base, mask_only, separately_decoded):
    pairs, metadata = read_motion_meta(scans)
    seed, boots = R5["seed"], R5["bootstrap_draws"]
    original = _quality_changes(base, pairs)
    require(original.index.equals(metadata.index) and np.isfinite(original).all().all(), "Paired motion design keys")
    models = _models(original, metadata, seed, R5["permutations"], boots)
    require(models.correction_slot.eq(True).sum()==8, "Original P3 multiplicity")
    diagnostics = []
    for name, matrices in (("fd_mask_only",mask_only),("fd_s1",separately_decoded)):
        checks = _quality_changes(matrices, pairs)
        diagnostics += _descriptives(checks, original, metadata.index, name, seed, boots)
    groups = {"all_annotated_pairs":metadata.index, "verified_order":metadata.index[metadata.order.ne("unverified")],
              "historical_dates_verified":metadata.index[metadata.legacy_date_verified],
              "round4_both_same_day":metadata.index[metadata.round4_both_same_day]}
    order_rows = []
    for name, participants in groups.items():
        evidence = metadata.loc[participants,"order"].value_counts()
        for row in _descriptives(original, original, participants, name, seed, boots):
            order_rows.append(dict(row, on_first=int(evidence.get("ON first",0)),
                                   off_first=int(evidence.get("OFF first",0)),unknown=int(evidence.get("unverified",0))))
    hours = metadata.interval_hours.dropna()
    order_rows.append(dict(analysis="scan_interval",endpoint="OFF_minus_ON_hours",n=len(hours),
                           effect=hours.median(),interval_min=hours.min(),interval_max=hours.max(),units="hours",
                           status="verified_original_timestamps"))
    order_rows.append(dict(analysis="order_effect",endpoint="omnibus_12",n=0,status="not_identifiable",
                           note="All verifiable pairs were scanned ON first"))
    return {"Motion_Models":models, "Motion_Mask_Comparison":pd.DataFrame(diagnostics), "Scan_Order":pd.DataFrame(order_rows)}


def v6_paths(scans, matrices):
    """Use the original V6 omnibus gate, 12 paths, and prespecified scalar families."""
    import paired as v6
    from v6_common import EDGE_COLUMNS, ILR, scalar_families

    data = source_tables(scans,matrices)
    pair_keys, meta = read_motion_meta(scans)
    output = []
    order_condition = meta.order.ne("unverified").to_numpy()
    frames = [data.loc[data.condition.eq(g)].set_index("subject").loc[meta.index] for g in ("ON","OFF")]
    fd, dv = meta.FD.to_numpy(), meta.std_DVARS.to_numpy()
    for name, axes in (("transition_omnibus",EDGE_COLUMNS),("coverage_ilr_omnibus",ILR)):
        arr = [t[axes].to_numpy() for t in frames]
        row, _, _ = v6.omnibus(*arr,fd,dv,order_condition)
        output.append(dict(endpoint=name,family="Exploratory omnibus",**row))
    om = v6.adjust(pd.DataFrame(output))
    scalars = []
    for family, endpoints in scalar_families().items():
        for endpoint in endpoints:
            row, _ = v6.scalar(frames[0][endpoint].to_numpy(),frames[1][endpoint].to_numpy(),fd,dv,order_condition)
            scalars.append(dict(endpoint=endpoint,family=family,**row))
    scalar_table = v6.classify(v6.adjust(pd.DataFrame(scalars)),om)
    return {"V6_Omnibus_2":v6.classify(om,om), "V6_Scalar_Families":scalar_table,
            "V6_Path_12":scalar_table.loc[scalar_table.family.eq("Transition localization")].copy()}


def public_write(tables):
    for key, partitions in tables.items():
        joined = pd.concat(partitions, ignore_index=True)
        forbidden = {"scan_id","participant_id","patient_id","subject","scan","author_scan_id","on_scan_id","off_scan_id"}
        require(not forbidden.intersection(joined.columns), key + " contains private columns")
        save(joined, PUBLIC / f"Dynamics_{key}.csv")


def stats_run():
    tables = {}
    for window in WINDOWS:
        print("Inference:",window,flush=True)
        scans, matrices = (csv_read(private_path(window,what)) for what in ("Scans","Matrices"))
        current = clinical_duration(scans) | transitions(scans,matrices)
        if window == "main":
            masked = csv_read(private_path("fd_mask_only","Matrices"))
            decoded = csv_read(private_path("fd_s1","Matrices"))
            current.update(motion_tests(scans,matrices,masked,decoded))
        current.update(v4_statistics(scans,matrices))
        current.update(v6_paths(scans,matrices))
        for key,table in current.items():
            table = table.copy()
            table.insert(0,"window",window)
            tables.setdefault(key,[]).append(table)
        public_write(tables)
        print("Saved",len(current),"tables for window",window,flush=True)


def check_original():
    from transition_sources import load_transition_sources
    frozen = load_transition_sources(WORK,MODULE)
    matrix = frozen.matrices
    previous = csv_read(MODULE/"private/round4/transition/results/Transition_Matrix_All_Scans.csv")
    keys=["scan_id","from_state","to_state"]
    for field in ("count","p_weida","p_exit"):
        np.testing.assert_allclose(matrix.set_index(keys).sort_index()[field],
                                   previous.set_index(keys).sort_index()[field], rtol=0,atol=1e-12,equal_nan=True)
    res, _ = whole_vector(matrix)
    old = csv_read(MODULE/"round5/results/Omnibus_Transition_Results.csv").iloc[0]
    now = res["Omnibus_Transition_Results"].iloc[0]
    np.testing.assert_allclose([now.wald_statistic,now.raw_p],[old.wald_statistic,old.raw_p], rtol=1e-12,atol=0)
    dur=clinical_duration(frozen.scan_metrics)
    checks=(("Duration_OFFHC",WORK/"WEiDA-Behavior-OFFHC/BOLD_Microstate_Behavior_OFF_HC/results/OFF_HC_Duration_Comparisons.csv",["effect_s","raw_p","fdr_q"]),
            ("Duration_ONOFF",MODULE/"results/Duration_Paired_Results.csv",["mean_change","raw_p","fdr_q"]),
            ("M4_HC_Reference",MODULE/"round2/results/M4_HC_Reference_Summary.csv",["distance_change_mean_s","ci95_low_s","ci95_high_s"]))
    for name, path, cols in checks:
        np.testing.assert_allclose(dur[name][cols],csv_read(path)[cols],rtol=0,atol=1e-11,equal_nan=True)
    # Hand-computable counterexample: the same state on two sides of a gap contributes two episodes.
    m=measure_scan(np.array([0,0,-1,0,1,-1,1,1]))
    np.testing.assert_array_equal(m.frames, [3,3,0,0])
    np.testing.assert_array_equal(m.episodes,[2,2,0,0])
    require(m.counts[0,0]==m.counts[0,1]==m.counts[1,1]==1 and m.counts.sum()==3, "Bridged a gap")
    archive = json.loads((V4/"workflow/Freeze_Manifest.json").read_text(encoding="utf-8-sig"))["local_archive_collections"]
    directory = WORK / next(x["path"] for x in archive if x["role"] == "A3 archived leave-out backfits")
    original = csv_read(WORK/"WEiDA-DBS-V6"/V6.name/"private/results/Frozen_Cohort_Features.csv").set_index("scan")
    templates = csv_read(V4/"results/Fold_Templates.csv")
    maxima = []
    for scan in frozen.scan_metrics.itertuples(index=False):
        rows = templates.loc[templates.fold.eq(scan.fold)].sort_values("original_state")
        state = rows.state.to_numpy(int)-1
        reference = original.loc[scan.scan_id]
        with np.load(directory/f"{scan.scan_id}.npz",allow_pickle=False) as arrays:
            labels = np.where(arrays["labels"]>=0,state[arrays["labels"]],-1)
            feat,_ = measure({},labels,{},np.abs(arrays["corr"][:,np.argsort(state)]),arrays["gfp"])
        for raw, aligned in (("duration","duration_seconds"),("coverage","coverage"),("occurrence","occurrence_per_second"),
                             ("gev","gev"),("dispersion","dispersion")):
            actual = [feat[f"{aligned}_{s}"] for s in STATES]
            expect = [reference[f"{raw}_{k}"] for k in range(1,5)]
            np.testing.assert_allclose(actual,expect,rtol=0,atol=1e-12,equal_nan=True)
            maxima.append(float(np.nanmax(np.abs(np.asarray(actual) - expect))))
        dwell = [key for key in feat if key.startswith("dwell_")]
        np.testing.assert_allclose([feat[k] for k in dwell],reference[dwell].to_numpy(float),equal_nan=True)
    json_write({"historical_scans":65,"historical_transition_cells":1040,"historical_Wald":float(now.wald_statistic),
                "historical_P":float(now.raw_p),"historic_durations_and_HC_reference_verified":True,
                "maximum_absolute_error_historical_first_five_feature_families":max(maxima),
                "all_historical_scan_dwell_quantiles_verified":True,
                "count_rows_with_gaps_and_self_loops_verified":True}, PUBLIC/"Dynamics_Original_Replay.json")


if __name__ == "__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--stage", choices=["check-original","measure","statistics","all"],default="all")
    stage=parser.parse_args().stage
    PRIVATE.mkdir(parents=True,exist_ok=True)
    PUBLIC.mkdir(parents=True,exist_ok=True)
    if stage in ("check-original","all"):
        check_original()
        print("Verified frozen-window controls.",flush=True)
    if stage in ("measure","all"):
        collect()
        print("Wrote acquisition-indexed private scan and matrix tables.",flush=True)
    if stage in ("statistics","all"):
        stats_run()

