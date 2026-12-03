"""Refit the historical 105 A3 model inside the author's original-clock intervals.

The recipient file contains raw, one-based, inclusive endpoints. Fit the archived
G1 method on within-window peaks, hold participants out by the historical fold,
and save per-scan outputs on the physical 210-TR acquisition clock. The workbook
and all contributing ROI, clinical, motion and model sources are read-only.
"""
import argparse
import gzip
import hashlib
import itertools
import json
import os
from pathlib import Path
import platform
import sys


EXPERIMENT = Path(__file__).resolve().parents[1]
REPO = EXPERIMENT.parents[1]
WORKSPACE = REPO.parent
PRIVATE = EXPERIMENT / 'private'
RESULTS = EXPERIMENT / 'results'
REPORTS = EXPERIMENT / 'reports'
WORKBOOK = WORKSPACE / '师姐105_去首尾后中间区间.xlsx'
AUTHOR = WORKSPACE / 'WEiDA_105_作者全流程_20261201'
SOURCE_REPO = WORKSPACE / 'WEiDA-DBS-V4'
V4 = SOURCE_REPO / 'V4_BOLD_Microstate_Reliability'
V3 = SOURCE_REPO / 'V3_BOLD_Microstate_Method_Optimization'
PUBLIC_V4 = REPO / 'V4_Microstate_Statistical_Significance'
COHORT = WORKSPACE / 'WEiDA-DBS-V6/V6_DBS_ON_OFF_Microstate_Dynamics/private/results/Frozen_Cohort_Features.csv'
RUNTIME = PRIVATE / 'engine_runtime'
os.environ['WEIDA_105_ROOT'] = str(WORKSPACE)
os.environ['NUMBA_CACHE_DIR'] = str(RUNTIME / 'numba')
for variable in ('OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'OMP_NUM_THREADS', 'NUMEXPR_NUM_THREADS'):
    os.environ[variable] = '1'
sys.dont_write_bytecode = True
sys.path.insert(0, str(V4 / 'scripts'))

import numpy as np
import numba
import openpyxl
import pandas as pd
import scipy
from scipy.io import loadmat
from threadpoolctl import threadpool_limits
import v4_models as model
import input_data as source


def require(condition, reason):
    if not condition:
        raise ValueError(reason)


def read_json(path):
    return json.loads(path.read_text(encoding='utf-8-sig'))


def write_json(path, obj):
    path.write_text(json.dumps(obj, ensure_ascii=False, indent=2, allow_nan=False) + '\n', encoding='utf-8')


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def common_from_s0(p, g0, g1):
    # S0 interpolates from the peaks and removes its first and last state runs.
    # G0 and G1 may have different switch boundaries on the same GFP peak train.
    g0_labels = model.peak_labels(p, np.abs(p.units @ g0.T))
    g1_labels = model.peak_labels(p, np.abs(p.units @ g1.T))
    return (g0_labels >= 0) & (g1_labels >= 0)


def audited_sources():
    bounds_dir = AUTHOR / 'analysis/scan_windows'
    bounds_file = bounds_dir / 'matlab_boundary_rows.json'
    raw_audit = bounds_dir / 'verified_scan_windows.json'
    mat_file = AUTHOR / 'imaging/author105_dbs.mat'
    src_manifest = AUTHOR / 'imaging/input_manifest_dbs.csv'
    quality_file = V4 / 'private/frozen_dvars.json'
    receipt_file = V4 / 'results/Frame_Quality_Input_Provenance.json'
    previous_banks = PUBLIC_V4 / 'results/Fold_Templates.csv'
    axis_file = V3 / 'manifests/ROI_Axis.csv'
    transfer = source.ARCHIVE / '_transfer'
    paths = [WORKBOOK, bounds_file, raw_audit, mat_file, src_manifest, quality_file,
             receipt_file, previous_banks, axis_file, COHORT, source.AUDIT, source.FROZEN,
             source.HISTORY, transfer / 'source-sha256.json', transfer / 'hc-source-sha256.json',
             bounds_dir / 'export_middle_bounds.mjs', bounds_dir / 'replay_matlab_boundaries.m', V4 / 'private/V4_Maps.npz',
             AUTHOR / 'public_source/StateSpace_modelling.m', V4 / 'configs/protocol.json',
             V3 / 'manifests/provenance_gate.json', V4 / 'results/Lambda_Selection.json',
             V4 / 'scripts/v4_models.py', V3 / 'scripts/input_data.py', V3 / 'scripts/fit_v3.py',
             V3 / 'scripts/models_v3.py', V3 / 'scripts/resample_fit.py',
             SOURCE_REPO / 'experiments/bold_microstates_v1/peak_states.py']
    hashes = {str(p.relative_to(WORKSPACE)): sha(p) for p in paths}
    require(Path(model.__file__).resolve() == V4 / 'scripts/v4_models.py', 'Frozen learner path')
    require(Path(source.__file__).resolve() == V3 / 'scripts/input_data.py', 'Frozen 105 loader path')
    require(sha(V4 / 'scripts/v4_models.py') == sha(PUBLIC_V4 / 'workflow/source/V4_BOLD_Microstate_Reliability/scripts/v4_models.py'), 'Public and locally executed G1/S1 implementations differ')
    require(source.BANDS['F1'] is None and model.TR == 2.1 and model.K == 4, 'Unexpected original F1 pipeline')
    require(read_json(V4 / 'results/Lambda_Selection.json')['lambda'] == 0.04 and model.CONFIG['g1']['n_init'] == 50, 'Unexpected G1 or S1 settings')

    book = openpyxl.load_workbook(WORKBOOK, read_only=True, data_only=True)
    try:
        require(book.sheetnames == ['中间区间'], 'Unexpected window sheet inventory')
        header, *records = book.active.values
    finally:
        book.close()
    require(tuple(header) == ('扫描 ID', '原始起始帧', '原始结束帧'), 'Unsupported workbook header')
    require(all(type(a) is int and type(b) is int and 1 <= a <= b <= 210 for _, a, b in records), 'Excel boundaries must be integer original-clock endpoints')
    windows = {k: (a, b) for k, a, b in records}
    require(len(windows) == len(records) == 65, 'Expected unique workbook scan keys')
    clocks = pd.DataFrame(read_json(raw_audit)['scans']).set_index('scan', verify_integrity=True)
    saved = pd.DataFrame(read_json(bounds_file)).set_index('scan', verify_integrity=True)
    manifest = pd.read_csv(src_manifest).set_index('scan', verify_integrity=True)
    scans, folds = model.cohort()
    profile = pd.read_csv(COHORT).set_index('scan', verify_integrity=True)
    require(set(manifest.index) == set(windows) == set(saved.index) == set(profile.index) == {r['scan'] for r in scans}, 'Scan populations differ')
    require(set(clocks.index[clocks.analysis.eq('纳入')]) == set(windows), 'Author selection mismatch')
    native = loadmat(mat_file, variable_names=['IDX','Time_all','expected_lengths','TR'], squeeze_me=True)
    idx = native['IDX'].ravel()
    clock = native['Time_all']
    require(np.all(np.isin(idx,[1,2,3,4])) and float(native['TR']) == 2.1 and clock.shape[1] == len(idx), 'Native MATLAB scan clock')
    lengths = native['expected_lengths'].ravel()
    require(np.array_equal(manifest.frames.to_numpy(), lengths), 'MATLAB lengths vs input manifest')
    require(len(idx) == int(manifest.frames.sum()), 'MATLAB total frames')
    receipt = read_json(receipt_file)
    require(sha(quality_file) == receipt['dvars_payload_sha256'] and sha(source.AUDIT) == receipt['fd_source_archive_sha256'] and receipt['scans'] == receipt['source_confounds_sha256_matches'] == 65, 'FD archive source receipt')
    with gzip.open(source.AUDIT, 'rt', encoding='utf-8-sig') as fh:
        stage = {r['label']: r for r in json.load(fh)['scans']}
    quality = read_json(quality_file)
    require(set(quality) == set(windows), 'Missing 105 motion traces')
    roi_names = pd.read_csv(axis_file).AAL78.tolist()
    require(roi_names == read_json(source.HISTORY)['axis'] and len(set(roi_names)) == 78, 'ROI order mismatch')
    frame = pd.read_csv(previous_banks, float_precision='round_trip').sort_values(['fold','state'])
    require(frame.columns[4:].tolist() == roi_names and len(frame)==20 and frame.stable.all(), 'Historical G1 axis/order mismatch')
    old_maps = frame[roi_names].to_numpy().reshape(5,4,78)
    bank_order = frame.original_state.to_numpy().reshape(5,4) - 1
    np.testing.assert_allclose(np.linalg.norm(old_maps,axis=-1), 1.0, atol=1e-12, rtol=0)
    details = []
    for item, fold in zip(scans, folds, strict=True):
        key = item['scan']
        start, stop = windows[key]
        entry, raw, src = manifest.loc[key], clocks.loc[key], saved.loc[key]
        require(item['roi_sha256'] == entry.sha256 and raw['csv'] == entry.frames == src.csv_length, 'ROI hash or row count mismatch')
        offset = int(entry.source_index_zero_based_start)
        require(raw.begin == 1+offset and raw.end == 210 and src.complete_start == src.first_end+1 and src.complete_end == src.last_start-1, 'Frame origin mismatch')
        require((start, stop) == (src.complete_start + offset, src.complete_end + offset), 'Workbook endpoint disagrees with the MATLAB LT replay')
        require(profile.at[key,'subject']==item['subject'] and profile.at[key,'condition']==item['condition'] and profile.at[key,'fold']==fold, 'Frozen person, DBS condition or fold mismatch')
        mi = int(src.matlab_scan_index)
        require(manifest.index[mi-1] == key, 'MATLAB index does not resolve to the named scan')
        pos = np.flatnonzero(clock[0] == mi)
        require(len(pos)==entry.frames and np.all(np.diff(pos)==1) and np.all(clock[1,pos] == entry.condition), 'Native condition or exposure mismatch')
        switches = np.flatnonzero(np.diff(idx[pos])!=0)
        # A switch index i separates raw CSV zero-based i and i+1.
        require(len(switches)>=2 and (start,stop)==(int(switches[0])+2+offset,int(switches[-1])+1+offset), 'Direct reconstruction from author MATLAB labels failed')
        roi = source.ARCHIVE / f'PD_DBS_zcc/derivatives/fmripost/{key}/{key}_BOLD_AAL1ctx_MNI_basic36_sm6.csv'
        hashes[str(roi.relative_to(WORKSPACE))] = item['roi_sha256']  # load_scans freshly checked the file.
        conf = stage[key]['confounds']
        require(item['confounds_sha256'] == conf['sha256'] and conf['initial_outliers'] == list(range(offset)), 'FD or source-clock receipt mismatch')
        fd = np.asarray(quality[key]['framewise_displacement'],float)
        np.testing.assert_allclose(fd, np.asarray(conf['motion_fd'],float), equal_nan=True, rtol=0, atol=1e-12)
        require(fd.shape==(210,) and np.isnan(fd[0]) and np.isfinite(fd[1:]).all() and (fd[1:]>=0).all(), 'Invalid FD acquisition clock')
        require(all(len(quality[key][field])==210 for field in ('std_dvars','dvars')), 'Invalid DVARS exposure')
        details.append(dict(scan=key,author_scan_id=key,subject=item['subject'],condition=item['condition'],fold=int(fold),raw_start=start,raw_end=stop,csv_start=start-offset,csv_end=stop-offset,source_start_offset=offset,roi_rows=int(entry.frames),roi_sha256=item['roi_sha256'],confounds_sha256=item['confounds_sha256']))
        old_archive = V4 / f'private/frames/A3/{key}.npz'
        hashes[str(old_archive.relative_to(WORKSPACE))] = sha(old_archive)
    return scans, np.asarray(folds), pd.DataFrame(details), quality, old_maps, bank_order, roi_names, hashes


def prepare_inputs(scans, meta, original_maps, bank_order):
    prepared, bolds, old_window = [], [], []
    with np.load(V4 / 'private/V4_Maps.npz', allow_pickle=False) as banks:
        old_g0, old_g1 = banks['G0'], banks['G1']
    for scan, m in zip(scans, meta.itertuples(), strict=True):
        bold = source.transform(scan['x'], 'F1')
        native = model.prepare(bold, 'N0')
        with np.load(V4 / f'private/frames/A3/{m.scan}.npz', allow_pickle=False) as old:
            historical = old['labels'] >= 0
            np.testing.assert_array_equal(historical, common_from_s0(native,old_g0[m.fold],old_g1[m.fold]))
            np.testing.assert_allclose(native.amplitude, old['gfp'], atol=1e-12, rtol=0)
            original_scores = np.abs(native.units @ original_maps[m.fold].T)
            np.testing.assert_allclose(original_scores[native.valid],old['corr'][native.valid][:,bank_order[m.fold]],rtol=0,atol=1e-12)
            old_raw = model.temporal_labels(old['corr'],native.amplitude,historical,0.04,normalization=np.mean(native.amplitude[native.valid]**2))
            np.testing.assert_array_equal(old_raw,old['labels'])
        annotation = (np.arange(210) >= m.raw_start-1) & (np.arange(210) < m.raw_end)
        require((native.valid[annotation]).all(), 'Workbook spans unavailable acquisition time')
        clipped = bold.copy()
        clipped[~annotation] = np.nan
        p = model.prepare(clipped, 'N0')
        np.testing.assert_array_equal(p.valid, annotation)
        require(len(p.peaks)>=4 and p.peaks[0]>m.raw_start-1 and p.peaks[-1]<m.raw_end-1, 'Training peaks need both neighbours inside the annotation')
        meta.loc[m.Index,'annotated_frames'] = int(annotation.sum())
        meta.loc[m.Index,'gfp_peaks'] = len(p.peaks)
        meta.loc[m.Index,'old_common_frames'] = int(historical.sum())
        prepared.append(model.Prepared(p.units, p.valid, p.amplitude, p.peaks, model.individual(p)))
        bolds.append(bold)
        old_window.append(historical)
    return prepared, bolds, old_window


def train_folds(prepared, meta, folds, old_maps):
    raw_banks, g0_banks, fit_rows = [], [], []
    for fold in range(5):
        train = folds != fold
        require(set(meta.loc[train,'subject']).isdisjoint(set(meta.loc[~train,'subject'])), 'Participant shared between training and held-out samples')
        counts = meta.loc[train].groupby('condition').size().to_dict()
        require(counts == {'HC':12,'OFF':20,'ON':20}, 'Unexpected training composition')
        fit = model.fit_bank('G1', prepared, meta.condition.to_numpy(), train)
        g0_banks.append(model.fit_bank('G0',prepared,meta.condition.to_numpy(),train).maps)
        fit_rows.append(dict(held_out_fold=fold, training_subjects=meta.loc[train,'subject'].nunique(), training_scans=int(train.sum()), training_peaks=int(meta.loc[train,'gfp_peaks'].sum()), starts=model.CONFIG['g1']['n_init'], converged=fit.n_converged, distinct_polished=fit.n_distinct_solutions, objective=fit.objective))
        raw_banks.append(fit.maps)
        print('Completed fold',fold,fit_rows[-1],flush=True)
    raw_banks = np.stack(raw_banks)
    matching = model.match_banks(raw_banks)
    rule = model.pair_match(old_maps[0], raw_banks[0])
    anchor_order = rule[0]
    raw_order = np.vstack([matching['order'][f][anchor_order] for f in range(5)])
    aligned = np.stack([raw_banks[f,raw_order[f]] for f in range(5)])
    signs = np.sign((old_maps[0][None,:,:]*aligned).sum(axis=-1))
    require(np.all(np.abs(signs)==1), 'Undefined orientation')
    aligned *= signs[:,:,None]
    canonical = np.argsort(anchor_order)
    within = pd.DataFrame(matching['rows'])
    within['state'] = canonical[within.state-1] + 1
    within = within.sort_values(['fold_i','fold_j','state'])
    between, matrices = [], []
    for fold in range(5):
        direct, sims, margins, passes = model.pair_match(old_maps[fold], raw_banks[fold])
        for i,j in itertools.product(range(4),repeat=2):
            product = np.dot(old_maps[fold,i],aligned[fold,j])
            matrices.append(dict(fold=fold,original_A3_state=i+1,new_aligned_state=j+1,spatial_r=product,abs_r=abs(product)))
        for i in range(4):
            between.append(dict(fold=fold,state=i+1,new_raw_state=int(raw_order[fold,i])+1,direct_old_to_new_state=int(direct[i])+1,abs_r=sims[i],bidirectional_gap=margins[i],passed_thresholds=bool(passes[i]),agrees_with_reference_label=bool(raw_order[fold,i]==direct[i]),within_study_stable=bool(matching['stable'][anchor_order[i]])))
    bridge = pd.DataFrame(between)
    bridge['historical_identification_valid'] = bridge.passed_thresholds & bridge.agrees_with_reference_label & bridge.within_study_stable
    return aligned, raw_banks, np.stack(g0_banks), raw_order, pd.DataFrame(fit_rows), within, bridge, pd.DataFrame(matrices)


def export_public_banks(aligned, order, roi_names):
    """Publish all 20 group templates and the 4x4 spatial match for each pair of folds."""
    header = pd.MultiIndex.from_product([range(5), range(1,5)], names=['fold','state'])
    maps = pd.DataFrame(aligned.reshape(20,78), index=header, columns=roi_names)
    maps.insert(0,'original_fit_cluster',order.ravel()+1)
    maps.to_csv(RESULTS / 'A3_Fold_Templates.csv')
    rows = []
    for first, second in itertools.combinations(range(5),2):
        r = aligned[first] @ aligned[second].T
        for source_state, target_state in np.ndindex(4,4):
            value = r[source_state,target_state]
            rows.append(dict(first_fold=first,second_fold=second,first_state=source_state+1,
                             second_state=target_state+1,spatial_r=value,abs_r=abs(value)))
    pd.DataFrame(rows).to_csv(RESULTS / 'A3_Within_Fold_Matrices.csv',index=False)


def labels_for(unsigned, p, mask, scale):
    raw = model.temporal_labels(unsigned, p.amplitude, mask, 0.04, normalization=scale)
    np.testing.assert_array_equal(raw>=0,mask)
    result = np.where(mask,raw+1,-1).astype(np.int8)
    for start,stop in source.runs(mask):
        local = model.temporal_labels(unsigned[start:stop],p.amplitude[start:stop],np.ones(stop-start,bool),0.04,normalization=scale)
        np.testing.assert_array_equal(result[start:stop],local+1)
    return result


def decode(meta, prepared, bolds, old_windows, quality, aligned, raw_g1, raw_g0, old_maps):
    frame_dir = PRIVATE / 'frames'
    frame_dir.mkdir(exist_ok=True)
    for m,p,bold,historical in zip(meta.itertuples(),prepared,bolds,old_windows,strict=True):
        motion = quality[m.scan]
        fd = np.asarray(motion['framewise_displacement'],float)
        fd_allowed = model.fd_mask(fd)
        scale = float(np.mean(p.amplitude[p.valid]**2))
        common = common_from_s0(p,raw_g0[m.fold],raw_g1[m.fold])
        peak_span = (np.arange(210)>=p.peaks[0]) & (np.arange(210)<=p.peaks[-1])
        require(not(common & ~peak_span).any() and np.any(common), 'Missing historical S0 common support inside the interval')
        qc_mask = p.valid & fd_allowed
        old_common = p.valid & historical
        signed = p.units @ aligned[m.fold].T
        unsigned = np.abs(signed)
        fixed = np.abs(p.units @ old_maps[m.fold].T)
        arrays = dict(labels=labels_for(unsigned,p,p.valid,scale), labels_qc=labels_for(unsigned,p,qc_mask,scale),
                      labels_common=labels_for(unsigned,p,common,scale), labels_common_qc=labels_for(unsigned,p,common&fd_allowed,scale),
                      labels_legacy_common=labels_for(unsigned,p,old_common,scale), labels_legacy_common_qc=labels_for(unsigned,p,old_common&fd_allowed,scale),
                      labels_fixed=labels_for(fixed,p,p.valid,scale), labels_fixed_qc=labels_for(fixed,p,qc_mask,scale),
                      annotated_mask=p.valid, new_s0_common_mask=common, original_s0_common_mask=historical, new_first_to_last_peak_mask=peak_span,
                      old_common_intersection_mask=old_common, fd_keep=fd_allowed,
                      bold=bold, units=p.units, corr=signed, corr_fixed=p.units @ old_maps[m.fold].T,
                      gfp=p.amplitude, fd=fd, std_dvars=np.asarray(motion['std_dvars'],float), dvars=np.asarray(motion['dvars'],float),
                      normalization_gfp_squared=np.array(scale), peaks_original_zero_based=p.peaks)
        path = frame_dir / f'{m.scan}.npz'
        tmp = path.with_suffix('.tmp.npz')
        np.savez_compressed(tmp,**arrays)
        tmp.replace(path)
        qc_count = int(qc_mask.sum())
        meta.loc[m.Index,'qc_frames'] = qc_count
        meta.loc[m.Index,'new_common_frames'] = int(common.sum())
        meta.loc[m.Index,'new_common_qc_frames'] = int((common & fd_allowed).sum())
        meta.loc[m.Index,'old_common_intersection_frames'] = int(old_common.sum())
        meta.loc[m.Index,'unchanged_vs_fixed_labels'] = int((arrays['labels'][p.valid] == arrays['labels_fixed'][p.valid]).sum())
        meta.loc[m.Index,'fd_mean_full'] = np.nanmean(fd)
        meta.loc[m.Index,'std_dvars_mean_full'] = np.nanmean(arrays['std_dvars'])
        meta.loc[m.Index,'fd_mean_annotated'] = np.nanmean(fd[p.valid])
        meta.loc[m.Index,'std_dvars_mean_annotated'] = np.nanmean(arrays['std_dvars'][p.valid])
        require(qc_count<=int(m.annotated_frames), 'FD enlargement of new mask')
    return meta


def summarize(meta, fit_rows, bridge, within, hashes, roi_names):
    measures = ['roi_rows','annotated_frames','gfp_peaks','qc_frames','new_common_frames','new_common_qc_frames','old_common_frames','old_common_intersection_frames','unchanged_vs_fixed_labels']
    for col in measures:
        meta[col]=meta[col].astype(int)
    by = meta.groupby('condition',sort=True)
    summary = by[measures].sum().join(by.size().rename('scans')).join(by.subject.nunique().rename('participants')).reset_index()
    summary.to_csv(RESULTS/'A3_Window_Exposure.csv',index=False)
    np.testing.assert_equal(int(summary.annotated_frames.sum()),12917)
    stable = bridge.groupby('state').historical_identification_valid.all()
    def total(column):
        return int(meta[column].sum())

    different_s0 = sum(
        not np.array_equal(archive['new_s0_common_mask'], archive['old_common_intersection_mask'])
        for archive in _archives(meta)
    )
    item = {
        'input_type': '105 fMRIPrep 21.0.2 AAL78, basic36 sm6, archived prefiltered ROI',
        'source_acquisition_frames': 210,
        'tr_seconds': model.TR,
        'groups': meta.condition.value_counts().to_dict(),
        'paired_pd': 25, 'hc_subjects': 15,
        'total_annotated_frames': total('annotated_frames'), 'roi_export_frames': total('roi_rows'),
        'min_annotated_frames': int(meta.annotated_frames.min()),
        'max_annotated_frames': int(meta.annotated_frames.max()),
        'median_annotated_frames': float(meta.annotated_frames.median()),
        'short_source_exports': int((meta.source_start_offset == 1).sum()),
        'matlab_worksheet_matches': len(meta), 'identical_scan_hashes_author_vs_frozen': len(meta),
        'historical_original_label_exact_replays': len(meta), 'fd_verified_original_clock': len(meta),
        'primary': 'Inclusive original acquisition window from Excel, F1 transform over the continuous source before cropping, N0 estimated inside the window, held-out S1.',
        'f1': '105 source prefiltered at 0.01-0.08 Hz. Archived linear detrend and mean removal on the continuous native run.',
        'algorithm': {
            'k': 4, 'atlas': 'AAL78', 'g1': model.CONFIG['g1'],
            'groups_weight': model.CONFIG['participant_weight'], 'fold_seed': model.CONFIG['fivefold_seed'],
            's1_lambda': 0.04, 'identification': model.CONFIG['identification'],
        },
        'total_peaks': total('gfp_peaks'), 'total_qc_frames': total('qc_frames'),
        'total_new_common_frames': total('new_common_frames'),
        'total_old_common_intersection_frames': total('old_common_intersection_frames'),
        'old_and_new_common_differ_scans': int(different_s0),
        'old_and_new_label_agreement_over_primary': total('unchanged_vs_fixed_labels') / total('annotated_frames'),
        'all_folds_train_complete': len(fit_rows) == 5,
        'cross_fold_stable': {f'M{k}': bool(v) for k,v in bridge.groupby('state').within_study_stable.all().items()},
        'old_state_correspondence': {f'M{k}': bool(v) for k,v in stable.items()},
        'min_new_within_abs_r': float(within.abs_correlation.min()),
        'min_old_match_abs_r': float(bridge.abs_r.min()), 'min_old_match_margin': float(bridge.bidirectional_gap.min()),
        'physical_roi_order': roi_names, 'python': platform.python_version(),
        'scipy': scipy.__version__, 'numpy': np.__version__, 'pandas': pd.__version__, 'numba': numba.__version__,
        'private_input_count': len(hashes),
    }
    write_json(RESULTS/'A3_Window_Run.json',item)
    write_json(PRIVATE/'A3_input_hashes.json',hashes)
    id_text='、'.join(k for k,v in item['old_state_correspondence'].items() if v) or '无'
    unstable = '、'.join(k for k,v in item['old_state_correspondence'].items() if not v)
    identity_note = f'跨窗口编号存在不确定性的状态有 {unstable}。' if unstable else ''
    report=f'''# 师姐 105 中间区间与 A3 输入核查

## 扫描和时钟

Excel 的 65 个唯一扫描 ID 与 105 的 25 名 STN 患者 ON/OFF 配对及 15 名 HC 一一对应。65 份 AAL78 ROI 文件的 SHA-256 同时匹配师姐 WEiDA 重跑的输入清单、冻结 A3 清单及 105 归档传输记录。78 列的脑区顺序逐一相同。每人两次刺激扫描沿用同一历史外折。

逐扫描从 105 作者 MATLAB 重跑保存的 WEiDA 状态标签重新找到第一次、最后一次跳转。去掉首段和尾段后，保留的首末帧与 Excel 两列在 65 次扫描逐项完全一致。它们是由该批 WEiDA 序列生成的驻留边界。没有单独的临床访视或采集质量判定。原始时轴每扫描 210 TR，TR 为 2.1 秒。3 次 ROI 导出已去掉原始首帧，CSV 第一行对应原始第 2 帧。Excel 为原始一基闭区间，反查 ROI 行时已校正此偏移。

| 计量 | 结果 |
| --- | ---: |
| 原 105 ROI 导出帧数 | {item['roi_export_frames']:,} |
| Excel 中间区间实际纳入帧数 | {item['total_annotated_frames']:,} |
| 每扫描纳入帧数（最少、中位、最多） | {item['min_annotated_frames']}、{item['median_annotated_frames']:.0f}、{item['max_annotated_frames']} |
| 区间内满足双邻点条件的 GFP 峰 | {item['total_peaks']:,} |
| 固定 FD 质量窗口保留帧数 | {item['total_qc_frames']:,} |
| 新窗按 G0/G1 的 S0 共同有效规则保留帧数 | {item['total_new_common_frames']:,} |
| Excel 与原冻结 S0 共同窗口交集帧数 | {item['total_old_common_intersection_frames']:,} |

## 拟合和编号

使用 105 原始 basic36/sm6 的 AAL78 时序。冻结 F1 原已完成 0.01–0.08 Hz 滤波，先在完整连续导出时序按原程序线性去趋势、去均值，再切 Excel 区间。在此区间重算各 ROI 时间标准化、帧内空间中心化、单位向量和 GFP。局部峰需要前后两个邻帧都在区间且峰值严格更高。

每轮用其他四折的峰值图训练，患者两扫描的总权重合计 1，HC 权重为 1。复用原 G1 程序、随机种子及每折 50 个初值，保留训练目标最大的收敛结果。五套各四张模板先用绝对空间相关作一一编号，再用历史第 0 折对齐名称和符号。每折又与自己的旧模板独立核验对应。沿用原最低相似度 {model.CONFIG['identification']['min_abs_cosine']} 与双向差距 {model.CONFIG['identification']['min_row_and_column_gap']}。本次五折两两匹配最低 |r| 为 {item['min_new_within_abs_r']:.4f}，与原同折模板最低 |r| 为 {item['min_old_match_abs_r']:.4f}。满足历史编号与新五折两两对应门槛的状态为 {id_text}。{identity_note}全矩阵与全部门槛结果见对应 CSV。

S1 按每扫描在 Excel 全窗内的平均 GFP 平方归一，切换惩罚为 0.04。所有患者和 HC 只用其留出折的四张模板。主标签覆盖 Excel 内全部有效帧，边界处的部分 A3 驻留按观测长度计。质量敏感性读取同一 105 原始 fMRIPrep 的 FD 和 DVARS 并核对源哈希及每个 FD 值。FD > 0.50 mm 同时去掉前 1、后 2 TR，在剩余原始连续片段分别解码，沿用全窗的归一尺度。

附存两种边缘口径。第一种在新窗口重训 G0 和 G1。对各组模板分别做原 S0 峰间插值、去掉其首尾不完整状态段，再取两种插值标签有效帧的交集。第二种将 Excel 与旧冻结的原 S0 共同窗口相交。两种掩膜在 {item['old_and_new_common_differ_scans']}/65 次扫描有差异。另用旧冻结的同折模板在同一 Excel 窗及同一 N0 输入再标记一次，供测量重新学习模板的影响。两种模板在全体纳入主帧的标签一致率为 {item['old_and_new_label_agreement_over_primary']:.2%}。

## 证据和复核

- 原始 ROI 来自 105 的 AAL1ctx、basic36、sm6 导出。输入锁、模板文件、MATLAB 标签、标注、FD 与每个原始状态文件的摘要存放在私有输入索引。
- `A3_Window_Exposure.csv` 给出三组计数。`A3_Training.csv` 给出每折峰数和收敛情况。`A3_Within_Fold_Matching.csv`、`A3_Historical_Matching.csv` 和 `A3_Historical_Matching_Matrices.csv` 给出跨折和跨窗对应。`A3_ROI_Order.csv` 记录原输入列序。
- 65 次原冻结 GFP、相关绝对值、原有效窗和逐帧 S1 标签均由读取的原始 ROI 与原模型再生，通过校验后运行新窗。每个质量删帧块与其独立解码结果逐帧一致。
'''
    (REPORTS/'Input_Window_Audit.md').write_text(report,encoding='utf-8')


def _archives(meta):
    for key in meta.scan:
        with np.load(PRIVATE / f'frames/{key}.npz',allow_pickle=False) as archive:
            yield archive


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--audit-only',action='store_true')
    args=parser.parse_args()
    for folder in (PRIVATE,RUNTIME,RESULTS,REPORTS):
        folder.mkdir(parents=True,exist_ok=True)
    scans,folds,meta,quality,old_maps,bank_order,roi_names,hashes = audited_sources()
    prepared,bolds,old_windows = prepare_inputs(scans,meta,old_maps,bank_order)
    meta.to_csv(PRIVATE/'scans_input.csv',index=False)
    print('105 ROI and MATLAB workbook matches',len(meta),'input/kept/peaks',int(meta.roi_rows.sum()),int(meta.annotated_frames.sum()),int(meta.gfp_peaks.sum()),flush=True)
    if args.audit_only:
        return
    with threadpool_limits(limits=1):
        aligned,raw,g0,order,fit_rows,within,bridge,matrices=train_folds(prepared,meta,folds,old_maps)
        fit_rows.to_csv(RESULTS/'A3_Training.csv',index=False)
        within.to_csv(RESULTS/'A3_Within_Fold_Matching.csv',index=False)
        matrices.to_csv(RESULTS/'A3_Historical_Matching_Matrices.csv',index=False)
        bridge.to_csv(RESULTS/'A3_Historical_Matching.csv',index=False)
        pd.DataFrame({'position_one_based':np.arange(1,79),'roi':roi_names}).to_csv(RESULTS/'A3_ROI_Order.csv',index=False)
        export_public_banks(aligned,order,roi_names)
        np.savez_compressed(PRIVATE/'templates.npz',aligned=aligned,raw=raw,g0=g0,aligned_to_raw_zero_based=order,historical_aligned=old_maps,roi_names=np.asarray(roi_names))
        meta=decode(meta,prepared,bolds,old_windows,quality,aligned,raw,g0,old_maps)
    summarize(meta,fit_rows,bridge,within,hashes,roi_names)
    tmp=PRIVATE/'scans.ready.csv'
    meta.to_csv(tmp,index=False)
    tmp.replace(PRIVATE/'scans.csv')
    print('Five training folds and 65 held-out scans ready; all data tests passed.',flush=True)


if __name__=='__main__':
    main()
