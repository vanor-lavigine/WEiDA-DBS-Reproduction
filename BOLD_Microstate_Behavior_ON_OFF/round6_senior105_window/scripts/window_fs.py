"""Recompute the frozen FS measurement and its original test families on the 105 intervals."""
from hashlib import sha256
import json
import os
from pathlib import Path
import sys

sys.dont_write_bytecode = True
ROOT = Path(__file__).resolve().parents[1]
WORKSPACE = ROOT.parents[2]
PAIRED = WORKSPACE / "WEiDA-FS-ON-OFF/BOLD_Microstate_FS_ON_OFF"
INDEPENDENT = WORKSPACE / "WEiDA-FS-OFF-HC/BOLD_Microstate_FS_OFF_HC"
PRIVATE = ROOT / "private/fs"
RESULTS = ROOT / "results"
FIGURES = ROOT / "figures"
os.environ["MPLCONFIGDIR"] = str(PRIVATE / "mpl")
sys.path.insert(0, str(PAIRED / "scripts"))
from fs_measurement import dispersion, measure_scan, partition
from fs_protocol import MEASUREMENT, PRIMARY, QUALITY, STATES, canonical_hash
from fs_stats import analyze, pairs_from_scans
sys.path.insert(0, str(INDEPENDENT / "scripts"))
from fs_statistics import compare as compare_independent

import numpy as np
import pandas as pd
from scipy.stats import false_discovery_control

NAMES = {PRIMARY: "senior105_middle", QUALITY: "senior105_middle_fd"}
LABEL_COLUMNS = {PRIMARY: "labels", QUALITY: "labels_qc"}


def write(frame, dest):
    tmp = dest.with_suffix(".pending")
    frame.to_csv(tmp, index=False, na_rep="NA", float_format="%.15g")
    tmp.replace(dest)


def measurement_definition(maps):
    definition = {k: v for k, v in MEASUREMENT.items() if k not in
                  ("fold_templates_lf_sha256", "reference_templates_lf_sha256", "windows", "schema")}
    definition.update(schema="A3-refitted-senior105-middle-FS-v1",
                      fold_templates_sha256=sha256(np.ascontiguousarray(maps, dtype="<f8").tobytes()).hexdigest(),
                      windows={"primary": "all valid frames of the scan-specific 1-based inclusive 105 middle interval",
                               "quality": "primary intersect original-clock FD>0.50 exclusion from -1 to +2 TR"})
    return definition


def measure():
    scans = pd.read_csv(ROOT / "private/scans.csv")
    assert scans.scan.is_unique and scans.groupby("condition").size().to_dict() == {"HC": 15, "OFF": 25, "ON": 25}
    assert scans.groupby("subject").fold.nunique().eq(1).all()
    with np.load(ROOT / "private/templates.npz", allow_pickle=False) as f:
        maps = f["aligned"]
        actual_roi = f["roi_names"].astype(str)
    assert maps.shape == (5, 4, 78)
    header = pd.read_csv(ROOT.parents[1] / "V4_Microstate_Statistical_Significance/results/Fold_Templates.csv", nrows=0)
    roi = np.array([c for c in header if c not in ("fold", "state", "original_state", "stable")])
    assert len(roi) == 78
    np.testing.assert_array_equal(roi, actual_roi)
    record, definitions, scans_out = measurement_definition(maps), [], []
    fingerprint = canonical_hash(record)
    all_parts = {}
    for fold, four in enumerate(maps):
        parts = [partition(s, weights) for s, weights in zip(STATES, four)]
        all_parts[fold] = parts
        for s, pos, weights in zip(STATES, parts, four):
            neg = partition(s, -weights)
            for a, b in ((pos.within, neg.within), (pos.between, neg.between)):
                np.testing.assert_array_equal(np.stack(a), np.stack(b))
            definitions.append(dict(fold=fold, state=s, positive_n=len(pos.positive), negative_n=len(pos.negative),
                                    exact_zero_n=len(pos.zero), within_edges=len(pos.within[0]),
                                    between_edges=len(pos.between[0]), positive_roi="|".join(roi[pos.positive]),
                                    negative_roi="|".join(roi[pos.negative]), zero_roi="|".join(roi[pos.zero])))
    max_error = 0.
    for row in scans.itertuples():
        parts = all_parts[row.fold]
        with np.load(ROOT / "private/frames" / (row.scan + ".npz"), allow_pickle=False) as a:
            data, corr = a["bold"], a["corr"]
            for window, field in LABEL_COLUMNS.items():
                labels = a[field]
                assert set(np.unique(labels)) <= {-1, 1, 2, 3, 4}
                mask = labels > 0
                measures = measure_scan(data, mask, parts)
                dist, counts = dispersion(labels-1, corr, np.arange(4))
                # Independent implementation: unique unordered edges pooled before averaging.
                if mask.sum() >= 3:
                    matrix = np.corrcoef(data[mask], rowvar=False)
                for k, (part, rec) in enumerate(zip(parts, measures)):
                    if not rec["fs_reason"]:
                        same = []
                        for block in (part.positive, part.negative):
                            sub = matrix[np.ix_(block, block)]
                            same.extend(sub[np.triu_indices(len(sub), 1)])
                        cross = matrix[np.ix_(part.positive, part.negative)].ravel()
                        manual = np.arctanh(same).mean() - np.arctanh(cross).mean()
                        max_error = max(max_error, abs(manual-rec["fs"]))
                    scans_out.append(dict(**rec, window=window, patient_id=row.subject, scan=row.scan,
                                          fold=row.fold, condition=row.condition, dispersion=dist[k],
                                          dispersion_reason="" if np.isfinite(dist[k]) else "no_valid_state_score",
                                          state_frames=counts[k]))
    assert max_error < 1e-11
    return pd.DataFrame(scans_out), pd.DataFrame(definitions), record, fingerprint, max_error


def join_families(paired, independent, fingerprint):
    cols = ["contrast","state","window","n","test","effect","ci95_low","ci95_high","raw_p"]
    joint = pd.concat((paired[cols], independent[cols]), ignore_index=True)
    for window, group in joint.groupby("window"):
        assert len(group) == 8 and not group.duplicated(["contrast","state"]).any()
        valid = group.raw_p.notna()
        q = false_discovery_control(group.raw_p.fillna(1.).to_numpy())
        joint.loc[group.index, "bh8_q"] = np.where(valid, q, np.nan)
    joint["measurement_protocol_hash"] = fingerprint
    joint["family_size"] = 8
    return joint


def plot_fs(pairs, paired, joint, links):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    main = pairs.loc[pairs.window.eq(PRIMARY)]
    fig, axes = plt.subplots(3, 4, figsize=(12, 9.4), constrained_layout=True)
    for k, state in enumerate(STATES):
        data = main.loc[main.state.eq(state)]
        a, b, c = axes[:, k]
        for r in data.itertuples():
            a.plot([0,1], [r.fs_off, r.fs_on], color="#829bac", alpha=.46, linewidth=.8)
        a.plot([0,1], [data.fs_off.mean(),data.fs_on.mean()], color="#146157", marker="o", lw=2.3)
        a.set(xticks=[0,1],xticklabels=["OFF","ON"],xlim=(-.22,1.22),title=state)
        r = paired.loc[paired.state.eq(state) & paired.window.eq(PRIMARY)].iloc[0]
        for j, part in enumerate(["within","between","fs"]):
            mean, lo, hi = ((r.effect,r.ci95_low,r.ci95_high) if part == "fs" else
                            (r[f"delta_{part}_mean"],r[f"delta_{part}_ci95_low"],r[f"delta_{part}_ci95_high"]))
            b.plot([j,j],[lo,hi],color="#376481", lw=2)
            b.scatter([j],[mean],color="#376481",s=28)
        b.axhline(0,color="#888",lw=.7)
        b.set(xticks=range(3),xticklabels=["Within","Between","FS"],xlim=(-.4,2.4))
        c.scatter(data.delta_fs,data.delta_dispersion,s=22,alpha=.78,color="#167569")
        c.axvline(0,color="#999",lw=.65)
        c.axhline(0,color="#999",lw=.65)
        l = links.loc[links.state.eq(state) & links.window.eq(PRIMARY)].iloc[0]
        c.set(xlabel="Change in FS (ON minus OFF)", title=f"rho={l.rho:.2f}, q={l.bh_fdr_q:.3f}, n={l.n}")
        for ax in (a,b,c):
            ax.spines[["right","top"]].set_visible(False)
    axes[0,0].set_ylabel("Functional segregation (Fisher z)")
    axes[1,0].set_ylabel("ON minus OFF (mean, 95% CI)")
    axes[2,0].set_ylabel("Change in spatial dispersion")
    fig.savefig(FIGURES/"FS_Paired_Components_Associations.png",dpi=175)
    plt.close(fig)
    from matplotlib.lines import Line2D
    fig, axs = plt.subplots(1,2,figsize=(9,3.9), constrained_layout=True,sharey=True)
    for ax, contrast in zip(axs,["OFF-HC","ON-OFF"]):
        for j,(window, color) in enumerate(((PRIMARY,"#216178"),(QUALITY,"#a8531c"))):
            frame=joint.loc[joint.window.eq(window)&joint.contrast.eq(contrast)].set_index("state").loc[list(STATES)]
            for k, (_,row) in enumerate(frame.iterrows()):
                y = 3-k + (.12 if j==0 else -.12)
                ax.plot([row.ci95_low,row.ci95_high],[y,y],lw=1.6,color=color)
                ax.scatter(row.effect,y,c=color,s=30,marker="D" if row.bh8_q<.05 else "o")
        ax.axvline(0,color="#888",lw=.8)
        ax.spines[["right","top"]].set_visible(False)
        ax.set(yticks=range(4),yticklabels=list(STATES)[::-1],title=contrast,xlabel="Difference in FS (95% CI)")
    axs[0].legend(handles=[Line2D([],[],color=c,label=t) for t,c in (("Excel window","#216178"),("FD censored","#a8531c"))], fontsize=9, loc="upper right")
    fig.savefig(FIGURES/"FS_Both_Contrasts.png",dpi=175)
    plt.close(fig)
    fig, ax = plt.subplots(figsize=(7.0,3.7),constrained_layout=True)
    rng = np.random.default_rng(20261201)
    for ix,state in enumerate(STATES):
        v = main.loc[main.state.eq(state),"delta_fs"].dropna().to_numpy()
        ax.scatter(ix+rng.uniform(-.12,.12,len(v)),v,color="#387786",s=17,alpha=.64)
        r = paired.loc[paired.state.eq(state) & paired.window.eq(PRIMARY)].iloc[0]
        ax.plot([ix+.18,ix+.18],[r.ci95_low,r.ci95_high],color="#994410",lw=2)
        ax.scatter(ix+.18,r.effect,color="#994410",marker="D",s=32)
    ax.axhline(0,color="#77838b",lw=.8)
    ax.set(xticks=range(4),xticklabels=STATES,ylabel="Per-patient change in FS (ON minus OFF)",
           title="Paired changes and group mean with 95% bootstrap interval")
    ax.spines[["top","right"]].set_visible(False)
    fig.savefig(FIGURES/"FS_Paired_Differences.png",dpi=175)
    plt.close(fig)


def main():
    for p in (PRIVATE, RESULTS, FIGURES, ROOT/"configs"):
        p.mkdir(exist_ok=True,parents=True)
    raw, definitions, record, fingerprint, error = measure()
    write(raw, PRIVATE/"Scan_Values.csv")
    pairs = pairs_from_scans(raw.loc[raw.condition.isin(["ON","OFF"])])
    write(pairs, PRIVATE/"Paired_Values.csv")
    main_fs, links, qc_fs = analyze(pairs)
    paired = pd.concat((main_fs, qc_fs),ignore_index=True)
    off = raw.loc[raw.condition.ne("ON")].assign(key=lambda x:x.patient_id, reason=lambda x:x.fs_reason,
                                                status=lambda x:np.where(x.fs.notna(),"ok","not_estimable"))
    cfg = json.loads((INDEPENDENT/"configs/protocol.json").read_text(encoding="utf-8-sig"))
    ind = compare_independent(off,cfg,fingerprint)
    joint = join_families(paired,ind,fingerprint)
    # Original comparison group uses both old reports, without updating their historical files.
    old_rows = []
    for base, files in ((PAIRED,("ON_OFF_FS_Comparisons.csv","ON_OFF_Quality_Sensitivity.csv")),
                        (INDEPENDENT,("OFF_HC_FS_Comparisons.csv","OFF_HC_Quality_Sensitivity.csv"))):
        old_rows.append(pd.concat([pd.read_csv(base/"results"/f) for f in files],ignore_index=True))
    old = join_families(*old_rows, fingerprint="original_definition")
    compare = joint.merge(old[["contrast","state","window","effect","raw_p","bh8_q"]],on=["contrast","state","window"],
                          suffixes=("","_old_recalculated_bh8"),validate="one_to_one")
    plot_fs(pairs,paired,joint,links)
    for tab, filename in ((joint,"FS_Joint_BH8"),(paired,"FS_ON_OFF"),(ind,"FS_OFF_HC"),(links,"FS_Dispersion_BH4"),(compare,"FS_Window_Comparison")):
        tab=tab.copy()
        tab["measurement_protocol_hash"] = fingerprint
        tab["window"]=tab.window.replace(NAMES)
        if "joint_fdr_status" in tab:
            tab["joint_fdr_status"]="completed"
            tab=tab.drop(columns=["joint_bh_fdr_p"],errors="ignore").merge(joint.assign(window=joint.window.replace(NAMES))[["contrast","window","state","bh8_q"]],on=["contrast","window","state"],validate="one_to_one")
        if "dispersion_source" in tab:
            tab["dispersion_source"]="correlation_with_matching_new_window_assigned_template"
        write(tab,RESULTS/(filename+".csv"))
    write(definitions,RESULTS/"FS_Module_Definitions.csv")
    (ROOT/"configs/FS_Measurement.json").write_text(json.dumps(record,ensure_ascii=False,indent=2)+"\n",encoding="utf-8")
    manifest=dict(scan_count=raw.scan.nunique(),measurements=len(raw),eligible=int(raw.fs.notna().sum()),
                  paired_windows_and_states=len(pairs),template_sign_flip_invariant_partitions=len(definitions),
                  independent_pooled_edge_max_error=error,measurement_protocol_hash=fingerprint,
                  windows=NAMES,behavioural_data_used=False)
    (RESULTS/"FS_Verification.json").write_text(json.dumps(manifest,ensure_ascii=False,indent=2)+"\n",encoding="utf-8")
    print(f"FS verified: {len(raw)} measurements, {len(joint)} tests, {len(links)} associations; max error {error:.3g}")


if __name__ == "__main__":
    main()

