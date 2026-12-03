"""Repeat the clinical families on 105 labels from the annotated acquisition window."""

import argparse
from itertools import product
import json
from pathlib import Path

from window_behavior_inputs import (
    BASE, ENDPOINTS, HASHES, OFF_MODULE, PRIVATE, RESULTS, RUN, STATES,
    clinical_inputs, joined_window, module_from_file, read_csv, read_window_metrics,
    require, save, save_json, tracked,
)
import numpy as np
import pandas as pd
from behavior_stats import association, descriptive_clinical, main_comparisons
import coverage_stats
import transition_stats
import m4_clinical

OFF = module_from_file("r6_off_symptoms", OFF_MODULE / "scripts/run_behavior_offhc.py")
BRAIN2 = module_from_file("r6_duration_profile", BASE / "round2/scripts/brain.py")
CFG4 = json.loads(tracked(BASE / "round4/transition/configs/protocol.json").read_text(encoding="utf-8"))
CFG5 = json.loads(tracked(BASE / "round5/configs/protocol.json").read_text(encoding="utf-8"))
SAMPLES = ("main", "date_verified", "fd_s1")
OLD = {
    "duration": BASE / "results/Duration_Motor_Associations.csv",
    "duration_sensitivity": BASE / "results/Association_Sensitivities.csv",
    "coverage_rate": BASE / "round3/results/Coverage_Clinical_Rate_Associations.csv",
    "coverage_absolute": BASE / "round3/results/Coverage_Clinical_Absolute_Associations.csv",
    "transition_absolute": BASE / "round4/transition/results/Transition_Clinical_Associations.csv",
    "transition_rate": BASE / "private/transition_clinical_rates/Transition_Clinical_Rate_Associations.csv",
    "joint": BASE / "round5/results/M4_Joint_Response_Analysis.csv",
    "adjusted": BASE / "round5/results/M4_Baseline_Adjusted_Models.csv",
}
OFF_OLD = dict(main="Associations", date_verified="Date_Verified", fd_s1="Quality")


def registry():
    rows = []
    for sample in SAMPLES:
        specs = [("duration_absolute",20), ("off_duration_symptom",20), ("coverage_rate",20),
                 ("coverage_absolute_same_rate_cases",20), ("transition_absolute",80),
                 ("transition_rate",80), ("three_paths_joint",1), ("baseline_adjusted",7)]
        for family, count in specs:
            original = sample == "main" or family in {"duration_absolute", "off_duration_symptom"}
            rows.append(dict(sample=sample, family=family, slots=count, alpha=.05,
                             relationship_to_prior="previously_specified" if original else "additional_sensitivity"))
    rows.extend([dict(sample="main", family="clinical_paired", slots=5, alpha=.05,
                      relationship_to_prior="previously_specified"),
                 dict(sample="main", family="duration_paired", slots=4, alpha=.05,
                      relationship_to_prior="previously_specified")])
    data = pd.DataFrame(rows)
    save(data, RESULTS / "Behavior_Family_Registry.csv")
    return data


def add_history(new, previous, keys, fields):
    latest = new.copy()
    if previous is None:
        for field in fields:
            latest["previous_"+field] = np.nan
        return latest
    if isinstance(previous, Path):
        previous = read_csv(previous)
    old = previous[keys+fields].rename(columns={f:"previous_"+f for f in fields})
    latest["_row_order"] = np.arange(len(latest))
    joined = latest.merge(old, on=keys, how="outer", validate="one_to_one", indicator=True)
    require(joined.pop("_merge").eq("both").all(), f"Historical test registry mismatch for {keys}")
    return joined.sort_values("_row_order", ignore_index=True).drop(columns="_row_order")


def features_with_history(frame, family, sample):
    tbl = main_comparisons(frame, family)
    name = "Clinical" if family == "clinical" else "Duration"
    previous = BASE / "results" / (name + "_Paired_Results.csv") if sample == "main" else None
    return add_history(tbl, previous, ["endpoint"], ["mean_change","raw_p","fdr_q"]).assign(sample=sample)


def state_associations(main, quality):
    duration_all, coverage_all, off_all = [], [], []
    subsets = {"main": main, "date_verified":main.loc[main.date_verified], "fd_s1":quality}
    off_subsets = {**subsets, "date_verified":main.loc[main.date_verified_off]}
    for sample in SAMPLES:
        pairs = subsets[sample].copy()
        old = (read_csv(OLD["duration"]) if sample == "main" else
               read_csv(OLD["duration_sensitivity"]).query("sample == @old_sample",
                    local_dict={"old_sample":"fd_censor_s1" if sample == "fd_s1" else "date_verified"}))
        duration = add_history(association(pairs, sample), old, ["state","behavior"], ["rho","raw_p","fdr_q"])
        duration_all.append(duration)
        rate, secondary, _ = coverage_stats.associate(pairs)
        for data, family in ((rate,"coverage_rate"),(secondary,"coverage_absolute")):
            comparison = OLD[family] if sample == "main" else None
            result = add_history(data, comparison, ["state","clinical_endpoint"], ["rho","raw_p","fdr_q"])
            coverage_all.append(result.assign(sample=sample))
        off = off_subsets[sample]
        rows = []
        for i, state in enumerate(STATES, start=1):
            for endpoint in ENDPOINTS:
                rows.append(dict(duration=f"duration_{i}", state=state, score="motor_total" if endpoint=="total" else endpoint,
                                 n_eligible=len(off), sample=sample,
                                 **OFF.behavior_test(off[f"duration_{i}_off"], off[f"{endpoint}_off"])))
        corrected = OFF.fdr(pd.DataFrame(rows), 20).assign(bh_family_size=20)
        previous = OFF_MODULE / "results" / f"OFF_Behavior_{OFF_OLD[sample]}.csv"
        off_all.append(add_history(corrected, previous, ["duration","score"], ["rho","raw_p","fdr_q"]))
    return pd.concat(duration_all), pd.concat(coverage_all), pd.concat(off_all)


def transition_associations(pairs, matrices, sample):
    local = matrices.loc[matrices.participant_id.isin(pairs.patient_id)]
    scores = pairs.copy()
    frames = []
    for kind in ("absolute","rate"):
        if kind == "rate":
            for name in ENDPOINTS:
                scores[f"{name}_improvement"] = scores[f"{name}_improvement_rate"]
        table = transition_stats.clinical_associations(local, scores, CFG4)
        table["score_improvement_definition"] = "OFF-ON" if kind == "absolute" else "(OFF-ON)/OFF for OFF>0"
        if kind == "rate":
            table["n_off_score_zero"] = table.clinical_endpoint.map(
                {name:int(pairs[f"{name}_off"].eq(0).sum()) for name in ENDPOINTS})
        compare = OLD["transition_"+kind] if sample == "main" else None
        frames.append(add_history(table, compare, list(m4_clinical.EDGE_KEYS), ["rho","raw_p","fdr_q"])
                      .assign(sample=sample, scale=kind))
    return pd.concat(frames, ignore_index=True)


def response_models(pairs, matrices, sample):
    paired = pairs.set_index("patient_id", verify_integrity=True).sort_index()
    edges = matrices.loc[matrices.participant_id.isin(paired.index)]
    changes = {}
    for name, (source, target) in m4_clinical.PATHS.items():
        part = edges.loc[edges.from_state.eq(source) & edges.to_state.eq(target)]
        mat = part.pivot(index="participant_id", columns="condition", values="p_weida")
        require(set(mat.index)==set(paired.index), "M4 pathway participants mismatch")
        changes[name] = mat.ON-mat.OFF
    change = pd.DataFrame(changes).reindex(paired.index)
    use = np.isfinite(change).all(axis=1) & np.isfinite(paired[["total_off","total_on"]]).all(axis=1)
    if use.sum() <= 5:
        joint = pd.DataFrame([dict(model="total_improvement_on_three_M4_path_changes", n_pairs=int(use.sum()),
                                   family_size=1, r_squared=np.nan, raw_p=np.nan, fdr_q=np.nan, holm_p=np.nan,
                                   reason="insufficient_complete_pairs_for_three_predictors")])
        old = read_csv(OLD["adjusted"])
        baseline = old[["model","term","hypothesis","family_size"]].copy()
        baseline = baseline.assign(n_pairs=int(use.sum()), estimate=np.nan, raw_p=np.nan, fdr_q=np.nan,
                                   holm_p=np.nan, reason="insufficient_complete_pairs_for_baseline_and_three_predictors")
        diag = pd.DataFrame()
    else:
        x, y = change.loc[use], paired.loc[use]
        joint, diag = m4_clinical._joint_response(x, y.total_improvement, CFG5)
        baseline = m4_clinical._baseline_coefficients(x, y, CFG5)
    joint = add_history(joint, OLD["joint"] if sample=="main" else None, ["model"], ["r_squared","raw_p","fdr_q"])
    baseline = add_history(baseline, OLD["adjusted"] if sample=="main" else None, ["model","term"],
                           ["estimate","raw_p","fdr_q"])
    return joint.assign(sample=sample), baseline.assign(sample=sample), diag.assign(sample=sample)


def summarize(reg, data):
    rows = []
    for row in reg.itertuples(index=False):
        f = data[row.family]
        f = f.loc[f["sample"].eq(row.sample)]
        require(len(f)==row.slots, f"Lost registered slots {row.family} {row.sample}")
        rows.append(dict(sample=row.sample, family=row.family, slots=len(f), estimable=int(f.raw_p.notna().sum()),
                         passed_bh=int(f.fdr_q.lt(.05).sum()), min_raw_p=f.raw_p.min(), min_fdr_q=f.fdr_q.min(),
                         previous_passed_bh=(int(f.previous_fdr_q.lt(.05).sum()) if f.previous_fdr_q.notna().any()
                                             else np.nan), previous_min_fdr_q=f.previous_fdr_q.min(),
                         relationship_to_prior=row.relationship_to_prior))
    return pd.DataFrame(rows)


def plots(main, clinical, duration, coverage, matrices, transitions):
    import behavior_report as plotting
    import matplotlib.pyplot as plt
    import seaborn as sns
    dest = RUN / "figures"
    dest.mkdir(parents=True, exist_ok=True)
    out_private = PRIVATE / "figures"
    out_private.mkdir(parents=True, exist_ok=True)

    def save_figure(fig, name, private):
        fig.savefig((out_private if private else dest) / ("Behavior_"+name), facecolor="white", dpi=135)
        plt.close(fig)

    plotting.save = save_figure
    for private in (False, True):
        plotting.plot_clinical(main, clinical, private)
        plotting.plot_association(main, duration.query("sample=='main'"), private)
    fig, axes = plt.subplots(1, 2, figsize=(13.5, 4.6), layout="constrained")
    for ax,(method,title) in zip(axes, [("rate","Motor improvement fraction"),
                                        ("absolute_same_cases","Motor improvement in points, matched cases")], strict=True):
        data=coverage.loc[coverage["sample"].eq("main") & coverage.analysis.eq(method)]
        mat=data.pivot(index="state",columns="clinical_endpoint",values="rho").reindex(index=STATES,columns=ENDPOINTS)
        sns.heatmap(mat,annot=True,fmt=".2f",center=0,vmin=-1,vmax=1,cmap="vlag",
                    cbar=ax is axes[-1],ax=ax,xticklabels=["Total","Rigidity","Bradykinesia","Tremor","Gait/balance"],
                    cbar_kws={"label":"Spearman rho"})
        ax.set_title(title)
        ax.set(xlabel="",ylabel="Coverage ON − OFF")
        ax.tick_params(axis="x",rotation=30)
    fig.savefig(dest / "Behavior_Coverage_Correlations.png",dpi=150)
    plt.close(fig)

    findings=transitions.loc[transitions["sample"].eq("main") & transitions.fdr_q.lt(.05)]
    for finding in findings.itertuples():
        subset=transitions.loc[transitions.from_state.eq(finding.from_state) & transitions.to_state.eq(finding.to_state)
                               & transitions.clinical_endpoint.eq(finding.clinical_endpoint) & transitions.scale.eq(finding.scale)]
        col=f"{finding.clinical_endpoint}_improvement" + ("_rate" if finding.scale=="rate" else "")
        for private in (False,True):
            fig,axes=plt.subplots(1,3,figsize=(12.3,4.3),layout="constrained",sharey=True)
            for ax,sample in zip(axes,SAMPLES,strict=True):
                mode="fd_s1" if sample=="fd_s1" else "main"
                mat=matrices.loc[matrices.window.eq(mode) & matrices.from_state.eq(finding.from_state)
                                 & matrices.to_state.eq(finding.to_state) & matrices.condition.isin(["OFF","ON"])]
                wide=mat.pivot(index="participant_id",columns="condition",values="p_weida")
                pat=(main.loc[main.date_verified] if sample=="date_verified" else main).set_index("patient_id")
                points=pd.concat([100*(wide.ON-wide.OFF).rename("x"),pat[col].rename("y")],axis=1,join="inner").dropna()
                effect=subset.loc[subset["sample"].eq(sample)].iloc[0]
                require(len(points)==effect.n_pairs,"Displayed clinical case set differs from tested case set")
                if private:
                    draw=points
                else:
                    order=points.sort_values(["x","y"])
                    bins=np.array_split(np.arange(len(order)),max(1,len(order)//5))
                    require(all(len(ids)>=5 for ids in bins),"Aggregate display requires at least five per marker")
                    draw=pd.DataFrame([order.iloc[ids].mean() for ids in bins])
                ax.scatter(draw.x,draw.y,s=32,color="#176f70",alpha=.8)
                ax.axvline(0,color="#afbabf",lw=.7)
                ax.axhline(0,color="#afbabf",lw=.7)
                ax.set_title(f"{ {'main':'Primary','date_verified':'Date-verified','fd_s1':'FD-censored'}[sample] } · n={int(effect.n_pairs)}\n"
                             f"ρ={effect.rho:.3f}   BH80 q={effect.fdr_q:.4g}")
                ax.set_xlabel(f"{finding.from_state} → {finding.to_state}, ON − OFF (pp)")
                plotting.style(ax)
            fig.suptitle(("Each point is one patient" if private else "Markers are group means of at least five patients")+
                         " · inferential statistics use individual patients", fontsize=12, color=plotting.NAVY)
            axes[0].set_ylabel(plotting.NAMES[finding.clinical_endpoint]+(" improvement fraction" if finding.scale=="rate" else " score improvement"))
            suffix="_Individual" if private else ""
            save_figure(fig,f"{finding.from_state}_{finding.to_state}_{finding.clinical_endpoint}_{finding.scale}{suffix}.png",private)


def compare_dynamics(metrics, matrices):
    checks = {}
    path = RUN / "private/dynamics"
    for mode in ("main","fd_s1"):
        saved = path / f"{mode}_Matrices.csv"
        if not saved.exists():
            continue
        independent = pd.read_csv(saved, float_precision="round_trip")
        keys = ["participant_id","scan_id","condition","fold","from_state","to_state"]
        joined = matrices.loc[matrices.window.eq(mode)].merge(independent[keys+["count","p_weida"]], on=keys,
                 how="outer", validate="one_to_one",indicator=True,suffixes=("","_other"))
        require(joined.pop("_merge").eq("both").all(), "Independently generated transition keys differ")
        np.testing.assert_array_equal(joined["count"], joined.count_other)
        np.testing.assert_allclose(joined.p_weida, joined.p_weida_other, atol=1e-12, rtol=0, equal_nan=True)
        checks[mode]=len(joined)
    return checks


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--clinical-only", action="store_true")
    args = parser.parse_args()
    reg = registry()
    pairs, full, facts = clinical_inputs()
    clinical = features_with_history(pairs, "clinical", "main")
    save(clinical, RESULTS / "Behavior_Clinical_Paired.csv")
    save(descriptive_clinical(full), RESULTS / "Behavior_Clinical_Only_27.csv")
    save_json(facts, RESULTS / "Behavior_Source_Audit.json")
    if args.clinical_only:
        print("Original clinical sources verified and five tests completed.", flush=True)
        return
    metrics, matrices = read_window_metrics()
    original, quality = (joined_window(pairs, metrics, m) for m in ("main","fd_s1"))
    save(original, PRIVATE / "primary_pairs.csv")
    save(quality, PRIVATE / "fd_pairs.csv")
    dur_pair = pd.concat([features_with_history(original,"duration","main"),features_with_history(quality,"duration","fd_s1")])
    r2 = BRAIN2.brain(original, dur_pair.query("sample=='main'"),
                     metrics.query("window=='main' and condition=='HC'").duration_4,
                     tolerance=1e-12,draws=9999,seed=20261127)
    for name, table in zip(("M2_M4_Patterns","M2_M4_Marginals","M4_HC_Reference"),r2[:3],strict=True):
        save(table, RESULTS / ("Behavior_"+name+".csv"))
    dur, cov, off = state_associations(original, quality)
    save(dur_pair, RESULTS / "Behavior_Duration_Paired.csv")
    save(dur, RESULTS / "Behavior_Duration_Motor.csv")
    save(cov, RESULTS / "Behavior_Coverage_Motor.csv")
    save(off, RESULTS / "Behavior_OFF_Symptom_Duration.csv")
    save(coverage_stats.clinical_eligibility(original),RESULTS / "Behavior_Rate_Eligibility.csv")
    save(coverage_stats.coverage_summary(original),RESULTS / "Behavior_Coverage_Change.csv")
    transitions, joints, adjusted, diagnostics = [], [], [], []
    for sample, frame in (("main",original),("date_verified",original.loc[original.date_verified]),("fd_s1",quality)):
        print(f"Recounted {sample} scores and durations; computing complete BH80 families.", flush=True)
        edge = matrices.loc[matrices.window.eq("fd_s1" if sample=="fd_s1" else "main")]
        transitions.append(transition_associations(frame, edge, sample))
        joint, baseline, diag = response_models(frame, edge, sample)
        joints.append(joint)
        adjusted.append(baseline)
        diagnostics.append(diag)
    transition = pd.concat(transitions, ignore_index=True)
    joint, adj = pd.concat(joints), pd.concat(adjusted)
    save(transition, RESULTS / "Behavior_Transition_Motor.csv")
    save(joint, RESULTS / "Behavior_M4_Joint_Response.csv")
    save(adj, RESULTS / "Behavior_M4_Baseline_Adjusted.csv")
    save(pd.concat(diagnostics), RESULTS / "Behavior_M4_Model_Diagnostics.csv")
    results = {"clinical_paired":clinical,"duration_paired":dur_pair, "duration_absolute":dur,
               "off_duration_symptom":off, "coverage_rate":cov.loc[cov.analysis.eq("rate")],
               "coverage_absolute_same_rate_cases":cov.loc[cov.analysis.eq("absolute_same_cases")],
               "transition_absolute":transition.loc[transition.scale.eq("absolute")],
               "transition_rate":transition.loc[transition.scale.eq("rate")],
               "three_paths_joint":joint, "baseline_adjusted":adj.loc[adj.hypothesis]}
    summary = summarize(reg,results)
    save(summary, RESULTS / "Behavior_Family_Summary.csv")
    plots(original, clinical, dur, cov, matrices, transition)
    from window_behavior_report import write_report
    write_report(facts,summary,clinical,dur,cov,off,transition,joint,adj)
    checks = compare_dynamics(metrics, matrices)
    save_json(dict(n_clinical=25,n_hc=15, registry_rows=len(reg), mc_draws=10000,bootstrap_draws=9999,
                   independent_transition_cells=checks, empirical_main_edges=int(matrices.window.eq("main").sum()),
                   date_samples=[facts["on_off_date_verified"],facts["off_only_date_verified"]],
                   seed_round1=20261127,seed_round2=20261127,seed_round4=20261125,seed_round5=20261127,
                   historical_reference_only=not facts["confirmed_same_visit_both"]),
              RESULTS / "Behavior_Verification.json")
    for path in list(HASHES):
        tracked(path)
    save_json({str(k):v for k,v in HASHES.items()}, PRIVATE / "input_hashes.json")
    print(summary.loc[summary["sample"].eq("main"),["family","slots","passed_bh","min_fdr_q"]].to_string(index=False))


if __name__ == "__main__":
    main()
