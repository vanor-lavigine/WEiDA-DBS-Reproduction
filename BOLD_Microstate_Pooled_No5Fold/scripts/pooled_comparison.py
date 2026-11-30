"""Compare public aggregate tables from the frozen and pooled experiments."""

import argparse
from dataclasses import dataclass
from hashlib import sha256
import json
from pathlib import Path
import re

import numpy as np
import pandas as pd

from pooled_compare_network import FROZEN_NETWORK_FILES, V7, analyze_networks


HERE = Path(__file__).resolve().parents[1]
ON_OFF = "BOLD_Microstate_Behavior_ON_OFF"
OFF_HC = "BOLD_Microstate_Behavior_OFF_HC"
V4 = "V4_Microstate_Statistical_Significance"
FROZEN_OFF_HC_COMMIT = "97e471a3fea058d469c60a023d8f028d3ad82b6d"
KEY_STATE = re.compile(r"(?<![A-Za-z0-9])M([1-4])(?![0-9])")
KEY_PATH = re.compile(r"P([1-4])([1-4])")
FIXED_CLINICAL_ENDPOINTS = ("total", "rigidity", "bradykinesia", "tremor", "gait_balance")


@dataclass(frozen=True)
class Estimate:
    effect: str
    means: tuple = ()
    ci: tuple = ("ci95_low", "ci95_high")
    p: str = "raw_p"
    q: str = "fdr_q"
    holm: str = "holm_p"
    standardized: str = ""
    standardized_type: str = ""
    family_size: str = "family_size"
    significant: str = ""
    alpha: float = 0.05
    signed: bool = True


def number(row, column):
    value = row.get(column)
    if pd.isna(value):
        return np.nan
    return float(value)


def unit_text(row, unit):
    if unit:
        return unit
    present = row.get("unit", row.get("units", row.get("effect_unit", "")))
    return "" if pd.isna(present) else present


def column_text(value):
    return "" if pd.isna(value) else str(value)


def probability_status(row, q, spec):
    if np.isfinite(q):
        if spec.significant and spec.significant in row:
            return bool(row[spec.significant]) if pd.notna(row[spec.significant]) else None
        return bool(q < spec.alpha)
    return None


def compare_pair(old, new, spec, qualified, comparable_family=True):
    def values(row):
        means = tuple(number(row, col) for col in spec.means)
        ci = tuple(number(row, col) for col in spec.ci)
        if not ci:
            ci = (np.nan, np.nan)
        effect = number(row, spec.effect)
        return means, ci, effect, number(row, spec.p), number(row, spec.q)

    a_mean, a_ci, a, a_p, a_q = values(old)
    b_mean, b_ci, b, b_p, b_q = values(new)
    n_a, n_b = (number(row, spec.family_size) for row in (old, new))
    old_significant = probability_status(old, a_q, spec)
    new_significant = probability_status(new, b_q, spec)
    directional = qualified and spec.signed and np.isfinite(a) and np.isfinite(b)
    sig_comparable = (qualified and comparable_family and old_significant is not None and
                      new_significant is not None and
                      (not np.isfinite(n_a) or not np.isfinite(n_b) or n_a == n_b))
    direction = ("是" if np.sign(a) == np.sign(b) else "否") if directional else "NA"
    significance = ("是" if old_significant == new_significant else "否") if sig_comparable else "NA"
    observations = []
    if not qualified:
        observations.append("涉及未通过空间匹配门槛的状态")
    if directional:
        observations.append("平均差或系数同向" if direction == "是" else "平均差或系数方向不同")
    if sig_comparable:
        if significance == "否":
            observations.append("沿用原检验家族时跨越 0.05 阈值")
        elif old_significant:
            observations.append("两种方法均达到所列检验阈值")
        else:
            observations.append("两种方法均未达到所列检验阈值")
    elif old_significant is not None and new_significant is not None and not qualified:
        observations.append("列出两侧检验供核查")
    def display(group_means):
        return " / ".join(f"{x:.12g}" if np.isfinite(x) else "NA" for x in group_means) or "NA"
    standardized_names = (column_text(old.get(spec.standardized_type)),
                          column_text(new.get(spec.standardized_type)))
    standardized_values = (number(old, spec.standardized), number(new, spec.standardized))
    return {
        "五折均值": display(a_mean), "非五折均值": display(b_mean),
        "五折效应量": a, "非五折效应量": b,
        "五折标准化效应量": standardized_values[0], "非五折标准化效应量": standardized_values[1],
        "五折标准化效应类型": standardized_names[0], "非五折标准化效应类型": standardized_names[1],
        "标准化效应量变化": (
            standardized_values[1] - standardized_values[0]
            if qualified and standardized_names[0] == standardized_names[1] else np.nan
        ),
        "五折原始P": a_p, "非五折原始P": b_p, "五折校正P": a_q, "非五折校正P": b_q,
        "五折HolmP": number(old, spec.holm), "非五折HolmP": number(new, spec.holm),
        "五折检验家族数": n_a, "非五折检验家族数": n_b,
        "效应方向是否一致": direction, "效应量变化": (b - a) if qualified else np.nan,
        "显著性是否一致": significance,
        "五折95%CI下限": a_ci[0], "五折95%CI上限": a_ci[1],
        "非五折95%CI下限": b_ci[0], "非五折95%CI上限": b_ci[1],
        "95%CI": f"五折 [{display(a_ci)}] | 非五折 [{display(b_ci)}]",
        "解释": "。".join(observations),
    }


def involved_states(row, keys, *, global_states=False):
    states = set(range(1, 5)) if global_states else set()
    for key in keys:
        value = column_text(row.get(key))
        states.update(int(state) for state in KEY_STATE.findall(value))
        for pair in KEY_PATH.findall(value):
            states.update(map(int, pair))
        if key in ("from_state", "to_state", "state") and value in ("1", "2", "3", "4"):
            states.add(int(value))
        if key in ("duration", "metric") and re.fullmatch(r"(?:duration|coverage|occurrence)_[1-4]", value):
            states.add(int(value[-1]))
    return states


def rows_index(frame, keys, source):
    keyed = {tuple(column_text(row[key]) for key in keys): row for row in frame.to_dict("records")}
    if len(keyed) != len(frame):
        raise ValueError(f"Duplicate aggregate comparison keys in {source}: {keys}")
    return keyed


class Tables:
    def __init__(self, experiment, workspace, offhc):
        self.experiment = experiment
        self.repo = experiment.parent
        self.workspace = workspace
        self.offhc = offhc
        self.recent = {}
        self.frozen = {}
        self.frozen_files = set()

    def read(self, relative, *, kind):
        if kind == "pooled":
            path = self.experiment / "results" / relative
            cache = self.recent
        elif kind == "offhc":
            path = self.offhc / "results" / relative
            cache = self.frozen
        else:
            path = self.repo / relative
            cache = self.frozen
        if kind != "pooled":
            self.frozen_files.add(path)
        if path not in cache:
            cache[path] = pd.read_csv(path)
        return cache[path].copy()

    def rounds(self, round_number, filename, kind):
        name = f"{filename}.csv"
        if kind == "pooled":
            return self.read(f"round{round_number}/{name}", kind=kind)
        round_path = {1: "", 2: "round2/", 3: "round3/", 4: "round4/transition/", 5: "round5/"}[round_number]
        return self.read(f"{ON_OFF}/{round_path}results/{name}", kind="frozen")

    def source_name(self, name, *, stage=None, kind):
        if stage is None:
            if kind == "offhc":
                return f"{FROZEN_OFF_HC_COMMIT}/{OFF_HC}/results/{name}"
            return f"results/{name}" if kind == "pooled" else name
        if kind == "pooled":
            return f"results/round{stage}/{name}.csv"
        round_path = {1: "", 2: "round2/", 3: "round3/", 4: "round4/transition/", 5: "round5/"}[stage]
        return f"{ON_OFF}/{round_path}results/{name}.csv"

    def frozen_receipt(self):
        paths = self.frozen_files | {self.repo / name for name in FROZEN_NETWORK_FILES}
        return {self.source_key(path): sha256(path.read_bytes()).hexdigest() for path in sorted(paths)}

    def source_key(self, path):
        if path.is_relative_to(self.repo):
            return path.relative_to(self.repo).as_posix()
        return f"{FROZEN_OFF_HC_COMMIT}/{OFF_HC}/{path.relative_to(self.offhc).as_posix()}"


class Comparison:
    def __init__(self, tables, match):
        self.tables = tables
        self.qualification = match.set_index("state").qualified.to_dict()
        self.rows = []

    def add(self, name, old, new, keys, spec, sources, *, contrast="", unit="", scope="", group_order="",
            notes="", use_all_states=False):
        prior, recent = (rows_index(table, keys, source) for table, source in zip((old, new), sources, strict=True))
        if prior.keys() != recent.keys():
            raise ValueError(f"Frozen and pooled aggregate keys differ for {name} ({sources})")
        for key, old_row in prior.items():
            new_row = recent[key]
            states = involved_states({"label": name, **old_row}, ("label", *keys), global_states=use_all_states)
            qualified = all(self.qualification[state] for state in states)
            item = compare_pair(old_row, new_row, spec, qualified)
            item["解释"] = "。".join(filter(None, (notes, item["解释"])))
            if not item["解释"]:
                item["解释"] = "保留两种估计与各自区间" if np.isfinite(item["效应量变化"]) else "估计有缺项，保留既有记录"
            row_contrast = contrast or column_text(old_row.get("contrast", old_row.get("condition")))
            self.rows.append({
                "指标": name, "项目": " | ".join(f"{k}={v}" for k, v in zip(keys, key, strict=True)),
                "对比组": row_contrast, "分析范围": scope, "单位": unit_text(old_row, unit),
                "均值顺序": group_order or " / ".join(filter(None, (
                    column_text(old_row.get("group_a")), column_text(old_row.get("group_b"))))),
                "状态空间匹配通过": qualified if states else "NA",
                **item, "五折来源": sources[0], "非五折来源": sources[1],
            })

    def round(self, stage, name, keys, spec, *, label=None, **options):
        previous, current = (self.tables.rounds(stage, name, kind) for kind in ("frozen", "pooled"))
        sources = tuple(self.tables.source_name(name, stage=stage, kind=kind) for kind in ("frozen", "pooled"))
        self.add(label or name, previous, current, keys, spec, sources, **options)


def compare_scalars(comparison, tables):
    original = tables.read(f"{V4}/results/All_Scalar_Results.csv", kind="frozen")
    recent = tables.read("Scalar_Group_Comparisons.csv", kind="pooled")
    sources = (f"{V4}/results/All_Scalar_Results.csv", "results/Scalar_Group_Comparisons.csv")
    keys = ("metric", "contrast")
    for family in ("Duration", "Coverage", "Occurrence"):
        pair = [frame.loc[frame.family.eq(family)] for frame in (original, recent)]
        comparison.add(family, *pair, keys, Estimate(
            "effect_size", ("mean_a", "mean_b"), q="fdr_p", standardized="standardized_effect",
            standardized_type="standardized_type", significant="interpret_fdr" if family == "Coverage" else "",
        ), sources, scope="V4 各态指标的冻结家族",
            notes="OFF−HC 与 ON−HC 同列 BH8，ON−OFF 为 BH4" +
                  ("。Coverage 推断遵循 V4 的组成父检验门槛" if family == "Coverage" else ""))
        comparison.add(f"{family} FD 调整置换", *pair, keys, Estimate(
            "fd_permutation_effect", p="fd_permutation_p", q="fd_permutation_fdr_p",
            holm="fd_permutation_holm_p", ci=(),
        ), sources, scope="V4 FD 调整置换")
        comparison.add(f"{family} FD 调整 CR1", *pair, keys, Estimate(
            "fd_cr1_effect", ci=("fd_cr1_ci95_low", "fd_cr1_ci95_high"),
            p="fd_cr1_p", q="fd_cr1_fdr_p", holm="fd_cr1_holm_p",
        ), sources, scope="V4 FD 调整 CR1")
    duration = tables.read("OFF_HC_Scalar_Comparisons.csv", kind="pooled")
    for window, name in (("original_common", "OFF_HC_Duration_Comparisons.csv"),
                         ("fd_censor_s1", "OFF_HC_Duration_Quality.csv")):
        prior = tables.read(name, kind="offhc")
        selected = duration.loc[duration.variant.isin(prior.variant.unique())]
        comparison.add("Duration", prior, selected, ("duration", "variant"), Estimate(
            "effect_s", ("mean_s_off", "mean_s_hc"), ("ci95_low_s", "ci95_high_s"),
            standardized="hedges_g", family_size="slots",
        ), (tables.source_name(name, kind="offhc"), "results/OFF_HC_Scalar_Comparisons.csv"),
            scope=window, unit="s", group_order="OFF / HC", notes="OFF−HC 独立 BH4")
    comparison.round(1, "Duration_Paired_Results", ("endpoint",), Estimate(
        "mean_change", ("on_mean", "off_mean"), family_size="bh_family_size",
    ), label="Duration", contrast="ON-OFF", scope="Round 1 原共同窗口 BH4", group_order="ON / OFF")
    base_name = f"{V4}/results/Coverage_ILR_Results.csv"
    pooled_name = "Coverage_ILR_Results.csv"
    comparison.add("Coverage 组成父检验", tables.read(base_name, kind="frozen"),
                   tables.read(pooled_name, kind="pooled"), ("metric", "contrast"),
                   Estimate("effect_size", q="fdr_p", signed=False),
                   (base_name, f"results/{pooled_name}"), scope="冻结 V4 Coverage 组分父检验",
                   use_all_states=True)


def compare_rounds(comparison, tables):
    comparison.round(1, "Clinical_Paired_Results", ("endpoint",), Estimate(
        "mean_change", ("off_mean", "on_mean"), family_size="bh_family_size",
    ), label="原冻结运动评分", contrast="OFF-ON", group_order="OFF / ON", scope="Round 1 BH5")
    comparison.round(2, "Clinical_Response_Profile", ("endpoint",), Estimate(
        "improvement_mean", ("off_mean", "on_mean"), ci=(), p="legacy_raw_p", q="legacy_bh5_q",
    ), label="原冻结历史评分反应", contrast="OFF-ON", group_order="OFF / ON", unit="score points")
    comparison.round(2, "Clinical_Improvement_Composition", ("component",), Estimate(
        "fraction_of_total_mean", ("off_mean", "on_mean"), ci=(), p="", q="", holm="",
    ), label="原冻结评分改善构成", contrast="OFF-ON", group_order="OFF / ON", unit="proportion")
    for name in ("Duration_Motor_Associations", "Association_Sensitivities"):
        comparison.round(1, name, ("sample", "state", "behavior"),
                         Estimate("rho", ci=(), family_size="bh_family_size"), label="持续时间与绝对改善 Spearman",
                         contrast="ON-OFF 对 OFF-ON", scope="独立 BH20", unit="ρ")

    name = "M4_HC_Reference_Summary"
    sources = tuple(tables.source_name(name, stage=2, kind=kind) for kind in ("frozen", "pooled"))
    distances = [tables.rounds(2, name, kind) for kind in ("frozen", "pooled")]
    for label, field in (("M4 HC 参照中心", "hc_center_s"), ("M4 OFF 与 HC 平均个体距离", "off_distance_mean_s"),
                         ("M4 ON 与 HC 平均个体距离", "on_distance_mean_s"),
                         ("M4 ON 向 HC 靠近人数", "n_closer"), ("M4 到 HC 的距离改善", "distance_change_mean_s")):
        improvement = field == "distance_change_mean_s"
        comparison.add(label, *distances, (), Estimate(
            field, ("off_distance_mean_s", "on_distance_mean_s") if improvement else (field,),
            ("ci95_low_s", "ci95_high_s") if improvement else (), p="", q="", holm="", signed=improvement,
        ), sources, contrast="OFF 距离减 ON 距离" if improvement else "HC 参照",
            unit="人" if field == "n_closer" else "s", use_all_states=False,
            group_order="OFF 距离 / ON 距离" if improvement else "",
            notes="两侧使用各自 15 名 HC 的算术均值；距离改善用联合重采样 95% 区间")
    comparison.round(2, "M2_M4_Duration_Change_Summary", ("state",), Estimate(
        "mean_s", ("mean_s",), ci=(), p="", q="", holm="",
    ), label="M2/M4 持续时间配对方向", contrast="ON-OFF", unit="s")
    comparison.round(2, "M2_M4_Response_Patterns", ("pattern",), Estimate(
        "proportion", ("count",), ci=(), p="", q="", holm="", signed=False,
    ), label="M2/M4 持续时间联合方向", contrast="ON-OFF", unit="proportion",
        notes="按两态个体配对差的符号汇总人数及比例")

    comparison.round(3, "Coverage_Change_Summary", ("state",), Estimate(
        "delta_mean", ("on_mean", "off_mean"), ci=(), p="", q="", holm="",
    ), label="Coverage 配对描述", contrast="ON-OFF", group_order="ON / OFF", unit="proportion")
    for response, name in (("改善率", "Coverage_Clinical_Rate_Associations"),
                           ("同样本绝对改善", "Coverage_Clinical_Absolute_Associations")):
        comparison.round(3, name, ("state", "clinical_endpoint"), Estimate("rho", ci=(), family_size="bh_family_size"),
                         label=f"Coverage 与{response} Spearman", contrast="ON-OFF 对 OFF-ON",
                         unit="ρ", scope="独立 BH20")
    comparison.round(4, "Transition_Group_Comparisons", ("method", "from_state", "to_state", "contrast"),
                     Estimate("mean_diff", ("mean_a", "mean_b"), standardized="standardized_effect",
                              standardized_type="standardized_type"),
                     label="状态转移概率", scope="各分母单独 BH36 / Holm36，自环为描述")
    for name, denominator in (("Transition_Probability_WEiDA", "含自环"), ("Transition_Probability_ExitConditional", "排除自环")):
        comparison.round(4, name, ("from_state", "to_state", "condition"), Estimate(
            "mean", ("mean",), ("mean_ci95_low", "mean_ci95_high"), p="", q="", holm="", signed=False,
        ), label="转移矩阵组均值", scope=f"{denominator}分母",
            notes=f"每次扫描先按{denominator}归一化，再求组均值和区间")
    comparison.round(4, "Transition_HC_Reference", ("method", "from_state", "to_state"), Estimate(
        "gap_reduction", ("off_absolute_gap", "on_absolute_gap"), ci=(), p="", q="", holm="",
    ), label="状态转移路径到 HC 的距离", contrast="OFF 差距减 ON 差距", unit="proportion")
    comparison.round(4, "Transition_Clinical_Associations", ("method", "from_state", "to_state", "clinical_endpoint"),
                     Estimate("rho"), label="转移路径与绝对改善 Spearman", contrast="ON-OFF 对 OFF-ON",
                     scope="冻结 BH80", unit="ρ")


def compare_round_five(comparison):
    omnibus = Estimate("vector_norm", ci=("vector_norm_ci95_low", "vector_norm_ci95_high"),
                       standardized="standardized_effect", signed=False)
    comparison.round(5, "Omnibus_Transition_Results", ("scope",), omnibus, label="12 维整体转移 Wald",
                     contrast="ON-OFF", scope="收缩 0.10 的预设 P0 家族", unit="L2 probability", use_all_states=True)
    comparison.round(5, "Omnibus_Transition_Sensitivity", ("ridge",), Estimate(
        "vector_norm", ci=omnibus.ci, q="", holm="", standardized="standardized_effect", signed=False,
    ), label="12 维整体转移固定收缩敏感性", contrast="ON-OFF", scope="预设收缩网格", unit="L2 probability",
        notes="各收缩值的原始 P 为敏感性描述", use_all_states=True)
    comparison.round(5, "Omnibus_Transition_Vector", ("from_state", "to_state"),
                     Estimate("mean_difference", ("mean_on", "mean_off"), p="", q="", holm=""),
                     label="12 维转移向量分量", contrast="ON-OFF", group_order="ON / OFF", unit="proportion")
    comparison.round(5, "Omnibus_Transition_Covariance", ("edge_i", "edge_j"),
                     Estimate("sample_covariance", ci=(), p="", q="", holm=""),
                     label="整体转移变化样本协方差", contrast="ON-OFF", unit="proportion²", use_all_states=True)
    comparison.round(5, "Transition_ILR_Omnibus", ("scope",), omnibus, label="转移 ILR 整体及逐行 Wald",
                     contrast="ON-OFF", scope="冻结 BH5 / Holm5", unit="L2 ILR", use_all_states=True)
    comparison.round(5, "Transition_ILR_Results", ("from_state", "coordinate"),
                     Estimate("mean_difference", ("mean_on", "mean_off"), p="", q="", holm=""),
                     label="转移 ILR 坐标", contrast="ON-OFF", unit="ILR", use_all_states=True)
    for choice, means, effect in (
        ("经验", ("original_mean_ON", "original_mean_OFF"), "original_difference"),
        ("Jeffreys 均值", ("smoothed_mean_ON", "smoothed_mean_OFF"), "smoothed_difference"),
        ("Aitchison 中心", ("aitchison_center_ON", "aitchison_center_OFF"), "aitchison_center_difference"),
    ):
        prefix = effect.removesuffix("_difference")
        comparison.round(5, "Transition_ILR_Sensitivity", ("from_state", "to_state"), Estimate(
            effect, means, (f"{prefix}_ci95_low", f"{prefix}_ci95_high"), p="", q="", holm="",
        ), label=f"转移组成敏感性 {choice}", contrast="ON-OFF", unit="proportion")
    comparison.round(5, "Transition_Motion_Sensitivity", ("analysis", "covariate", "endpoint"),
                     Estimate("effect", ("unadjusted_effect",), q="bh_q"), label="转移的 FD/DVARS 敏感性",
                     contrast="ON-OFF", scope="原 8 个校正槽，其余为描述", use_all_states=True)
    comparison.round(5, "Transition_Order_Sensitivity", ("analysis", "endpoint"),
                     Estimate("effect", ("unadjusted_effect",), p="", q="", holm=""),
                     label="扫描顺序敏感性", contrast="ON-OFF", scope="顺序子集描述，因果效应不可估计",
                     notes="顺序、核实日期和同日扫描子集均按冻结条件描述",
                     use_all_states=True)
    comparison.round(5, "M4_Dynamics_Decomposition", ("metric", "condition"),
                     Estimate("mean", ("mean",), p="", q="", holm="", signed=False), label="M4 动力学组均值",
                     notes="各条件分别汇总扫描指标的均值与受试者重采样区间")
    for name, label in (("M4_Dynamics_Paired_Effects", "M4 动力学分解"), ("M4_Entry_Exit_Analysis", "M4 进入与退出")):
        comparison.round(5, name, ("metric", "contrast"), Estimate(
            "mean_diff", ("mean_a", "mean_b"), p="round4_raw_p", q="round4_fdr_q", holm="round4_holm_p",
            standardized="hedges_g", standardized_type="hedges_g_type",
        ), label=label, notes="有检验行沿用对应的 Round 4 校正，分解行采用描述性区间")
    comparison.round(5, "M4_Joint_Response_Analysis", ("model",), Estimate("r_squared", signed=False),
                     label="M4 三路径联合临床模型", contrast="ON-OFF 对 OFF-ON", unit="R²", use_all_states=True)
    comparison.round(5, "M4_Baseline_Adjusted_Models", ("model", "term"), Estimate(
        "estimate", ("r_squared", "baseline_only_r_squared"),
    ), label="M4 基线调整临床模型", contrast="ON（控制 OFF 评分）", group_order="完整 R² / 基线 R²",
        use_all_states=True)


def compare_networks(comparison, result):
    reference = result["spatial"].loc[result["spatial"].fold_j.eq(0)].copy()
    original = result["fivefold_stability"].groupby("state", as_index=False).mean(numeric_only=True)
    for key, name in (("absolute_spatial_pearson", "空间绝对 Pearson r"),
                      ("yeo7_squared_profile_pearson", "Yeo7 平方权重组成 Pearson r")):
        comparison.add(name, original, reference, ("state",),
                       Estimate(key, (key,), ci=(), p="", q="", holm="", signed=False),
                       (f"{V7}/results/Microstate_Network_Stability.csv", "results/Pooled_Template_Spatial_Comparison.csv"),
                       contrast="原五折两两相关均值 / 非五折对折 0", unit="r", notes="空间描述")
    profiles = result["profiles"]
    for field, label in (("absolute_weight", "绝对网络权重"), ("squared_weight", "平方网络权重"),
                         ("absolute_share_whole_template", "全模板绝对网络占比"),
                         ("squared_share_whole_template", "全模板平方网络占比"),
                         ("squared_share_among_yeo7", "Yeo7 覆盖域平方网络占比")):
        field_old = f"five_fold_mean_{field}"
        field_new = f"pooled_{field}"
        comparison.add(label, profiles.rename(columns={field_old: field}), profiles.rename(columns={field_new: field}),
                       ("state", "category"), Estimate(field, (field,), ci=(), p="", q="", holm="", signed=False),
                       (f"{V7}/results/Microstate_Network_Annotation.csv", "results/Pooled_Network_Profile_Comparison.csv"),
                       contrast="五折平均 / 共享模板", notes="空间描述")


def write_csv(table, path):
    table.to_csv(path, index=False, na_rep="NA", encoding="utf-8", lineterminator="\n")


def run_comparison(workspace, experiment=HERE, offhc=None):
    from pooled_figures import build_figures
    from pooled_reporting import build_reports

    experiment, workspace = Path(experiment).resolve(), Path(workspace).resolve()
    offhc = Path(offhc).resolve() if offhc else workspace / "WEiDA-Behavior-OFFHC" / OFF_HC
    tables = Tables(experiment, workspace, offhc)
    pooled = tables.read("Pooled_Templates.csv", kind="pooled")
    matching = tables.read("Pooled_Template_Matching.csv", kind="pooled")
    result = analyze_networks(tables.repo, pooled, matching)
    comparison = Comparison(tables, matching)
    compare_scalars(comparison, tables)
    compare_rounds(comparison, tables)
    compare_round_five(comparison)
    compare_networks(comparison, result)
    output = experiment / "results"
    for key, name in (
        ("annotations", "Pooled_Network_Annotation.csv"),
        ("top_rois", "Pooled_Network_Top_ROIs.csv"),
        ("profiles", "Pooled_Network_Profile_Comparison.csv"),
        ("spatial", "Pooled_Template_Spatial_Comparison.csv"),
    ):
        write_csv(result[key], output / name)
    combined = pd.DataFrame(comparison.rows)
    write_csv(combined, output / "A3_FiveFold_vs_Pooled_Comparison.csv")
    build_figures(tables, result, matching)
    build_reports(tables, result, matching)
    manifest = experiment / "manifests" / "Comparison_Frozen_Sources.json"
    manifest.parent.mkdir(exist_ok=True)
    summary = {"frozen_off_hc_commit": FROZEN_OFF_HC_COMMIT, "comparison_rows": len(combined),
               "selected_network_crosswalk": "frozen V7 AAL78–Yeo7 voxel fractions",
               "baseline_sha256": tables.frozen_receipt()}
    manifest.write_text(json.dumps(summary, ensure_ascii=False, indent=2) + "\n", encoding="utf-8", newline="\n")
    return summary


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workspace", type=Path, default=HERE.parent.parent)
    parser.add_argument("--off-hc-source", type=Path, help="directory with the frozen OFF-HC analysis, including results/")
    args = parser.parse_args()
    summary = run_comparison(args.workspace, offhc=args.off_hc_source)
    print(f"Compared {summary['comparison_rows']} aggregate rows from {len(summary['baseline_sha256'])} frozen inputs")
