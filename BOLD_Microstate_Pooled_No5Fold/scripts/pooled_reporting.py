"""Render the requested reports from the completed aggregate experiment."""

import numpy as np
import pandas as pd

from pooled_comparison import V4, write_csv
from pooled_figures import FIGURE_NAMES


FROZEN = "0504f7e844b22db1bf0ea565b902a9b732013abb"
FROZEN_SUMMARY = (
    "https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/"
    f"{FROZEN}/BOLD_Microstate_Behavior_ON_OFF/round5/reports/Round1_Round5_BOLD_Microstate_Summary.md"
)
OFF_HC = "OFF-HC"
ON_OFF = "ON-OFF"


def nfmt(value, digits=3, *, signed=False):
    if pd.isna(value):
        return "NA"
    return format(value, f"{'+' if signed else ''}.{digits}f").replace("-", "−")


def pfmt(value):
    return "NA" if pd.isna(value) else f"{value:.6g}"


def ci(low, high, scale=1, digits=2):
    return f"[{nfmt(scale * low, digits)}, {nfmt(scale * high, digits)}]"


def passed(frame, field="fdr_q"):
    return int(frame[field].lt(.05).sum())


def summary_p(frame, *, field="fdr_q", family=None):
    return f"{passed(frame, field)}/{family or len(frame)}，最小校正值 {pfmt(frame[field].min())}"


def table(headers, rows):
    def cells(values):
        return " | ".join(str(item).replace("|", r"\|") for item in values)
    return "\n".join((
        "| " + cells(headers) + " |",
        "| " + " | ".join(["---"] * len(headers)) + " |",
        *("| " + cells(row) + " |" for row in rows),
    ))


def select_one(frame, **keys):
    selected = frame
    for key, value in keys.items():
        selected = selected.loc[selected[key].eq(value)]
    if len(selected) != 1:
        raise ValueError(f"Report query expected one aggregate row, got {len(selected)}: {keys}")
    return selected.iloc[0]


def family_statement(was, now):
    if was and now:
        return "两种训练均通过同一检验家族的阈值"
    if was:
        return "五折通过该阈值，非五折未通过"
    if now:
        return "非五折通过该阈值，五折未通过"
    return "两种训练的检验均未达到该阈值"


def direction(before, after):
    if pd.isna(before) or pd.isna(after):
        return "方向不可估计"
    left, right = np.sign(before), np.sign(after)
    if left == right:
        return "方向一致"
    return "方向改变"


def effect(value, low, high, q, unit, *, scale=1):
    return f"{nfmt(scale * value, 2, signed=True)} {unit}，95% CI {ci(low, high, scale)}，q={pfmt(q)}"


def paths(tables, kind):
    data = tables.rounds(4, "Transition_Group_Comparisons", kind)
    return data.loc[data.scope.eq("prespecified")]


def path_counts(frame):
    return "，".join(
        f"{label} BH36 {passed(block)}/36、Holm36 {passed(block, 'holm_p')}/36"
        for label, block in frame.groupby("method", sort=False)
    )


def discoveries(frame):
    selected = frame.loc[frame.fdr_q.lt(.05) | frame.holm_p.lt(.05)]
    return "。".join(
        f"{row.method} {row.from_state}→{row.to_state} {row.contrast}"
        f" {nfmt(100 * row.mean_diff, 2, signed=True)} 个百分点"
        f"，95% CI {ci(row.ci95_low, row.ci95_high, 100)}"
        f"，BH36 q={pfmt(row.fdr_q)}，Holm36 P={pfmt(row.holm_p)}"
        for row in selected.itertuples()
    )


def estimate_overlap(lo, hi, prior_lo, prior_hi):
    if not np.isfinite([lo, hi, prior_lo, prior_hi]).all():
        return "区间不可比较"
    return "区间重叠" if max(lo, prior_lo) <= min(hi, prior_hi) else "两区间未重叠"


def load_highlights(tables):
    results = {}
    for kind in ("frozen", "pooled"):
        scalar = (tables.read(f"{V4}/results/All_Scalar_Results.csv", kind="frozen") if kind == "frozen"
                  else tables.read("Scalar_Group_Comparisons.csv", kind="pooled"))
        off = (tables.read("OFF_HC_Duration_Comparisons.csv", kind="offhc") if kind == "frozen"
               else tables.read("OFF_HC_Scalar_Comparisons.csv", kind="pooled"))
        paired = tables.rounds(1, "Duration_Paired_Results", kind)
        results[kind] = {
            "off": select_one(off, duration="duration_4", variant="original_common"),
            "m2": select_one(paired, endpoint="M2"),
            "m4": select_one(paired, endpoint="M4"),
            "coverage": select_one(scalar, metric="coverage_4", contrast=ON_OFF),
            "distance": tables.rounds(2, "M4_HC_Reference_Summary", kind).iloc[0],
            "omnibus": tables.rounds(5, "Omnibus_Transition_Results", kind).iloc[0],
            "paths": paths(tables, kind),
            "clinical": tables.rounds(4, "Transition_Clinical_Associations", kind),
        }
    return results


def highlights(tables, network, matching):
    data = load_highlights(tables)
    before, after = (data[name] for name in ("frozen", "pooled"))
    results = []

    def add(label, old_text, new_text, interpretation):
        results.append((label, old_text, new_text, interpretation))

    old_spatial = network["fivefold_stability"]
    ref = network["spatial"].loc[network["spatial"].fold_j.eq(0)]
    old_r = old_spatial.absolute_spatial_pearson
    qualified = int(matching.qualified.sum())
    match_text = "、".join(f"M{row.state} {row.abs_correlation:.4f}" for row in matching.itertuples())
    add("四态空间对应",
        f"{len(old_spatial)} 个不同折的同名状态对应，|r| {old_r.min():.3f}–{old_r.max():.3f}",
        f"{qualified}/4 过门槛，对折 0 的 |r| 为 {match_text}",
        "门槛支持四态对应" if qualified == 4 else "逐态保留门槛判定")

    for label, key, names, unit, scale, states in (
        ("M4 Duration OFF−HC", "off", ("effect_s", "ci95_low_s", "ci95_high_s", "fdr_q"), "秒", 1, [4]),
        ("M2 Duration ON−OFF", "m2", ("mean_change", "ci95_low", "ci95_high", "fdr_q"), "秒", 1, [2]),
        ("M4 Duration ON−OFF", "m4", ("mean_change", "ci95_low", "ci95_high", "fdr_q"), "秒", 1, [4]),
        ("M4 Coverage ON−OFF", "coverage", ("effect_size", "ci95_low", "ci95_high", "fdr_p"), "百分点", 100, [4]),
    ):
        a, b = before[key], after[key]
        a_vals = list(a[list(names)])
        b_vals = list(b[list(names)])
        a_sig = bool(a.interpret_fdr) if key == "coverage" else a_vals[3] < .05
        b_sig = bool(b.interpret_fdr) if key == "coverage" else b_vals[3] < .05
        valid = matching.set_index("state").loc[states, "qualified"].all()
        interpretation = (
            f"{direction(a_vals[0], b_vals[0])}，{estimate_overlap(*b_vals[1:3], *a_vals[1:3])}。"
            f"{family_statement(a_sig, b_sig)}" if valid else "涉及低于匹配门槛的状态"
        )
        add(label, effect(*a_vals, unit, scale=scale), effect(*b_vals, unit, scale=scale), interpretation)
    a, b = before["distance"], after["distance"]
    def distance_text(row):
        return (f"{int(row.n_closer)}/{int(row.n_pairs)} 向 HC 靠近，"
                f"平均距离减少 {nfmt(row.distance_change_mean_s, 2)} 秒，95% CI {ci(row.ci95_low_s, row.ci95_high_s)}")
    add("M4 向 HC 靠近", distance_text(a), distance_text(b),
        direction(a.distance_change_mean_s, b.distance_change_mean_s) + "，重算各自 HC 中心"
        if select_one(matching, state=4).qualified else "M4 未通过空间门槛，分别列示")

    def omnibus_text(row):
        return (f"W={nfmt(row.wald_statistic, 2)}，P={pfmt(row.raw_p)}，"
                f"向量范数 {nfmt(row.vector_norm, 4)}，95% CI "
                f"{ci(row.vector_norm_ci95_low, row.vector_norm_ci95_high, digits=4)}")
    a, b = before["omnibus"], after["omnibus"]
    add("12 维整体转移", omnibus_text(a), omnibus_text(b), family_statement(a.raw_p < .05, b.raw_p < .05))
    apparent = discoveries(after["paths"])
    add("单路径转移", path_counts(before["paths"]), path_counts(after["paths"]),
        apparent or "按预设家族报告，完整路径见转移对照表")
    a, b = before["clinical"], after["clinical"]
    add("临床转移关联", "BH80 " + summary_p(a), "BH80 " + summary_p(b),
        family_statement(passed(a) > 0, passed(b) > 0))
    old_y = old_spatial.yeo7_squared_profile_pearson
    new_y = ref.yeo7_squared_profile_pearson
    add("Yeo7 平方权重组成", f"跨折 r {old_y.min():.4f}–{old_y.max():.4f}",
        f"对折 0 的 r {new_y.min():.4f}–{new_y.max():.4f}",
        "描述空间权重对应，逐态和逐折结果单列")
    return pd.DataFrame(results, columns=["关键结果", "冻结五折", "非五折", "解释"])


def scalar_report(tables):
    current = tables.read("Scalar_Group_Comparisons.csv", kind="pooled")
    separate = tables.read("OFF_HC_Scalar_Comparisons.csv", kind="pooled")
    paired = tables.rounds(1, "Duration_Paired_Results", "pooled")
    current = current.loc[current.contrast.isin([OFF_HC, ON_OFF]) &
                          current.family.isin(("Duration", "Coverage", "Occurrence"))]
    rows = []
    for group, kind, s in ((OFF_HC, "独立组", separate.loc[separate.variant.eq("original_common")]),
                           (ON_OFF, "同人配对", paired)):
        for metric in ("Duration", "Coverage", "Occurrence"):
            for state in range(1, 5):
                ref = select_one(current, metric=f"{metric.lower()}_{state}", contrast=group)
                if metric == "Duration" and group == OFF_HC:
                    a = select_one(s, duration=f"duration_{state}")
                    means, estimates = (a.mean_s_off, a.mean_s_hc), (a.effect_s, a.ci95_low_s, a.ci95_high_s)
                    q, p, size = a.fdr_q, a.raw_p, a.slots
                elif metric == "Duration":
                    a = select_one(s, endpoint=f"M{state}")
                    means, estimates = (a.on_mean, a.off_mean), (a.mean_change, a.ci95_low, a.ci95_high)
                    q, p, size = a.fdr_q, a.raw_p, a.bh_family_size
                else:
                    means, estimates = (ref.mean_a, ref.mean_b), (ref.effect_size, ref.ci95_low, ref.ci95_high)
                    q, p, size = ref.fdr_p, ref.raw_p, ref.family_size
                scale, unit = {"Duration": (1, "秒"), "Coverage": (100, "百分点"), "Occurrence": (60, "段/有效分钟")}[metric]
                fmt_means = " / ".join(nfmt(float(scale) * v, 2) for v in means)
                standardized = (select_one(separate, duration=f"duration_{state}", variant="original_common").hedges_g
                                if metric == "Duration" and group == OFF_HC else ref.standardized_effect)
                rows.append((
                    f"{metric} M{state}", f"{group}（{kind}）", fmt_means,
                    f"{nfmt(scale * estimates[0], 2, signed=True)} {unit} {ci(*estimates[1:], scale)}",
                    nfmt(standardized, 3, signed=True), pfmt(p), f"{pfmt(q)}（{int(size)}）",
                ))
    fd = select_one(separate, duration="duration_4", variant="fd_censor_s1")
    fd_text = effect(fd.effect_s, fd.ci95_low_s, fd.ci95_high_s, fd.fdr_q, "秒")
    off_m4 = select_one(separate, duration="duration_4", variant="original_common")
    m2, m4 = [select_one(paired, endpoint=state) for state in ("M2", "M4")]
    bh4 = "、".join(f"{label} {'通过' if row.fdr_q < .05 else '未通过'}"
                  for label, row in (("M4 OFF−HC", off_m4), ("M2 ON−OFF", m2), ("M4 ON−OFF", m4)))
    associate = tables.rounds(1, "Duration_Motor_Associations", "pooled")
    sensitivity = tables.rounds(1, "Association_Sensitivities", "pooled")
    subtests = "、".join(f"{sample} {summary_p(frame)}" for sample, frame in sensitivity.groupby("sample", sort=False))
    clinical = tables.rounds(1, "Clinical_Paired_Results", "pooled")
    clinical_rows = [(row.endpoint, nfmt(row.off_mean, 2), nfmt(row.on_mean, 2), nfmt(row.mean_change, 2),
                      ci(row.ci95_low, row.ci95_high), pfmt(row.raw_p), pfmt(row.fdr_q)) for row in clinical.itertuples()]
    return (
        "## Round 1 四态持续时间、占用率和出现率\n\n"
        "在每次扫描计算三类指标，比较 OFF 与 HC 的组均值及同一患者的 ON−OFF 配对差。"
        "\n\n"
        + r"$$D_k=\tau F_k/R_k,\qquad C_k=F_k/F,\qquad O_k=R_k/(\tau F),\qquad \Delta X_k=\overline{X}_{A,k}-\overline{X}_{B,k}.$$"
        "\n\n"
        + "有效帧数为 $F$，状态帧数为 $F_k$，状态连续段数为 $R_k$。出现率结果换算为每有效分钟。"
        "均值列按对比组顺序排列，区间对应自然单位均值差，标准化效应沿用各分析的 Hedges g 类型。"
        "V4 的 Coverage 先检查组成父检验。OFF−HC 的 Coverage 和 Occurrence 按冻结定义与 ON−HC 共用 BH8。"
        "\n\n"
        + table(("指标", "对比", "均值 A / B", "差值与 95% CI", "标准化效应", "原始 P", "BH q（槽）"), rows)
        + f"\n\n固定 FD 质控窗内 M4 OFF−HC 的差值为 {fd_text}。共同窗的时长结果中，{bh4}各自的 BH4。"
        "FD 协变量调整置换、聚类 CR1 和四态质控窗结果分别保留。"
        " [V4 全家族](../results/Scalar_Group_Comparisons.csv) · [单独 BH4 / FD 删帧](../results/OFF_HC_Scalar_Comparisons.csv)"
        " · [图 3](../figures/" + FIGURE_NAMES[2] + ")\n\n"
        "用冻结条目分别计算 OFF−ON 运动减分，并用 Spearman 检验持续时间 ON−OFF 与减分之间的相关。"
        "\n\n"
        + r"$$I_{p,e}=S^{OFF}_{p,e}-S^{ON}_{p,e},\qquad \rho_{k,e}=\mathrm{corr}(\mathrm{rank}(\Delta D_{p,k}),\mathrm{rank}(I_{p,e})).$$"
        "\n\n"
        + table(("历史评分", "OFF 均值", "ON 均值", "改善（分）", "95% CI", "P", "BH5 q"), clinical_rows)
        + f"\n\n持续时间临床关联 BH20 通过 {summary_p(associate)}。敏感性家族各自校正，{subtests}。"
        "历史评分归属于既有患者与 DBS 条件，评分与扫描的同步性仍待验证。"
        " [持续时间临床关联](../results/round1/Duration_Motor_Associations.csv)"
        " · [日期与 FD 敏感性](../results/round1/Association_Sensitivities.csv)\n"
    )


def references_report(tables):
    row = tables.rounds(2, "M4_HC_Reference_Summary", "pooled").iloc[0]
    changes = tables.rounds(2, "M2_M4_Duration_Change_Summary", "pooled")
    pattern = tables.rounds(2, "M2_M4_Response_Patterns", "pooled")
    both = select_one(pattern, pattern="both_shorter")
    rows = [(a.state, int(a.shorter), int(a.unchanged), int(a.longer),
             nfmt(a.mean_s, 2, signed=True)) for a in changes.itertuples()]
    return (
        "## Round 2 M2/M4 配对方向和 M4 健康参照\n\n"
        "用 15 名 HC 的 M4 算术均值为参照，求每一名患者两次扫描到参照的绝对距离，并联合重采样 HC 和患者对。"
        "\n\n"
        + r"$$h=\bar D^{HC}_4,\quad d^{OFF}_p=|D^{OFF}_{4,p}-h|,\quad d^{ON}_p=|D^{ON}_{4,p}-h|,\quad \Delta d_p=d^{OFF}_p-d^{ON}_p.$$"
        "\n\n"
        + table(("状态", "ON 缩短", "持平", "ON 延长", "ON−OFF 均值（秒）"), rows)
        + f"\n\nHC 中心 {nfmt(row.hc_center_s, 2)} 秒。OFF 和 ON 的平均个体距离分别为 {nfmt(row.off_distance_mean_s, 2)} 和 "
        f"{nfmt(row.on_distance_mean_s, 2)} 秒。平均距离减少 {nfmt(row.distance_change_mean_s, 2)} 秒"
        f"（95% CI {ci(row.ci95_low_s, row.ci95_high_s)}），{int(row.n_closer)}/{int(row.n_pairs)} 名患者靠近，"
        f"{int(row.n_unchanged)} 名持平，{int(row.n_farther)} 名远离。"
        f"共有 {int(both['count'])}/{int(both.n_pairs)} 人在 ON 时 M2 与 M4 均缩短。"
        "距离变化在个体之间存在差异。"
        " [HC 参照全表](../results/round2/M4_HC_Reference_Summary.csv)"
        " · [M2/M4 联合方向](../results/round2/M2_M4_Response_Patterns.csv)"
        " · [临床反应分布](../results/round2/Clinical_Response_Profile.csv)"
        " · [改善构成](../results/round2/Clinical_Improvement_Composition.csv)"
        " · [图 4](../figures/" + FIGURE_NAMES[3] + ")\n"
    )


def coverage_report(tables):
    a = tables.rounds(3, "Coverage_Change_Summary", "pooled")
    rate = tables.rounds(3, "Coverage_Clinical_Rate_Associations", "pooled")
    absolute = tables.rounds(3, "Coverage_Clinical_Absolute_Associations", "pooled")
    eligibility = tables.rounds(3, "Clinical_Rate_Eligibility", "pooled")
    rows = [(row.clinical_endpoint, int(row.n_valid_rate), int(row.n_off_zero), int(row.n_valid_absolute))
            for row in eligibility.itertuples()]
    match = rate.merge(absolute, on=["state", "clinical_endpoint"], suffixes=("_rate", "_absolute"), validate="one_to_one")
    finite = match.rho_rate.notna() & match.rho_absolute.notna()
    same = int((np.sign(match.loc[finite, "rho_rate"]) == np.sign(match.loc[finite, "rho_absolute"])).sum())
    return (
        "## Round 3 Coverage 与运动改善率\n\n"
        "每一态的占用率差与冻结改善率作双侧 Spearman 相关，OFF 评分为零时只从改善率相关排除。"
        "\n\n"
        + r"$$\Delta C_{p,k}=C_{p,k}^{ON}-C_{p,k}^{OFF},\qquad I^{rate}_{p,e}=(S^{OFF}_{p,e}-S^{ON}_{p,e})/S^{OFF}_{p,e},\qquad \rho=\rho_S(\Delta C_{p,k},I^{rate}_{p,e}).$$"
        "\n\n"
        + table(("历史评分", "可估计改善率", "OFF 为零", "可估计绝对改善"), rows)
        + f"\n\nM4 占用率平均改变 {nfmt(100 * select_one(a, state='M4').delta_mean, 2, signed=True)} 个百分点。"
        f"改善率 BH20 通过 {summary_p(rate)}，同样本绝对改善 BH20 通过 {summary_p(absolute)}，"
        f"可比较的 {int(finite.sum())} 个关联中 {same} 个同向。两种评分变化定义须分别解释。"
        " [四态占用率](../results/round3/Coverage_Change_Summary.csv)"
        " · [改善率关联](../results/round3/Coverage_Clinical_Rate_Associations.csv)"
        " · [同样本绝对改善](../results/round3/Coverage_Clinical_Absolute_Associations.csv)\n"
    )


def transitions_report(tables):
    current = paths(tables, "pooled")
    found = discoveries(current)
    return (
        "## Round 4 逐扫描转移矩阵、路径与历史评分\n\n"
        "用共同有效窗的相邻帧计数，各自比较含自环与仅退出两种分母下的三组对比。"
        "\n\n"
        + r"$$P_{ij}={N_{ij}}/{\sum_kN_{ik}},\qquad P^{exit}_{ij}={N_{ij}}/{\sum_{k\ne i}N_{ik}}\quad(i\ne j).$$"
        "\n\n"
        f"每种分母都校正 12 条非对角路径 × 3 个对比。结果为 {path_counts(current)}。"
        + (f"{found}。" if found else "")
        + f"含自环转移与历史 5 项绝对改善的 Spearman 家族通过 {summary_p(tables.rounds(4, 'Transition_Clinical_Associations', 'pooled'))}。"
        "自环作为各组描述并在 M4 分解列出区间。路径级证据取决于对比和归一化分母。"
        " [完整含自环矩阵](../results/round4/Transition_Probability_WEiDA.csv)"
        " · [退出条件矩阵](../results/round4/Transition_Probability_ExitConditional.csv)"
        " · [全部对比](../results/round4/Transition_Group_Comparisons.csv)"
        " · [转移临床关联](../results/round4/Transition_Clinical_Associations.csv)"
        " · [图 5](../figures/" + FIGURE_NAMES[4] + ")\n"
    )


def round_five_report(tables):
    omni = tables.rounds(5, "Omnibus_Transition_Results", "pooled").iloc[0]
    sensitivity = tables.rounds(5, "Omnibus_Transition_Sensitivity", "pooled")
    shrunk = [(nfmt(row.ridge, 2), nfmt(row.wald_statistic, 2), pfmt(row.raw_p)) for row in sensitivity.itertuples()]
    ilr = tables.rounds(5, "Transition_ILR_Omnibus", "pooled")
    ilr_summary = [(row.scope, nfmt(row.wald_statistic, 2), pfmt(row.raw_p), pfmt(row.fdr_q), pfmt(row.holm_p))
                   for row in ilr.itertuples()]
    motion = tables.rounds(5, "Transition_Motion_Sensitivity", "pooled")
    slots = motion.loc[motion.correction_slot]
    motion_summary = [(row.covariate, row.endpoint, row.analysis, nfmt(row.effect, 4, signed=True),
                       ci(row.ci95_low, row.ci95_high, digits=4), pfmt(row.raw_p), pfmt(row.bh_q), pfmt(row.holm_p))
                      for row in slots.itertuples()]
    motion_intercept = slots.loc[slots.endpoint.eq("omnibus_12") & slots.analysis.eq("adjusted_intercept")]
    motion_significant = passed(motion_intercept, "bh_q")
    order = tables.rounds(5, "Transition_Order_Sensitivity", "pooled")
    verified = select_one(order, analysis="verified_scan_order", endpoint="omnibus_12")
    interval = select_one(order, analysis="scan_interval")
    d = tables.rounds(5, "M4_Dynamics_Paired_Effects", "pooled")
    d_rows = []
    for row in d.itertuples():
        scale = 100 if row.unit == "proportion" else 1
        unit = "百分点" if scale == 100 else row.unit
        d_rows.append((row.metric, unit, nfmt(scale * row.mean_diff, 3, signed=True),
                       ci(row.ci95_low, row.ci95_high, scale, digits=3), pfmt(row.round4_fdr_q)))
    joint = tables.rounds(5, "M4_Joint_Response_Analysis", "pooled").iloc[0]
    baseline = tables.rounds(5, "M4_Baseline_Adjusted_Models", "pooled")
    baseterms = baseline.loc[baseline.hypothesis]
    base_rows = [(row.model, row.term, nfmt(row.estimate, 4, signed=True), ci(row.ci95_low, row.ci95_high, digits=4),
                  pfmt(row.raw_p), pfmt(row.fdr_q), pfmt(row.holm_p)) for row in baseterms.itertuples()]
    return (
        "## Round 5 整体转移、M4 动力学与临床模型\n\n"
        "对 25 名患者的 12 条非对角路径计算 ON−OFF 向量，用整人向量符号置换和固定收缩协方差作 Wald 检验。"
        "\n\n"
        + r"$$W_\gamma=n\bar{\boldsymbol d}^{\top}\Sigma_\gamma^{-1}\bar{\boldsymbol d},\quad \Sigma_\gamma=(1-\gamma)\Sigma+\gamma\,\mathrm{tr}(\Sigma)I/12,\quad p=(b+1)/(B+1).$$"
        "\n\n"
        + f"预设收缩 {nfmt(omni.ridge, 2)} 的 $W$ 为 {nfmt(omni.wald_statistic, 2)}，"
        f"P={pfmt(omni.raw_p)}。原坐标的差值范数为 {nfmt(omni.vector_norm, 4)}"
        f"（95% CI {ci(omni.vector_norm_ci95_low, omni.vector_norm_ci95_high, digits=4)}），"
        f"标准化距离 {nfmt(omni.standardized_effect, 3)}"
        f"（95% CI {ci(omni.standardized_ci95_low, omni.standardized_ci95_high, digits=3)}）。"
        "固定收缩网格给出以下结果。"
        "\n\n" + table(("收缩", "Wald W", "原始 P"), shrunk)
        + f"\n\n主检验{'通过' if omni.raw_p < .05 else '未通过'}预设阈值。整体检验依赖 12 个分量的联合方向、幅度和协方差。"
        " [逐坐标及区间](../results/round5/Omnibus_Transition_Vector.csv)"
        " · [固定收缩敏感性](../results/round5/Omnibus_Transition_Sensitivity.csv)"
        " · [图 6](../figures/" + FIGURE_NAMES[5] + ")\n\n"
        "按每行平滑计数，使用固定 Helmert 基将四部分转为三个 ILR 坐标，再检验四行合并及各行的配对向量。"
        "\n\n"
        + r"$$\widetilde P_{ij}=(N_{ij}+0.5)/(\sum_j N_{ij}+2),\qquad \operatorname{ilr}(\widetilde{\boldsymbol P}_i)=H^\top\log\widetilde{\boldsymbol P}_i.$$"
        "\n\n" + table(("范围", "Wald W", "原始 P", "BH5 q", "Holm5 P"), ilr_summary)
        + f"\n\n{passed(ilr)}/5 个组成检验通过 BH5，{passed(ilr, 'holm_p')}/5 个通过 Holm5。组成分析涵盖每行四部分的相对比例，"
        "包括自环和零计数平滑，因此与原始 12 条非对角路径的 P0 检验涵盖的量不同。"
        " [ILR 全表](../results/round5/Transition_ILR_Results.csv)"
        " · [个体均值、Jeffreys 和 Aitchison 中心](../results/round5/Transition_ILR_Sensitivity.csv)\n\n"
        "在预设敏感性中分别以配对 FD、标准 DVARS 的差为协变量，报告固定质量窗和可核实扫描顺序的子集。"
        "\n\n"
        + r"$$\boldsymbol d_p=\boldsymbol\alpha+\boldsymbol\beta\,\Delta m_p+\boldsymbol\varepsilon_p,\quad m\in\{\mathrm{FD},\mathrm{stdDVARS}\}.$$"
        "\n\n"
        + table(("协变量", "端点", "参数", "估计", "95% CI", "P", "BH8 q", "Holm8 P"), motion_summary)
        + f"\n\n两个协变量校正的 12 维截距中，{motion_significant}/2 个通过运动敏感性 BH8。"
        f"顺序核实子集 {int(verified.n)} 对均为 ON 在先，向量范数 {nfmt(verified.effect, 4)}。"
        f"已知扫描间隔平均 {nfmt(interval.effect, 2)} 小时。原有设计中刺激条件与已核实扫描顺序共线，"
        "顺序子集反映限制样本后的描述性变化，刺激与顺序的独立影响不可估计。"
        " [FD/DVARS 全表](../results/round5/Transition_Motion_Sensitivity.csv)"
        " · [扫描顺序与间隔](../results/round5/Transition_Order_Sensitivity.csv)\n\n"
        "按原定义分解 M4 的持续时间、占用率、出现率，以及自环、进入、退出和退出后去向。"
        "\n\n"
        + r"$$\Delta C=\frac{O^{ON}+O^{OFF}}2\Delta D+\frac{D^{ON}+D^{OFF}}2\Delta O,\quad P_{\mathrm{exit}}=1-P_{44},\quad P^{exit}_{4j}=\frac{P_{4j}}{1-P_{44}}.$$"
        "\n\n" + table(("M4 指标", "单位", "ON−OFF 均值差", "95% CI", "引用 Round 4 q"), d_rows)
        + "\n\n覆盖率的对称分解在每名患者先计算两个乘积项，再对配对样本取均值。"
        "两项共同表征覆盖率差，单位换算使用每有效秒出现率。自环和区间可描述变化方向，"
        "逐路径家族校正依据 Round 4。"
        " [组均值](../results/round5/M4_Dynamics_Decomposition.csv)"
        " · [配对分解](../results/round5/M4_Dynamics_Paired_Effects.csv)"
        " · [三组进入退出对比](../results/round5/M4_Entry_Exit_Analysis.csv)\n\n"
        "把 M4 的 P44、P41 和 P34 变化同时回归历史运动总分绝对改善，并按冻结模型另以 ON 总分为因变量调整 OFF 基线。"
        "\n\n"
        + r"$$I_p=\alpha+\beta_{44}\Delta P_{44,p}+\beta_{41}\Delta P_{41,p}+\beta_{34}\Delta P_{34,p}+\epsilon_p,\quad S^{ON}_p=\alpha+\eta S^{OFF}_p+\boldsymbol\beta^\top\Delta\boldsymbol P_p+\epsilon_p.$$"
        "\n\n"
        + f"三路径联合模型 $R^2={nfmt(joint.r_squared, 3)}$，95% CI {ci(joint.ci95_low, joint.ci95_high, digits=3)}，"
        f"整人结局置换 P={pfmt(joint.raw_p)}。调整基线后 {passed(baseterms)}/7 个项通过 BH7。"
        "该模型为既往评分的探索性队列内分析，评分和影像的同期对应仍待核实。"
        "\n\n" + table(("模型", "待检项", "估计", "95% CI", "P", "BH7 q", "Holm7 P"), base_rows)
        + "\n\n[联合模型](../results/round5/M4_Joint_Response_Analysis.csv)"
        " · [基线调整](../results/round5/M4_Baseline_Adjusted_Models.csv)"
        " · [图 7](../figures/" + FIGURE_NAMES[6] + ")\n"
    )


def network_report(network, matching):
    ref = network["spatial"].loc[network["spatial"].fold_j.eq(0)]
    top = network["top_rois"]
    profiles = network["profiles"]
    keys = ["state", "category"]
    all_folds = network["spatial"].groupby("state").yeo7_squared_profile_pearson.agg(["min", "max"])
    rows = []
    for state in range(1, 5):
        a = select_one(ref, state=state)
        b = select_one(matching, state=state)
        old_rois = top.loc[top.fold.eq(0) & top.state.eq(state)].head(3).roi.tolist()
        new_rois = top.loc[top.fold.eq(-1) & top.state.eq(state)].head(3).roi.tolist()
        current = profiles.set_index(keys).loc[state].nlargest(2, "pooled_squared_share_among_yeo7")
        picked = "、".join(f"{category} {100 * row.pooled_squared_share_among_yeo7:.1f}%"
                          for category, row in current.iterrows())
        rows.append((f"M{state}", f"{a.absolute_spatial_pearson:.4f}", f"{b.bidirectional_margin:.4f}",
                     "通过" if b.qualified else "未通过",
                     f"{a.yeo7_squared_profile_pearson:.4f}",
                     f"{all_folds.loc[state, 'min']:.4f}–{all_folds.loc[state, 'max']:.4f}",
                     "、".join(old_rois), "、".join(new_rois), picked))
    return (
        "## 功能网络空间注释\n\n"
        "复用 V7 的 AAL78–Yeo7 体素比例矩阵，把每个 ROI 的绝对与平方权重分别分配到网络。"
        "\n\n"
        + r"$$w_n^{(p)}=\sum_{r=1}^{78}a_{rn}|T_r|^p,\quad s_n^{(p)}=w_n^{(p)}/\sum_{r=1}^{78}|T_r|^p,\quad p\in\{1,2\}.$$"
        "\n\n" + table(("状态", "对折 0 的空间 |r|", "双向差值", "门槛",
                          "对折 0 的 Yeo7 r", "对各折的 Yeo7 r 范围", "折 0 主要 ROI", "非五折主要 ROI",
                          "非五折网络占比前两位"), rows)
        + "\n\nYeo7 r 使用 Yeo 覆盖皮层内的平方权重组分。网络占比前两位按该覆盖域排序，"
        "跨模板比较同时保留全模板占比、未映射皮层和原各折范围。空间相关与网络权重均为描述性注释。"
        " [逐 ROI 及网络表](../results/Pooled_Network_Annotation.csv)"
        " · [网络跨方法对照](../results/Pooled_Network_Profile_Comparison.csv)"
        " · [逐折空间相关](../results/Pooled_Template_Spatial_Comparison.csv)"
        " · [图 1](../figures/" + FIGURE_NAMES[0] + ") · [图 2](../figures/" + FIGURE_NAMES[1] + ")\n"
    )


def critical_report(tables, network, matching, key):
    old, current = (paths(tables, kind) for kind in ("frozen", "pooled"))
    p = old.merge(current, on=["method", "from_state", "to_state", "contrast"], suffixes=("_old", "_new"),
                  validate="one_to_one")
    p["sign_agrees"] = np.sign(p.mean_diff_old).eq(np.sign(p.mean_diff_new)) & p.mean_diff_old.notna() & p.mean_diff_new.notna()
    p["estimable"] = p.mean_diff_old.notna() & p.mean_diff_new.notna()
    path_rows = [(name, int(rows.sign_agrees.sum()), int(rows.estimable.sum()))
                 for name, rows in p.groupby("method", sort=False)]
    vectors = [tables.rounds(5, "Omnibus_Transition_Vector", kind).set_index("edge").mean_difference
               for kind in ("frozen", "pooled")]
    x, y = vectors[0].align(vectors[1])
    norm_product = np.linalg.norm(x) * np.linalg.norm(y)
    cosine = float(x @ y / norm_product) if norm_product else np.nan
    draws = [tables.rounds(5, "Omnibus_Transition_Sensitivity", kind) for kind in ("frozen", "pooled")]
    joints = [tables.rounds(5, "M4_Joint_Response_Analysis", kind).iloc[0] for kind in ("frozen", "pooled")]
    baselines = [tables.rounds(5, "M4_Baseline_Adjusted_Models", kind) for kind in ("frozen", "pooled")]
    comparisons = load_highlights(tables)
    before, after = [comparisons[kind] for kind in ("frozen", "pooled")]
    comparison_rows = key.set_index("关键结果")
    m2_summary = comparison_rows.loc["M2 Duration ON−OFF", "解释"]
    m4_summary = (
        "M4 OFF−HC、M4 ON−OFF 持续时间与 M4 ON−OFF Coverage 在两种训练中均呈同向，"
        "且沿用对应家族后均通过 0.05。"
        if all("方向一致" in comparison_rows.loc[name, "解释"] and "均通过同一" in comparison_rows.loc[name, "解释"]
               for name in ("M4 Duration OFF−HC", "M4 Duration ON−OFF", "M4 Coverage ON−OFF"))
        else "M4 持续时间和 Coverage 的对应改变详见关键结果表。"
    )
    checks = p.loc[p.fdr_q_new.lt(.05) | p.holm_p_new.lt(.05)]
    edge_text = "".join(
        f"{row.method} {row.from_state}→{row.to_state} {row.contrast} 在五折为 "
        f"{nfmt(100*row.mean_diff_old, 2, signed=True)} 个百分点"
        f"（95% CI {ci(row.ci95_low_old, row.ci95_high_old, 100)}，BH36 q={pfmt(row.fdr_q_old)}），"
        f"非五折为 {nfmt(100*row.mean_diff_new, 2, signed=True)} 个百分点"
        f"（95% CI {ci(row.ci95_low_new, row.ci95_high_new, 100)}，BH36 q={pfmt(row.fdr_q_new)}）。"
        for row in checks.itertuples()
    )
    transition_sensitive = (before["omnibus"].raw_p < .05) != (after["omnibus"].raw_p < .05)
    y_stability = network["spatial"].loc[network["spatial"].fold_j.ne(0)]
    weakest = y_stability.loc[y_stability.yeo7_squared_profile_pearson.idxmin()]
    says = (
        f"{int(matching.qualified.sum())}/4 个状态通过折 0 空间匹配门槛。"
        f"跨其他冻结折的非五折 Yeo7 组成最弱对应为 M{int(weakest.state)} 与折 {int(weakest.fold_j)}"
        f"（r={weakest.yeo7_squared_profile_pearson:.3f}），应连同冻结折间变异解释。"
    )
    return (
        "# 冻结五折与非五折 A3 的批判性对照\n\n"
        f"冻结提交 {FROZEN}。两个方案读取同一批 40 名受试者的 65 次扫描，"
        "并使用同一共同有效窗。共享模板训练包含所有接受评估的受试者及扫描，"
        "所以非五折是同队列方法敏感性分析。"
        f" [冻结总报告]({FROZEN_SUMMARY}) · [全量对照表](../results/A3_FiveFold_vs_Pooled_Comparison.csv)\n\n"
        + table(tuple(key.columns), key.itertuples(index=False, name=None))
        + "\n\n## 空间定义和效应稳定性\n\n"
        + says + "比较 P 或方向前先检查对应门槛。同队列两次估计的区间反映固定模板时的重采样波动，"
        "区间重叠描述精度与相邻量级。  [空间匹配表](../results/Pooled_Template_Matching.csv)"
        " · [网络注释跨折表](../results/Pooled_Template_Spatial_Comparison.csv)\n\n"
        + m4_summary
        + f"M4 到 HC 的配对距离改善{comparison_rows.loc['M4 向 HC 靠近', '解释']}。M2 ON−OFF 时长{m2_summary}。"
        " [四态指标](../results/Scalar_Group_Comparisons.csv)"
        " · [HC 距离定义及数值](Pooled_No5Fold_Results.md)\n\n"
        "## 整体转移和路径\n\n"
        + f"两套 12 维平均配对变化向量的余弦相似度为 {nfmt(cosine, 3)}。"
        f"固定收缩网格上，冻结五折 P 范围 {pfmt(draws[0].raw_p.min())}–{pfmt(draws[0].raw_p.max())}，"
        f"非五折 P 范围 {pfmt(draws[1].raw_p.min())}–{pfmt(draws[1].raw_p.max())}。"
        f"{family_statement(before['omnibus'].raw_p < .05, after['omnibus'].raw_p < .05)}。"
        + ("原整体转移检验的阈值结论对训练设计敏感。" if transition_sensitive else "")
        +
        "逐路径时，方向一致与通过家族校正是分别判断的。"
        "\n\n" + table(("转移分母", "估计同向的路径对比", "两方案均可估计的路径对比"), path_rows)
        + "\n\n" + edge_text
        + "逐路径取得校正支持须按原分母和对比解释，整向量检验与单路径检验针对不同假设。"
        "扫描顺序已核实的 24 对均为 ON 在先，顺序与刺激的独立影响仍不可识别。"
        " [原始整体向量](../results/round5/Omnibus_Transition_Vector.csv)"
        " · [逐路径对比](../results/round4/Transition_Group_Comparisons.csv)"
        + "\n\n## 临床与网络证据\n\n"
        + f"转移与历史减分的 BH80，两法各有 {passed(before['clinical'])}/80 和 {passed(after['clinical'])}/80 项通过。"
        f"M4 三路径联合模型五折与非五折的 $R^2$ 为 {nfmt(joints[0].r_squared, 3)} 与 {nfmt(joints[1].r_squared, 3)}，"
        f"P 分别为 {pfmt(joints[0].raw_p)} 与 {pfmt(joints[1].raw_p)}。"
        f"调整基线的 BH7 分别有 {passed(baselines[0])}/7 与 {passed(baselines[1])}/7 项通过。"
        f"联合模型{family_statement(joints[0].raw_p < .05, joints[1].raw_p < .05)}。"
        "历史评分与影像同期性待核实，且同队列关联的外部效度待评估。"
        "Yeo7 空间注释比较的是权重组成与主要脑区，推断范围限于描述所用模板的空间分布。"
        " [临床模型](../results/round5/M4_Joint_Response_Analysis.csv)"
        " · [基线调整表](../results/round5/M4_Baseline_Adjusted_Models.csv)"
        " · [网络注释](../results/Pooled_Network_Profile_Comparison.csv)\n"
    )


def recommendation(key):
    items = key.set_index("关键结果")
    summary = (f"M2 时长{items.loc['M2 Duration ON−OFF', '解释']}。"
               f"整体转移方面，{items.loc['12 维整体转移', '解释']}。")
    return (
        "# 最终建议\n\n"
        "**保留受试者分组的五折 A3 作为主分析，将全队列共享模板设为预设的同队列敏感性对照。**\n\n"
        "五折按人留出，同一患者的 ON/OFF 共享留出折，每趟模板学习只纳入训练折受试者。"
        "这使所有评价扫描均采用未用本人的数据训练的模板。非五折训练包含全部被评价扫描，"
        "可以直接检查共享模板下状态结构和动力学效应的变化。两套设计的外部效度均需独立队列评估。\n\n"
        "正文可从通过空间门槛的状态出发，同时列出 M4 关键平均差及其区间、"
        "原始 P 和各自家族校正值。"
        + summary +
        "将单路径、ILR、头动和联合临床模型限定在原有的检验家族与探索语境，"
        "保留各方案的估计及区间。临床模型的外部验证需要独立受试者和更完整的评分时序。\n\n"
        "[新旧关键结果与限制](FiveFold_vs_No5Fold_Critical_Comparison.md)"
        " · [完整对照 CSV](../results/A3_FiveFold_vs_Pooled_Comparison.csv)"
        " · [实验方法](Pooled_No5Fold_Methods.md)\n"
    )


def build_reports(tables, network, matching):
    path = tables.experiment / "reports"
    path.mkdir(exist_ok=True)
    key = highlights(tables, network, matching)
    write_csv(key, tables.experiment / "results" / "A3_Key_Results.csv")
    methods_link = "[非五折方法](Pooled_No5Fold_Methods.md) · [冻结五折总报告](" + FROZEN_SUMMARY + ")"
    sections = [
        "# 全队列共享模板下的 A3 结果\n\n"
        "使用 15 次 HC、25 次 PD-ON 与 25 次 PD-OFF 扫描联合训练一套模板，再评价全部 65 次扫描。"
        "所有接受评估的受试者及扫描均进入模板训练。这是同队列方法敏感性分析。"
        "图表为组层级或模板空间汇总，原始 210 TR 时间轴的序列及个体特征留在本地。"
        f" {methods_link}\n",
        scalar_report(tables), references_report(tables), coverage_report(tables),
        transitions_report(tables), round_five_report(tables), network_report(network, matching),
    ]
    contents = {
        "Pooled_No5Fold_Results.md": "\n".join(sections),
        "FiveFold_vs_No5Fold_Critical_Comparison.md": critical_report(tables, network, matching, key),
        "Final_Recommendation.md": recommendation(key),
    }
    for filename, content in contents.items():
        (path / filename).write_text(content, encoding="utf-8", newline="\n")
