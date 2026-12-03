"""Write the public aggregate interpretation of behavioral tests."""

import numpy as np

from window_behavior_inputs import ENDPOINTS, PRIVATE, RUN


CN = dict(total="人工运动总分", motor_total="人工运动总分", rigidity="强直", bradykinesia="运动徐缓",
          tremor="震颤", gait_balance="步态与平衡三项")
FAMILIES = dict(clinical_paired="临床 OFF−ON 配对", duration_paired="四态持续时间 ON−OFF 配对",
                duration_absolute="Δ持续时间 × 绝对减分", off_duration_symptom="OFF 持续时间 × OFF 症状水平",
                coverage_rate="Δ占用率 × 改善率",coverage_absolute_same_rate_cases="Δ占用率 × 同病例绝对减分",
                transition_absolute="Δ转移概率 × 绝对减分",transition_rate="Δ转移概率 × 改善率",
                three_paths_joint="三路径联合解释运动总分改善",baseline_adjusted="基线调整后的路径效应")


def fmt(x):
    return f"{x:.4g}" if np.isfinite(x) else "NA"


def write_report(facts,summary,clinical,dur,cov,off,transition,joint,adj):
    lines = [
        "# 105 师姐有效片段的临床与微状态复核",
        "",
        "主分析使用 25 名 STN 患者的历史运动评估。每名患者贡献一对扫描。下列关联对应重训五折 A3 编号后的影像特征。评分较高表示运动损害较重，改善量取 OFF 分数减 ON 分数，影像变化取 ON 减 OFF。",
        "",
        "## 身份、评分与访视",
        "",
        f"作者 105 输入名册、两端影像编号、临床源工作表行和归档人工总分吻合 {facts['exact_author_totals']}/50 次。核验原始评分工作簿与交叉核对工作簿，两表 {facts['original_item_comparisons']}/54 条 STN 记录的 33 个人工条目逐项相符。按研究编号、身份、DBS 条件和药物状态核对影像配对。两表对照文件与早期 V8 存档收据的字节哈希不同，现版本已逐项重验。人工运动总分由 33 项重算，正式量表版本待核实。",
        "",
        "日期不限制主分析含 25 对，历史日期核实子集含 22 对。逐次重查评估日和采集日，21 对两端均有同日证据，0 对有两端均同期访视的原始凭证。24 对可核实先 ON 后 OFF，1 对顺序未知。6 名患者震颤 OFF 为零，震颤改善率只使用其余 19 人。绝对改善量仍可使用这 6 名患者。15 名 HC 中找到可追溯运动评分 0 份，因此 HC 评分记缺失。HC 仅用于影像参照。",
        "",
        "## 临床配对变化",
        "",
        "|评分|OFF 均值|ON 均值|平均改善（分）|改善量 95% 区间|BH5 q|",
        "|---|---:|---:|---:|---:|---:|",
    ]
    for r in clinical.itertuples():
        lines.append(f"|{CN[r.endpoint]}|{r.off_mean:.2f}|{r.on_mean:.2f}|{r.mean_change:.2f}|"
                     f"{r.ci95_low:.2f} 至 {r.ci95_high:.2f}|{fmt(r.fdr_q)}|")
    lines.extend(["", "五项评分的配对比较、症状改善/持平/变差人数和人工条目对总分改善的加和复核均沿用原始评分。"
                  "配对图展示均值及组内四分位区间。公开散点图展示每个分组内至少五人的均值，完整逐人图另存本地私有目录。",
                  "", "![临床配对](../figures/Behavior_Clinical_Paired_Changes.png)", "",
                  "## 主分析和原窗口对照", "",
                  "|检验家族|校正范围|新窗口通过数|新窗口最小 q|原窗口通过数|原窗口最小 q|",
                  "|---|---:|---:|---:|---:|---:|"])
    for r in summary.loc[summary["sample"].eq("main")].itertuples():
        lines.append(f"|{FAMILIES[r.family]}|{r.slots}|{r.passed_bh}|{fmt(r.min_fdr_q)}|"
                     f"{int(r.previous_passed_bh) if np.isfinite(r.previous_passed_bh) else 'NA'}|{fmt(r.previous_min_fdr_q)}|")
    datasets=[("持续时间变化与绝对减分",dur,"behavior"),("OFF持续时间与OFF症状",off,"score"),
              ("占用率变化与改善率",cov.loc[cov.analysis.eq("rate")],"clinical_endpoint"),
              ("占用率变化与相同病例的绝对减分",cov.loc[cov.analysis.eq("absolute_same_cases")],"clinical_endpoint"),
              ("转移概率变化与绝对减分",transition.loc[transition.scale.eq("absolute")],"clinical_endpoint"),
              ("转移概率变化与改善率",transition.loc[transition.scale.eq("rate")],"clinical_endpoint")]
    supported = []
    for name,data,endpoint in datasets:
        selected = data.loc[data["sample"].eq("main") & data.fdr_q.lt(.05)]
        for _,r in selected.iterrows():
            state = r["state"] if "state" in r else f"{r['from_state']}→{r['to_state']}"
            supported.append(f"- {name}，{state} 与{CN[r[endpoint]]}，ρ={fmt(r.rho)}，P={fmt(r.raw_p)}，q={fmt(r.fdr_q)}。")
    lines.append("")
    if supported:
        lines.extend(["按各自完整家族通过校正的行为—影像秩相关如下。","",*supported,""])
    else:
        lines.extend(["四态持续时间、占用率和完整转移矩阵与运动改善的主分析，以及 OFF 患者内持续时间与症状严重程度的主分析，均未取得通过各自 BH 校正的关联证据。",""])
    marked=transition.loc[transition["sample"].eq("main") & transition.fdr_q.lt(.05)]
    for m in marked.itertuples():
        checked=transition.loc[transition.from_state.eq(m.from_state) & transition.to_state.eq(m.to_state)
                               & transition.scale.eq(m.scale) & transition.clinical_endpoint.eq(m.clinical_endpoint)].set_index("sample")
        date,fd=checked.loc["date_verified"],checked.loc["fd_s1"]
        lines.extend([f"{m.from_state}→{m.to_state} 与{CN[m.clinical_endpoint]}{'改善率' if m.scale=='rate' else '绝对减分'}在旧窗口的 ρ={fmt(m.previous_rho)}、BH80 q={fmt(m.previous_fdr_q)}。"
                      f"本轮日期核实子集 n={int(date.n_pairs)}、ρ={fmt(date.rho)}、q={fmt(date.fdr_q)}。"
                      f"固定 FD 窗 n={int(fd.n_pairs)}、ρ={fmt(fd.rho)}、P={fmt(fd.raw_p)}、q={fmt(fd.fdr_q)}。"
                      "这一结果取决于时间窗和质量口径，属于同一队列中的探索性发现。","",
                      f"![候选转移关联的主窗口和两个敏感性窗口](../figures/Behavior_{m.from_state}_{m.to_state}_{m.clinical_endpoint}_{m.scale}.png)",""])
    j=joint.loc[joint["sample"].eq("main")].iloc[0]
    b=adj.loc[adj["sample"].eq("main") & adj.hypothesis]
    lines.extend([f"预定的 M4→M4、M4→M1 和 M3→M4 三个概率变化联合解释运动总分减分，样本内 R²={fmt(j.r_squared)}，"
                  f"完整患者置换 P={fmt(j.raw_p)}。在加入 OFF 总分预测 ON 总分的模型中，7 项预定路径检验有 {int(b.fdr_q.lt(.05).sum())} 项通过 BH，"
                  f"{int(b.holm_p.lt(.05).sum())} 项通过 Holm。这些均为同一队列的探索性关联。",
                  "","![时长变化与运动改善](../figures/Behavior_Duration_Motor_Associations.png)",
                  "","![占用率与运动改善](../figures/Behavior_Coverage_Correlations.png)",
                  "","## 日期和质量敏感性","",
                  "日期列使用既有日期核实子集，FD 列使用同一批 ROI 时序与固定头动删帧重新解码所得标签。主、日期和 FD 结果分别校正。下表各格依次给出通过数、预定家族大小和最小 q。",
                  "","|检验家族|主分析|日期子集|FD 窗|","|---|---:|---:|---:|"])
    for family in FAMILIES:
        sub=summary.loc[summary.family.eq(family)].set_index("sample")
        if len(sub)!=3:
            continue
        cells=[f"{int(sub.at[s,'passed_bh'])}/{int(sub.at[s,'slots'])}，{fmt(sub.at[s,'min_fdr_q'])}"
               for s in ("main","date_verified","fd_s1")]
        lines.append("|"+FAMILIES[family]+"|"+"|".join(cells)+"|")
    lines.extend(["",
                  "原方案规定了持续时间与临床的日期及 FD 复核。占用率、完整转移关联与三路径临床模型的日期及 FD 重复在本轮作为补充核对。每个家族保留原定检验数，无法估计的槽在校正分母中按 P=1 占位。"
                  "占用率的绝对减分关联与改善率使用同一批可算改善率的病例。转移概率的绝对减分使用所有可算绝对差的病例，因此震颤可用人数随指标定义而异。",
                  "","[检验清单](../results/Behavior_Family_Registry.csv) · [全家族结果](../results/Behavior_Family_Summary.csv) · "
                  "[持续时间关联](../results/Behavior_Duration_Motor.csv) · [OFF 症状关联](../results/Behavior_OFF_Symptom_Duration.csv) · "
                  "[占用率关联](../results/Behavior_Coverage_Motor.csv) · [完整转移关联](../results/Behavior_Transition_Motor.csv) · "
                  "[基线调整模型](../results/Behavior_M4_Baseline_Adjusted.csv)","",
                  "使用实验目录下的脚本运行临床分析。", "", "```powershell",
                  "python -B -X utf8 scripts/window_behavior.py", "```",""])
    target=RUN / "reports/Behavior_Audit.md"
    target.parent.mkdir(parents=True,exist_ok=True)
    target.write_text("\n".join(lines), encoding="utf-8", newline="\n")
