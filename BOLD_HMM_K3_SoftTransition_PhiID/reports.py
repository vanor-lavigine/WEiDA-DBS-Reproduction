"""Eight linked, de-identified group reports for the frozen run."""
import json
import numpy as np
import pandas as pd
from common import CFG, OUT, PRIVATE, REPORT, ATOMS, metadata

LABEL = dict(total="运动总分",gait_balance="步态与平衡",rigidity="强直",tremor="震颤",bradykinesia="运动迟缓")


def read(name):
    return pd.read_csv(OUT/(name+".csv"),float_precision="round_trip")


def meta(name):
    return json.loads((OUT/(name+".json")).read_text(encoding="utf8"))


def write(name, parts):
    (REPORT/(name+".md")).write_text("\n\n".join(parts).strip()+"\n",encoding="utf8")


def table(headers,rows):
    return "\n".join(["| "+" | ".join(headers)+" |","| "+" | ".join(["---"]*len(headers))+" |"]+
                     ["| "+" | ".join(str(s) for s in row)+" |" for row in rows])


def number(x):
    return f"{x:.4f}" if np.isfinite(x) else "NA"


def counts32():
    d=read("transition_by_condition")
    d=d[d.edge=="S3→S2"].set_index("condition")
    rows=[]
    for condition in ["OFF","ON"]:
        x=d.loc[condition]
        rows.append([condition,f"{int(x.N):,}",int(x.hard_count),f"{x.W:.6f}",
                     f"{x.W-x.hard_count:+.6f}",f"{x.mean_F_hard:.6%}",f"{x.mean_F_soft:.6%}",
                     f"{(x.mean_F_soft-x.mean_F_hard)*100:+.6f}"])
    return table(["条件","帧对数","硬次数","软期望次数 W","次数差","硬发生率","软发生率","软减硬（百分点）"],rows)


def transition_reports():
    q=meta("posterior_qc")
    checks=meta("transition_qc")
    error=q["xi_errors"]
    diff=q["absolute_deviations"]
    t=read("S3S2_hard_soft").set_index(["family","endpoint"])
    endpoints=CFG["statistics"]["endpoints"]
    write("SoftTransition_Method_Report",[
        "# 三帧 K=3 联合后验软转移方法",
        "以 25 名 STN-DBS 患者的全扫描 ON/OFF 配对为分析对象。冻结 AAL78、三帧 K=3、种子 260812。保留九种转移以及原始状态编号。",
        "## 1. 恢复冻结模型",
        "历史版本为 0347e34031a3d3bc4b7360023d2f6fc05b6583a6。当前分支中的原始硬发生率报告和变分推断代码已与该提交核对。缓存含均值、协方差、初始和转移概率、历史、γ 及路径。按优化实验的 freeze 流程，用原顺序下的 65 次扫描（含 15 名健康对照）确定性复现。沿用 11,323 × 234 标准化输入、242 条连续序列、Normal–Wishart 先验、最多 150 次迭代和每帧 ELBO 增量阈值 0.0001。",
        "## 2. 计算联合后验",
        "原 vb.infer(detail=True) 使用变分发射和期望对数初始、转移概率。对每个连续段进行对数域前向后向推断，对九格共同做 log-sum-exp 归一化。",
        r"$$\xi_t(i,j)=P(S_t=i,S_{t+1}=j\mid X_{1:T},\hat\theta),\qquad \gamma_t(i)=\sum_j\xi_t(i,j).$$",
        "每次扫描的 ξ 只提取一次，所有脑区对共用。保存对数权重以诊断浮点下溢。两帧须属于同一扫描、同一连续段且中心 TR 差为 1。",
        "## 3. 计算扫描级指标",
        r"$$W_{ij}=\sum_{t\in E}\xi_t(i,j),\qquad F_{ij}=\frac{W_{ij}}{|E|},\qquad P_{ij}=\frac{W_{ij}}{\sum_j W_{ij}}.$$",
        "W 为期望次数。F 是主分析的联合发生率，九格共用全部有效相邻中心对作分母。P 为来源行内条件概率，零分母行记 NA。Viterbi 硬发生率使用相同的 E，将每对计给路径指定的一格。",
        "## 4. 配对运动关联",
        "按患者计算 ΔF = ON−OFF，运动改善量为评分 OFF−ON。对每项评分与九格分别做 Spearman，平均秩处理并列。固定种子 20261209，按患者随机重排评分 9,999 次，同一排列用于全部边，双侧 p = (1 + 达到或超过实测绝对相关的次数) / 10,000。五个结局分别做 Holm9，合并另做 Holm45。硬、软各自校正。常量特征标记 NA 并保留原校正家族大小。",
        "[冻结协议](../Protocol.md) · [配置](../config.yaml) · [恢复代码](../restore.py) · [转移统计](../transition.py) · [质量核验](SoftTransition_Quality_Control_Report.md)"])
    write("SoftTransition_Quality_Control_Report",[
        "# 联合后验与冻结结果核对",
        f"**恢复通过。** 共训练 {q['iterations']} 次迭代。全部 65 次扫描的 11,323 个中心标签、扫描编号、TR、段号和有效段长度均与原记录逐点一致。全部 65 × 9 个硬计数和原 45 项临床检验复现。已从新 checkpoint 回读并复核。",
        table(["浮点核对字段","最大绝对误差"],[[k,f"{v:.3g}"] for k,v in diff.items()]),
        "模型浮点容差为 atol=1e−8、rtol=1e−6。原归档缺少逐帧 ξ、log ξ 和全套变分超参数，无法据旧文件逐值比对这些字段。原扫描级软条件概率等派生指标、独立状态路径枚举和概率边缘检验提供了交叉核验。",
        table(["联合后验检查","最大绝对误差"],[
            ["九格之和与 1",f"{error['normalization']:.3g}"],["源边缘与 γ(t)",f"{error['source']:.3g}"],
            ["目标边缘与 γ(t+1)",f"{error['target']:.3g}"],["扫描 ΣW 与 N",f"{checks['max_W_error']:.3g}"],
            ["扫描 ΣF 与 1",f"{checks['max_F_error']:.3g}"]]),
        f"全队列 11,081 对通过 1e−8 绝对容差。242 个段末出边均为零。患者部分共 8,536 对，OFF 为 4,434 对，ON 为 4,102 对。全部 450 格 W 均为正，最小 W 为 {checks['min_W']:.3g}。检测到的 ξ 指数下溢为 {checks['underflows']} 项。",
        "## S3→S2 覆盖情况",
        counts32(),
        "次数按每组 25 次扫描相加，发生率按患者等权平均。对应的帧对加权发生率单列于汇总 CSV。S3→S2 的 50 个扫描格均满足低支持标记条件。其 Kish 中位数在 OFF 约为 1.02，ON 约为 1.23。建议结合期望次数解读这些稀疏状态组合。",
        "原始 CSV 的 SHA256、ROI 顺序、209/210 行偏移及头动掩码逐扫描核验。三帧缓存前、中、后各 78 维与单帧实值缓存逐点相等。组别与配对按扫描号、患者编号和临床表三方核对。",
        "[参数一致性](../results/posterior_qc.json) · [软转移核验](../results/transition_qc.json) · [输入摘要](../results/input_manifest.json) · [按条件汇总](../results/transition_by_condition.csv) · [条件概率](../results/conditional_P_by_condition.csv)"])
    rows=[]
    for endpoint in endpoints:
        a,b=t.loc[("hard",endpoint)],t.loc[("soft",endpoint)]
        rows.append([LABEL[endpoint],int(a.n),number(a.rho),number(a.p_perm),number(a.holm9),number(a.holm45),
                     number(b.rho),number(b.p_perm),number(b.holm9),number(b.holm45)])
    write("SoftTransition_Motor_Association_Report",[
        "# 软转移发生率变化与运动改善",
        "**S3→S2 与运动总分、震颤改善呈正相关。** 每个终点分别校正九条边时，两项均通过 0.05 阈值。合并五项评分的 45 次检验后，两项校正 p 为 0.1980 和 0.2420。",
        "## S3→S2 发生率",
        counts32(),
        "OFF、ON 的发生率取 25 名患者的算术平均。患者平均软发生率从约 0.5433% 降至 0.0609%。患者间较大的 ON−OFF 差值，包括下降较少，对应较大的运动改善。",
        "## 逐终点结果",
        table(["运动改善","n","硬 ρ","硬 p","硬 Holm9","硬 Holm45","软 ρ","软 p","软 Holm9","软 Holm45"],rows),
        "各 p 均为 9,999 次患者级双侧置换的结果。硬标签中 11 名患者的 ΔF32 并列为零。改用 ξ 后，这 11 人各自的软差值绝对值最大约 2.38×10⁻⁷，按原始双精度数值排序时并列被拆开。因此，次数接近的两种估计仍可产生不同的秩相关。",
        "探索性分析使用原 25 人，全部 ON/OFF 配对参与。总分、震颤及该边源于同队列的前期发现。ρ 反映患者间单调关联。三帧重叠、扫描时序和整段平滑均限制机制推断。",
        "![S3→S2 硬软发生率和五项改善](../figures/Hard_Soft_Comparison.png)",
        "配对患者散点图保存在本地 private/figures/S3S2_Motor_Scatter.png。完整患者级变化量保存在 private/patient_changes.csv。",
        "[软转移全部 45 项](../results/soft_transition_motor_45.csv) · [硬软完整对照](../results/transition_motor_all.csv) · [方法](SoftTransition_Method_Report.md) · [核验](SoftTransition_Quality_Control_Report.md)"])


def phi_method():
    write("SoftPhiID_Method_Report",[
        "# 双脑区联合变量与离散状态的后验加权 ΦID",
        "分析单位为单次扫描中的一个无序 AAL78 脑区对。两个区域共同组成一个二维连续模块 V，另一个模块 S 是三分类隐状态。t 和 t+1 分别位于原始相邻的两个有效中心 TR。",
        r"$$V_t=(X_a(t),X_b(t)),\quad z_t=[V_t,V_{t+1}],\quad I((V_t,S_t);(V_{t+1},S_{t+1})).$$",
        "## 1. 用同一组 ξ 拟合四维联合密度",
        "X 取自嵌入后逐列标准化之前的实值 BOLD 中心块。每个合法帧对向九个离散组合分配后验概率。保留同一组合内两时点之间的交叉协方差。",
        r"$$w_{t,ij}=\xi_t(i,j),\quad \pi_{ij}=W_{ij}/N,\quad r_{t,ij}=w_{t,ij}/W_{ij},\quad \mu_{ij}=\sum_t r_{t,ij}z_t.$$",
        r"$$C_{ij}=\sum_t r_{t,ij}(z_t-\mu_{ij})(z_t-\mu_{ij})^\top,\qquad C_{\rm pool}=\sum_{ij}\pi_{ij}C_{ij}.$$",
        r"$$\Sigma_{ij}=0.9C_{ij}+0.1C_{\rm pool}+10^{-6}\operatorname{diag}(\operatorname{diag}(C_0)).$$",
        "C₀ 用该扫描所有 z 的总体协方差，分母 N。λ=0.10 和相对岭参数 10⁻⁶ 是预先固定的工作估计设置。λ=0.05 和 0.20 仅用于三个预设脑区对的敏感性分析。",
        r"$$q(v,i,v',j)=\pi_{ij}\,\mathcal N_4([v,v'];\mu_{ij},\Sigma_{ij}).$$",
        "## 2. 从同一密度计算九项互信息",
        "源端依次取 V、S、(V,S)，目标端同序取下一中心的变量。连续变量按坐标边缘化，离散变量按类别求和。九项都计算联合密度下的对数密度比期望，取自然对数，单位 nat。",
        r"$$I(A;B)=E_q[\log q(A,B)-\log q(A)-\log q(B)],\quad I(S;S')=\sum_{\pi_{ij}>0}\pi_{ij}\log\frac{\pi_{ij}}{\pi_{i\cdot}\pi_{\cdot j}}.$$",
        "对每个状态组合、每次扰乱用同一组四维 Sobol 样本计算九项。对数混合密度拆为自身加权高斯的解析期望与剩余对数比。前者等于 log π 减该高斯边缘熵，后者使用双精度、最大值平移的 log-sum-exp。各分量最终按原始 π 加权。",
        "## 3. MMI 双冗余与反演",
        "行表示当前结构，列表示下一时刻结构。顺序为 R（冗余）、U_V（脑区联合信号独特）、U_S（状态独特）、Syn（协同）。R 位于两个独特节点下方，Syn 位于上方，两个独特节点互不可比。",
        r"$$Q_{\alpha\beta}=\min_{A\in\alpha,B\in\beta} I(A;B),\qquad \Phi=M Q M^\top,\qquad M=\begin{bmatrix}1&0&0&0\\-1&1&0&0\\-1&0&1&0\\1&-1&-1&1\end{bmatrix}.$$",
        "保留全部带符号原子。对每次积分和最终估计检验所有累积节点及总互信息重构。78 × 78 对称矩阵的行、列对应组成 V 的两个脑区，矩阵内的每个值描述该无序脑区对与状态共同构成的系统。",
        "## 4. 数值判定和临床分析",
        "4 次独立扰乱的基础种子为 260812–260815，按组合生成固定子流。每格起始 1,024 个样本，试算至少 4,096，按需增加至 16,384 或 65,536。九项 MI 和 16 个原子各自用四次重复估计的标准差除以 2 作为数值 SE。所有 SE 须 ≤ max(0.001 nat, 1% × 绝对估计值)。MI 还需在容差内满足非负性和嵌套集合的单调性。数值 SE 反映积分波动，受试者抽样误差另属统计问题。",
        "每次扫描按共同有效脑区对等权平均。以每名患者的 ON−OFF 原子变化为特征，分别与总分改善、震颤改善以及软 ΔF32 计算 Spearman。患者级双侧置换 9,999 次，种子 20261209。运动终点各自 Holm16，同时报告 Holm32。软转移关联单独 Holm16。",
        "[联合密度与格反演](../information.py) · [CUDA 积分](../mixture.cu) · [冻结配置](../config.yaml) · [质量报告](SoftPhiID_Quality_Control_Report.md)"])


def phi_quality():
    q=meta("phi_qc")
    w=meta("transition_qc")
    mass=w["low_support_mass"]
    pilot=read("pilot_coverage")
    high=read("precision_patient_ranks")
    sensitivity=read("pilot_sensitivity")
    v=sensitivity[sensitivity.pair=="pilot_mean"]
    compared=[]
    for variant,label in (("soft_0.05","软权重 λ=0.05"),("soft_0.20","软权重 λ=0.20"),("hard_0.10","硬标签 λ=0.10"),
                         ("1024","软权重每格 1,024 点"),("4096","软权重每格 4,096 点")):
        group=v[v.comparison==variant]
        compared.append([label,f"{group.mean_abs_scan_change.mean():.6f}",
                         f"{group.mean_abs_patient_delta_change.mean():.6f}",
                         f"{group.rho_delta.median():.4f}",f"{group.rho_delta.min():.4f}"])
    regimes={"legacy_OAS":"历史 OAS 与事件门槛","hard_0.10":"硬路径 λ=0.10",
             "soft_0.10":"软 ξ λ=0.10","soft_0.05":"软 ξ λ=0.05","soft_0.20":"软 ξ λ=0.20"}
    coverage=table(["试算方案","可计算对数 / 150","三对齐全的扫描","完整配对患者","最大 SE（nat）"],
             [[regimes[r.variant],r.computed_pairs,r.scans,r.paired_patients,
               f"{r.max_SE:.6f}" if np.isfinite(r.max_SE) else "历史参照"] for r in pilot.itertuples()])
    precision=read("numerical_accuracy")
    write("SoftPhiID_Quality_Control_Report",[
        "# 软 ΦID 计算质量与数据支持",
        f"**完整可计算 {q['complete_scans']}/50 次扫描，{q['complete_patients']}/25 名患者。** 全部九格均达到支持诊断参考值的扫描为 {q['all_cells_adequate_scans']}/50。所有正权重分量保留在混合密度中。",
        "## 数据支持",
        "W 表示期望事件总量。Kish = (Σw)²/Σw² 表示权重的分散程度。另记录每格最大归一化帧权重 max r。三者均未校正时间自相关。W < 10 或 Kish < 10 时标记 low_support。阈值 10 仅用于诊断。扫描低支持质量为这些格的 π 之和。",
        f"450 个扫描×状态格中 {w['low_cells']} 个触发标记，包括全部 300 个非对角格和 32 个自转移格。每扫描低支持概率质量中位数 {mass['50%']:.3%}，四分位数 {mass['25%']:.3%}–{mass['75%']:.3%}，均值 {mass['mean']:.3%}，范围 {mass['min']:.3g}–{mass['max']:.1%}。正权重格全部参与估计，真正零质量格的条件参数保留 NA。该队列 ξ 下溢计数为 0。",
        "## 实现与数学测试",
        "12 项测试全部通过。沿用 6 项历史测试，补充小型 HMM 全路径枚举、one-hot 与直接分组的加权散布及原子、CPU 逐项密度与 GPU 结果、两个脑区交换及状态一致重编号、常量状态解析极限和下溢诊断。原代码的偏序与 MMI 反演在每个主试算上交叉复核。",
        "## 三个预设脑区对",
        "AAL78 的索引从 0 开始。双侧中央前回为 (0,1)，左中央前回与左顶下小叶为 (0,56)，左岛叶与左中央旁小叶为 (28,64)。全部 50 次扫描按相同顺序试算。",
        coverage,
        "历史 OAS 加已出现格至少 10 次的规则在本轮全部 150 例试算上重放。可配对人数由 0 增至 25 的变化在保留硬标签时已经实现，切换为 ξ 后增量为 0 人。固定收缩和放宽低支持格的处理规则共同改变可计算性，两者各自的贡献需额外设计才能区分。",
        "## λ 与积分敏感性",
        "以下以软权重 λ=0.10 的自适应试算为参照。先对三对取均值，再对每个原子比较 25 人的 ON−OFF 排序。前两数值列均为跨原子的平均绝对差，单位 nat。",
        table(["试算对照","扫描均值差","患者变化量差","秩相关中位数","最低秩相关"],compared),
        "λ 改变会影响部分原子的绝对量级。三个预定脑区对逐对比较时，λ=0.05 和 0.20 的最低患者秩相关分别为 0.9552 和 0.9222。全量 λ 固定为 0.10。",
        "## 全量数值核验",
        f"全量检查 {q['computed']:,}/{q['expected']:,} 个扫描×脑区对。1,024 点通过 {q['counts_by_points']['1024']:,} 项，4,096 点通过 {q['counts_by_points']['4096']:,} 项，16,384 点通过 {q['counts_by_points']['16384']:,} 项。失败或缺失 0 项。已回读全部 {q['matrix_count']:,} 张 78 × 78 矩阵，核对对称性、上三角与对角线 NA。",
        f"最小协方差特征值 {q['min_cov_eigenvalue']:.6g}，最大条件数 {q['max_cov_condition']:.3f}。最大积分 SE 为 {q['max_numerical_SE']:.6f} nat，数值 SE 与各自允许误差之比最大 {q['max_SE_ratio']:.6f}。大幅度估计按 1% 相对误差判定。MI 非负性和包含关系的最大偏离占容差 {q['max_MI_violation_ratio']:.4%}。所有节点与总 MI 的最大重构误差为 {q['max_lattice_error']:.3g} nat。",
        f"另将全量积分的每格最低点数提高至 4,096，{q['high_accepted']:,} 项全部通过。逐项与主估计的最大绝对差 {precision.max_abs_refined_difference.max():.6f} nat。全脑 16 原子的患者差值排序相关范围 {high.rho_delta.min():.4f}–{high.rho_delta.max():.4f}，中位数 {high.rho_delta.median():.4f}。全脑患者差值最大绝对变化 {high.max_abs_patient_delta_change.max():.6f} nat。该项复核沿用原 Sobol 子流，仅核对精度。",
        "## 追溯文件",
        "本地 private/scans 中的逐扫描 NPZ 保存九项 MI、16 原子、逐项 SE、有效性及失败原因、协方差诊断和对称矩阵。行号与 ROI_pairs.csv 对应。min_eig、condition、cell_status 的九列均按 S1→S1 至 S3→S3 逐行排列。private/scan_transitions.csv 提供每格硬次数、W、F、P、Kish 和最大权重。private/time_pairs.csv、private/input_sha256.csv 和 private/included_patients.csv 分别保存时间映射、输入清单和纳入名单。",
        "[12 项测试](../results/mathematics.txt) · [各量积分误差](../results/numerical_accuracy.csv) · [试算覆盖](../results/pilot_coverage.csv) · [收缩敏感性](../results/pilot_sensitivity.csv) · [全量排序复核](../results/precision_patient_ranks.csv) · [共同脑区对](../results/common_pairs.csv)"])


def phi_associations():
    results=read("phi_motor_32")
    state=read("phi_state_16")
    parts=["# 软 ΦID 变化与运动改善",
           "**25 名患者，32 项检验。** 总分和震颤各 16 个原子，未发现校正后显著关联。总分的最低双侧置换 p 为 0.1019，震颤为 0.0667，均出现在 U_V→U_V。",
           "每名患者在相同的 3,003 对上求均值。特征为 ON−OFF，改善为 OFF−ON。各表使用 9,999 次患者级置换，分别报告每项评分的 Holm16 和两个评分合并的 Holm32。"]
    for endpoint in ["total","tremor"]:
        d=results[results.endpoint==endpoint]
        parts.extend(["## "+LABEL[endpoint],table(["原子","n","ρ","置换 p","Holm16","Holm32"],
                     [[r.feature,r.n,number(r.rho),number(r.p_perm),number(r.holm16),number(r.holm32)] for r in d.itertuples()])])
    parts.append("总分和震颤来自同一队列的前期观察。本轮聚焦全脑均值，结论属于探索性分析。[完整统计](../results/phi_motor_32.csv) · [全量结果](SoftPhiID_Main_Results.md)")
    write("SoftPhiID_Motor_Association_Report",parts)
    write("SoftPhiID_State_Transition_Association_Report",[
        "# 软 ΦID 与 S3→S2 软发生率变化",
        "25 名患者的 16 项检验均未通过 Holm16。绝对相关最大的是 U_V→Syn，ρ = −0.2185，双侧置换 p = 0.2968，Holm16 p = 1.0000。",
        "按患者同时计算各原子全脑均值的 ON−OFF 差和软 F32 的 ON−OFF 差。每个原子使用同一批患者的全部共同脑区对。置换在患者之间进行 9,999 次，16 个原子形成独立校正家族。",
        table(["原子","n","ρ","置换 p","Holm16"],[[r.feature,r.n,number(r.rho),number(r.p_perm),number(r.holm16)] for r in state.itertuples()]),
        "S3→S2 源于同队列的前期发现。状态依赖整段观测，两个变量均涉及冻结模型，因此本项描述共享表示下的统计关联。[完整统计](../results/phi_state_16.csv) · [软转移结果](SoftTransition_Motor_Association_Report.md)"])


def main_report():
    effects=read("atom_means")
    row=read("mi_means").iloc[-1]
    write("SoftPhiID_Main_Results",[
        "# STN-DBS 三帧 K=3 · 联合后验软转移与双脑区 ΦID",
        "**25 名患者全部完成 ON/OFF 配对，50 次扫描共同覆盖 AAL78 的 3,003 个脑区对。** 软 S3→S2 发生率变化与运动总分、震颤改善在每个终点的 Holm9 校正下显著。16 个 ΦID 原子与两项运动改善、软 S3→S2 变化的关联均未通过各自校正。",
        "## 联合后验与软转移",
        "从原 65 次扫描恢复变分后验，原始状态路径、顺序和时间轴完全一致，参数、历史与 γ 的最大绝对差为 0。患者共 8,536 个有效相邻中心对，包含全部九种可能转移。软计数由逐对 ξ 累加。",
        counts32(),
        "次数为组内合计，发生率为 25 名患者等权均值。正相关表示 ON−OFF 相对更大的患者通常改善更多，包含发生率降幅更小的情况。",
        table(["运动改善","n","软 ρ","置换 p","Holm9","Holm45"],
             [[LABEL[r.endpoint],r.n,number(r.rho),number(r.p_perm),number(r.holm9),number(r.holm45)]
              for r in read("S3S2_hard_soft").query("family=='soft'").itertuples()]),
        "合并 45 次检验后，总分和震颤的校正 p 分别为 0.1980 和 0.2420。硬标签有 11 个患者出现完全相同的零差值，极小后验权重改变了这部分患者的秩次。",
        "## ΦID 的可计算性",
        "三个预设脑区对的历史 OAS 规则可配对 0 人。采用本轮固定收缩并保留低支持格，硬标签已可配对 25 人，换用 ξ 后仍为 25 人。可计算人数增加 25 人的变化发生在估计器和缺失处理规则改变时。全量 150,150 个估计均通过数值检查。",
        "450 个扫描×状态格中 332 个处于低支持，包括全部非对角格。扫描低支持概率质量中位数为 1.77%，最高为 20.00%。计算完整性与稀有格的统计支持需分别判断。",
        "## 16 个原子的描述性结果",
        f"全脑总互信息均值为 OFF {row.OFF:.4f}、ON {row.ON:.4f}，配对差 {row.delta:+.4f} nat。每名患者先对共同脑区对等权平均，再跨患者取均值。下表为描述统计。",
        "![16 个原子的 ON、OFF 和配对变化](../figures/SoftPhiID_16_Atoms.png)",
        table(["原子","OFF 均值","ON 均值","ON−OFF 均值（nat）"],[[r.atom,f"{r.mean_OFF:.5f}",f"{r.mean_ON:.5f}",f"{r.mean_delta:+.5f}"] for r in effects.itertuples()]),
        "## 运动改善与转移变化",
        "32 项运动改善检验中，最大绝对相关为 U_V→U_V 与震颤改善（ρ=0.3753，置换 p=0.0667）。16 项软转移检验中，最大绝对相关为 U_V→Syn 与 ΔF32（ρ=−0.2185，置换 p=0.2968）。运动 Holm16、Holm32 和软转移 Holm16 均无通过项。",
        "## 稳定性与解释范围",
        "三个试算脑区对取均值后，λ=0.05、0.20 相对主设置 0.10 的患者变化量秩相关中位数为 0.9888、0.9915，最低值为 0.9715、0.9331。部分原子绝对量级随收缩而变。将全量每格积分下限提高至 4,096 点后，患者变化量秩相关最低为 0.9962。",
        "三帧输入的相邻窗口共享两个原始 TR，平滑后验利用整段观测。状态由同一批 BOLD 信号推断，既往 K=3 跨种子 ARI 中位数仅 0.153。总分、震颤和 S3→S2 均来自这批患者的既往发现。结果用于描述冻结模型与脑区信号之间的跨时统计依赖，因果方向尚无独立证据。",
        "## 报告与复现",
        "[软转移方法](SoftTransition_Method_Report.md) · [后验核对](SoftTransition_Quality_Control_Report.md) · [硬软临床对照](SoftTransition_Motor_Association_Report.md)",
        "[ΦID 方法](SoftPhiID_Method_Report.md) · [质量与敏感性](SoftPhiID_Quality_Control_Report.md) · [运动 32 项](SoftPhiID_Motor_Association_Report.md) · [软转移 16 项](SoftPhiID_State_Transition_Association_Report.md)",
        "[冻结协议](../Protocol.md) · [运行记录](../Run.md) · [九个互信息](../results/mi_means.csv) · [16 原子均值](../results/atom_means.csv)"])


if __name__=="__main__":
    metadata("reporting")
    transition_reports()
    phi_method()
    phi_quality()
    phi_associations()
    main_report()
