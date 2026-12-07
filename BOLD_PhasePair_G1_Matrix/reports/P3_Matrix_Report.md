# AAL78 相对相位矩阵 G1 微状态及 P3 运动关联

**矩阵版逐帧标签完全复现。** 本轮纳入 65 次扫描和 25 对 STN-DBS 患者。P3 的 ON 覆盖率在 λ = 0.04 和 λ = 0 下分别低 15.34 和 11.64 个百分点。覆盖率变化与运动改善的相关在 λ = 0 时通过四态 Holm 校正。

**两种解码均有 0 条边通过全边校正。**

## 1. 矩阵版能否复现上一轮

冻结队列为 ON 25、OFF 25、HC 15。原始物理有效帧为 13,647，同一 FD 掩码后为 11,900 帧。3 次扫描缺首帧，分析保留 210 个原始 TR 的时钟。直接使用已有 Hilbert 相位的扫描为 65 次，从冻结流程重建相位的扫描为 0 次。相位来自 TR = 2.1 秒的原 ROI 序列，按物理连续段去趋势、中心化、做二阶 Butterworth 0.04–0.07 Hz 双向滤波（padlen = 12），沿时间轴做 Hilbert 后再叠加原 FD 掩码。该掩码剔除 FD > 0.50 mm 的帧及其前 1、后 2 个 TR。 [冻结相位差 G1 报告](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/06322ee25712828a6d5024fa0b6e087df20b9bcb/BOLD_PhasePair_G1/reports/PhasePair_G1_Public_Report.md)

每帧按冻结 AAL78 顺序存储 78×78 的余弦矩阵 C 与正弦矩阵 S。C 对称，S 反对称。令 U、V 分别为模板的余弦与正弦半部，只有上三角 3,003 条边进入投影。使用同一组 P1–P4，固定每名 HC 权重 1、每名患者 ON 和 OFF 各 0.5，扫描内帧均分该权重。

$$
D_{t,ij}=(\phi_{t,i}-\phi_{t,j})\bmod 2\pi,\quad C_{t,ij}=\cos D_{t,ij},\quad S_{t,ij}=\sin D_{t,ij}
$$

$$
p_{t,k}=\frac{\sum_{i<j}(C_{t,ij}U_{k,ij}+S_{t,ij}V_{k,ij})}{\sqrt{3003}},\qquad \mathrm{score}_{t,k}=p_{t,k}^{\,2}
$$

模板匹配按最大平方投影分簇。令 xₜ 为该帧上三角 C、S 拼接后除以 √3,003 得到的向量，G1 更新取簇内 Σₜ wₜ xₜxₜᵀ 的首方向。小矩阵上用直接向量特征分解验证了矩阵自由更新，允许整体变号。真实队列按冻结分簇重算加权目标，与上轮相差 1.82e-12。解码传入绝对值投影，λ = 0.04 时由原 Potts 解码器内部平方一次，λ = 0 时逐帧取最大投影幅值。各连续有效段独立解码并逐段核对。

旧 float32 向量与本轮 float64 矩阵的最大投影误差为 1.82e-09，最大平方分数误差为 1.03e-09。把向量与矩阵都按 float64 计算后，最大平方分数误差为 2.5e-15。冻结边顺序和模板已核对，逐人覆盖率最大差 0，最终统计表最大绝对数值差 5e-16。按分数误差界定的逐帧近并列共有 0 帧。 [分数核对](../results/Frame_Score_Equivalence.csv) · [标签与覆盖率核对](../results/Label_Coverage_Equivalence.csv)

| λ | 矩阵 vs 向量标签差异 | 矩阵 vs 归档标签差异 | OFF | ON | 差值（百分点） | 95% CI（百分点） | 覆盖率 Holm p | 覆盖率–改善 ρ | 相关原始 p | 相关 Holm p |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 0.04 | 0 | 0 | 48.45% | 33.12% | −15.34 | [−23.92, −7.54] | 0.00619 | 0.332 | 0.10516 | 0.33260 |
| 0 | 0 | 0 | 42.03% | 30.40% | −11.64 | [−18.44, −5.12] | 0.00961 | 0.513 | 0.00872 | 0.03487 |

P3 的覆盖率比较使用 25 对患者，运动相关使用 25 对。两类检验各沿用上一轮四态 Holm 校正。这里的覆盖率是整个有效扫描中被分为 P3 的比例。 [四态覆盖率](../results/Coverage_Comparisons.csv) · [四态覆盖率与运动相关](../results/Coverage_Motor_Associations.csv)

## 2. 进入 P3 后，哪些脑区对的相位差较稳定

每次扫描只在被分为 P3 的帧中先求复相量均值 Z。R 是相位差集中度，越接近 1 表示该次扫描进入 P3 时，这条边在不同帧的相位差越集中。θ 是对应的平均相位差。两条件先在患者内计算差值，群体热图再按患者等权汇总。

$$
Z=\operatorname{mean}_{t\in P3}e^{\mathrm{i}D_{t,ij}},\quad R=|Z|,\quad \theta=\arg Z,\quad\Delta R=R_{\mathrm{ON}}-R_{\mathrm{OFF}},\quad \Delta\theta=\arg(Z_{\mathrm{ON}}\overline{Z_{\mathrm{OFF}}})
$$

R 图使用两端均有至少两帧 P3 的配对。只有一帧时 R 恒为 1，因此这类端点不参与集中度比较。角度图对两端都有定义的角度作圆平均，下排用患者角度向量的合向量长度表示跨患者的一致性。合向量模长不超过 10⁻¹² 时记为无定义。没有 P3 帧的端点记缺失。热图灰色代表缺失或对角线。

| λ | 患者对 | OFF 平均帧数 [范围] | ON 平均帧数 [范围] | ON−OFF 平均 | ON 更少 / 相等 / 更多 | 零帧 OFF / ON | 单帧 OFF / ON | R 有效对 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 0.04 | 25 | 92.20 [13, 189] | 63.04 [0, 162] | −29.16 | 19 / 0 / 6 | 0 / 1 | 0 / 0 | 24 |
| 0 | 25 | 79.32 [7, 147] | 57.32 [1, 129] | −22.00 | 19 / 0 / 6 | 0 / 0 | 0 / 1 | 24 |

以下按两条件中较低的群体平均 R 排序，列出各解码中两端都较集中的前五对。

| λ | AAL78 脑区对 | OFF R | ON R | ΔR |
| --- | --- | --- | --- | --- |
| 0.04 | Precuneus_L ↔ Precuneus_R | 0.629 | 0.737 | +0.109 |
| 0.04 | Frontal_Sup_Medial_L ↔ Frontal_Sup_Medial_R | 0.593 | 0.651 | +0.059 |
| 0.04 | Precentral_R ↔ Postcentral_R | 0.578 | 0.697 | +0.119 |
| 0.04 | Occipital_Sup_R ↔ Occipital_Mid_R | 0.600 | 0.571 | −0.029 |
| 0.04 | Frontal_Sup_Medial_L ↔ Frontal_Med_Orb_L | 0.561 | 0.638 | +0.077 |
| 0 | Precuneus_L ↔ Precuneus_R | 0.622 | 0.720 | +0.098 |
| 0 | Frontal_Sup_Medial_L ↔ Frontal_Sup_Medial_R | 0.614 | 0.620 | +0.006 |
| 0 | Frontal_Sup_Medial_L ↔ Frontal_Med_Orb_L | 0.584 | 0.602 | +0.018 |
| 0 | Precentral_R ↔ Postcentral_R | 0.581 | 0.655 | +0.074 |
| 0 | Postcentral_L ↔ Postcentral_R | 0.558 | 0.584 | +0.026 |

λ = 0.04 时，2,751/3,003 条边的群体平均 ΔR 为正，跨边中位 ΔR 为 +0.072。λ = 0 时，2,384/3,003 条边的群体平均 ΔR 为正，跨边中位 ΔR 为 +0.043。这些是描述性矩阵差值。ON 时 P3 帧数总体较少，较短的取样本身可使估计 R 偏高。下面的帧数匹配检验针对运动关联的候选边。

群体平均 ΔR 的描述性极值如下。

| λ | 增加最大脑区对 | ΔR | 降低最大脑区对 | ΔR |
| --- | --- | --- | --- | --- |
| 0.04 | Cuneus_R ↔ Temporal_Sup_L | +0.280 | Frontal_Mid_Orb_R ↔ Parietal_Inf_R | −0.147 |
| 0 | Frontal_Sup_L ↔ Cingulum_Mid_L | +0.230 | Frontal_Med_Orb_R ↔ Fusiform_L | −0.130 |

[主分析 R 与 ΔR 热图](../figures/P3_Concentration_primary.png) · [主分析角度与角度集中度热图](../figures/P3_Angle_primary.png)

[λ = 0 R 与 ΔR 热图](../figures/P3_Concentration_lambda_zero.png) · [λ = 0 角度与角度集中度热图](../figures/P3_Angle_lambda_zero.png) · [完整群体边表](../results/P3_Group_Edges.csv)

## 3. 哪些 ΔR 与运动改善相关

运动改善量为历史人工 33 项运动总分 OFF − ON。对每条边计算患者级 Spearman ρ。每个解码分别做 9,999 次固定种子置换，每次打乱患者的评分一次，并把同一个置换用于全部边。以当次最大的绝对 ρ 计算双侧 maxT 校正 p，原始 p 也用同一组置换计算。两者均用加一修正。角度变化只作描述。

| λ | 有效配对 | 可估计边 | 通过 maxT | 最小 p 对应边 | ρ | 原始 p | 最小 maxT p |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 0.04 | 24 | 3003 | 0 | ParaHippocampal_L ↔ Temporal_Sup_R | −0.704 | 0.0002 | 0.3307 |
| 0 | 24 | 3003 | 0 | Frontal_Mid_L ↔ Supp_Motor_Area_R | −0.769 | 0.0001 | 0.0650 |


每种解码按绝对 ρ 提名 5 条边，加上通过 maxT 的边，取并集，在两种解码下各重抽 1,000 次。每位患者两端均使用其中较少的 P3 帧数，按条件内无放回抽取，每次相关仍以患者为单位。表中区间是重抽样相关的分位区间。

主分析最强候选 ParaHippocampal_L ↔ Temporal_Sup_R 的原始相关为 ρ = −0.704，帧数匹配后中位 ρ = −0.677，方向保持率 100.0%。同一条边在 λ = 0 下的未匹配 ρ = −0.598。两个解码下排名与效应的变化见下表。

| 脑区对 | λ | 患者对 | 全 P3 帧 ρ | 匹配帧数中位 ρ | 重抽样 2.5%–97.5% | 方向保持率 | 有效重复 |
| --- | --- | --- | --- | --- | --- | --- | --- |
| Frontal_Mid_L ↔ Supp_Motor_Area_R | 0.04 | 24 | −0.613 | −0.615 | [−0.672, −0.546] | 100.0% | 1000 |
| ParaHippocampal_L ↔ Temporal_Sup_R | 0.04 | 24 | −0.704 | −0.677 | [−0.761, −0.559] | 100.0% | 1000 |
| Frontal_Mid_L ↔ Supp_Motor_Area_R | 0 | 24 | −0.769 | −0.763 | [−0.815, −0.681] | 100.0% | 1000 |
| ParaHippocampal_L ↔ Temporal_Sup_R | 0 | 24 | −0.598 | −0.583 | [−0.698, −0.422] | 100.0% | 1000 |

[3,003 条边 × 两种解码的全边关联](../results/P3_Edge_Motor_Associations.csv) · [全部候选边的帧数匹配结果](../results/P3_Frame_Matched_Sensitivity.csv) · [帧数汇总](../results/P3_Frame_Count_Summary.csv)

两种解码来自同一来源队列和模板，属于同队列敏感性分析。访视审计中有 21 对患者两端均有评分与扫描同日证据，能证实两端均同一次访视的为 0 对。24 对可核实先 ON 后 OFF，1 对顺序未知。关联按历史评分作探索性解释。 [临床访视审计](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/1597f32b1ec90fab0d37ef9fc3a2bc73e62ef11b/BOLD_Microstate_Behavior_ON_OFF/round6_senior105_window/reports/Behavior_Audit.md)

## 复现

在包含本轮脚本和冻结输入的本地项目检出根目录运行下列命令。个体矩阵、原始 TR 标签和配对明细保存在本地受限目录。

```powershell
python -B -X utf8 -m unittest discover -s BOLD_PhasePair_G1_Matrix/tests -v
python -B -X utf8 BOLD_PhasePair_G1_Matrix/scripts/run_matrix_analysis.py
```

[固定协议](../configs/protocol.json) · [运行清单](../results/Run_Manifest.json)
