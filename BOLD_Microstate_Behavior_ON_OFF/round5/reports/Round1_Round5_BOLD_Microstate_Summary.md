# STN-DBS 帕金森病 BOLD 微状态动力学研究阶段性报告

本文汇总冻结 A3 模型在 STN-DBS 帕金森病队列中的 Round 1–5 结果。各节依次列出方法流程、核心公式、实验结果、结论和解释。

**结果版本**　`analysis/behavior-onoff`，提交 `58bb1ad27964150cfa5765018967f4604804222f`。 [Round 5 整体报告](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/58bb1ad27964150cfa5765018967f4604804222f/BOLD_Microstate_Behavior_ON_OFF/round5/reports/Round5_Transition_Optimization_Report.md)

**对照文献**　Ye 等，*npj Parkinson’s Disease* 12, 150（2026）。 [WEiDA 原论文](https://doi.org/10.1038/s41531-026-01354-3)

---

## 一、数据集与实验流程

### 1.1 数据集

本研究使用 STN-DBS 帕金森病静息态 fMRI 数据，共 40 名受试者、65 次扫描。

| 组别 | 样本数量 | 实验目的 |
|---|---:|---|
| HC | 15 | 健康脑动态参照 |
| PD-OFF | 25 | 研究患者 DBS 关闭条件下的微状态特征 |
| PD-ON | 25 | 研究患者 DBS 开启条件下的微状态特征 |
| ON/OFF 配对 | 25 对 | 分析同一患者的状态变化 |

HC 用于影像参照。项目中的 HC 评分零值仅为描述性约定，原始运动评估记录未核实。脑—行为关联仅使用患者 ON/OFF 配对历史评分。WEiDA 原论文报告了 16 名 HC，本地冻结队列为 15 名。 [临床访视审计](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/58bb1ad27964150cfa5765018967f4604804222f/BOLD_Microstate_Behavior_ON_OFF/round4/audit/Clinical_Timing_Audit_Report.md) · [WEiDA 原论文](https://doi.org/10.1038/s41531-026-01354-3)

### 1.2 微状态怎么计算｜冻结 A3 流程

**方法流程**　从每次扫描的 AAL78 脑区信号生成逐 TR 空间图，经 N0 标准化后提取 GFP 峰，在训练折用 G1 得到四张模板，再用 S1 给留出扫描的每个有效 TR 贴标签，最后从标签序列计算时间指标。

#### 步骤 1｜将预处理后的 BOLD 图像转成 AAL78 时序

沿用冻结队列的 fMRIPrep 21.0.2 和既有后处理缓存。历史后处理包含 0.01–0.08 Hz 五阶 Butterworth 双向滤波、basic36 混杂回归（含头动、脑脊液、白质及全局信号项）和 6 mm 空间平滑。对每个 TR，取 AAL 图谱 78 个皮层 ROI 内的体素均值，得到一行 78 维 BOLD 信号。每次扫描保留 210 TR 的原采集时钟，每 TR 为 2.1 秒，缺失的非稳态首帧保留为无效位置。A3 的 F1 对缓存中的有效连续段做线性去趋势和去均值，并沿用已有频段。 [原始时序与滤波核查](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/2d66fb12b5883aa3a81f30c5cf9bd749d6ffaaad/V3_BOLD_Microstate_Method_Optimization/reports/input_and_filter_audit.md)

```math
X\in\mathbb{R}^{210\times78}
```

矩阵的行是采集时间点，列是按固定顺序排列的脑区。单行记录该 TR 的全脑皮层空间模式。

#### 步骤 2｜N0 标准化并计算 GFP

先在每次扫描内对每个 ROI 沿时间维度减均值、除以样本标准差。再在每个 TR 内减去 78 个 ROI 的空间均值，得到空间中心化图 $`x_t`$。将其除以 L2 范数，得到只保留相对空间形状的单位图 $`u_t`$。同时保留全局场功率（GFP），用于衡量当帧空间幅度。

```math
u_t=\frac{x_t}{\lVert x_t\rVert_2},
\qquad
\mathrm{GFP}_t=\sqrt{\frac{1}{78}\sum_{r=1}^{78}x_{t,r}^2}
```

当 $`t-1`$、$`t`$、$`t+1`$ 三帧均有效，且该帧 GFP 严格高于左右两帧时，将其标为 GFP 峰。G1 用峰处的单位图训练模板，S1 用有效窗内的全部有效帧生成标签。

#### 步骤 3｜G1 用训练折的 GFP 峰学习四张模板

按参与者分成五折。同一患者的 ON 和 OFF 保持在同一折。每轮用 52 次训练扫描拟合四张公共模板，再对 13 次留出扫描回填。训练时，每名 HC 的单次扫描权重为 1，患者的 ON 与 OFF 各为 0.5。每次扫描的权重平均分给该扫描的 GFP 峰。

将训练峰图分给平方空间投影最大的模板，再用簇内峰图的加权第一主轴更新模板。原流程设定 50 次初始化，保留收敛后训练目标最高的解。模板和峰图都是单位向量，平方投影使空间图整体翻转正负号时得到同样的匹配分数。

```math
\max_{\{c_k\},\,z}\;
\sum_{m} w_m\bigl(u_m^\top c_{z_m}\bigr)^2,
\qquad \lVert c_k\rVert_2=1,\quad k=1,\ldots,4
```

这里 $`u_m`$ 是训练峰的单位图，$`w_m`$ 是其峰权重，$`c_k`$ 是第 $`k`$ 张模板。 [冻结方法与 G1 实现](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/2d66fb12b5883aa3a81f30c5cf9bd749d6ffaaad/V4_Microstate_Statistical_Significance/workflow/source/V4_BOLD_Microstate_Reliability/scripts/v4_models.py)

#### 步骤 4｜在共同有效窗用 S1 逐帧贴标签

对留出扫描，沿用历史上由两套峰间回填结果（G0/S0 与 G1/S0）交集定义的共同有效窗。A3 用该折的四张 G1 模板，对窗内每个有效 TR 计算四个匹配分数 $`r_{tk}=\lvert u_t^\top c_k\rvert`$。由于帧和模板均已去空间均值并标准化为单位向量，该分数等于绝对空间 Pearson 相关。

动态规划对每个连续有效块寻找总损失最小的标签序列。第一项衡量每帧的空间拟合损失，第二项对每次换状态加一次固定代价。

```math
\min_{z}\;
\sum_{t\in W}w_t(1-r_{t,z_t}^{2})
+0.04\sum_{(t,t+1)\in\mathcal{A}_W}\mathbf{1}(z_t\ne z_{t+1}),
\qquad
w_t=\frac{\mathrm{GFP}_t^2}
{\operatorname{mean}_{s\in V}(\mathrm{GFP}_s^2)}
```

$`W`$ 是共同有效窗，$`V`$ 是该扫描在共同窗裁切前的 N0 有效帧集合，$`\mathcal{A}_W`$ 仅含同一连续有效块内的相邻帧对。$`\lambda=0.04`$ 由历史独立模拟预先确定。切换代价抑制匹配证据较弱的来回跳变，证据充分的单 TR 状态仍可保留。无效帧断开序列。 [冻结统计方法](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/2d66fb12b5883aa3a81f30c5cf9bd749d6ffaaad/V4_Microstate_Statistical_Significance/reports/Statistical_Methods.md)

#### 步骤 5｜统一五折的状态编号

原流程用绝对空间相关和 Hungarian 一对一匹配将各折模板对齐到折 0 的编号，并核查匹配相关、行列余量和跨折一致性。每个有效 TR 最终得到一个 M1–M4 标签，原始时钟中的无效位置保留缺失。M1–M4 分别代表一种覆盖 78 个皮层 ROI 的空间模式。Round 4 与 Round 5 直接读取原留出标签并应用冻结的编号映射。 [标签来源与逐扫描核验](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/58bb1ad27964150cfa5765018967f4604804222f/BOLD_Microstate_Behavior_ON_OFF/round4/transition/results/Transition_Run_Manifest.json)

#### 步骤 6｜从标签序列计算每次扫描的动态指标

设 $`T_v`$ 为有效 TR 数，$`n_k`$ 为分到 $`M_k`$ 的有效 TR 数，$`R_k`$ 为该状态的连续段数。一个连续段在状态切换或无效帧处结束。保留观测窗内可见的首尾片段。

| 指标 | 计算 | 单位 |
|---|---|---|
| 占用率（Coverage） | $`n_k/T_v`$ | 比例，乘 100 为百分比 |
| 平均持续时间（Duration） | $`2.1\,n_k/R_k`$ | 秒/段。无该状态连续段时为缺失 |
| 出现率（Occurrence） | $`R_k/(2.1\,T_v)`$ | 段/秒。乘 60 为段/分钟 |
| 转移概率（Transition probability） | 同一连续有效块内累计 $`i\to j`$ 的次数 $`N_{ij}`$，再算 $`N_{ij}/\sum_{\ell=1}^{4}N_{i\ell}`$ | 条件概率，分母包含自循环。没有有效后继的来源行保留缺失 |

**标签计数示例**　两个连续有效块分别为「M4、M4、M2、M4」和「M4、M4、M3、M3」，中间有无效帧。按 8 个有效 TR 计，M4 有 5 帧、3 段（长度分别为 2、1、2 TR），占用率为 $`5/8=62.5\%`$，平均持续时间为 $`2.1\times5/3=3.5`$ 秒。块内共有 4 个以 M4 为来源的有效相邻帧对，其中 2 个是 M4→M4，因此自循环概率为 $`2/4=50\%`$。两个块边界的 M4 标签分别计入各自的连续段，转移计数只在各块内部进行。

**实际数据核验**　冻结主窗的 65 次扫描共保留 12,574 个有效 TR 和 12,509 个有效相邻帧对。后续报告先按扫描计算动态指标，再汇总组间差异或患者 ON−OFF 配对差。 [Round 4 转移矩阵报告](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/58bb1ad27964150cfa5765018967f4604804222f/BOLD_Microstate_Behavior_ON_OFF/round4/transition/reports/A3_Transition_Dynamics_Report.md)

---

## 二、结论一｜帕金森患者 OFF 状态下 M4 持续时间显著延长

### 方法与公式

**方法流程**

从每名受试者的状态标签序列中提取 M4 连续片段，计算平均持续时间，并比较 OFF 与 HC 两个独立样本组。

状态 $`k`$ 的平均持续时间为：

```math
D_k=
\frac{TR}{N_k}
\sum_{r=1}^{N_k}L_{k,r}
```

其中：

- $`N_k`$：状态 $`k`$ 的连续片段数。
- $`L_{k,r}`$：第 $`r`$ 个连续片段的 TR 数量。
- $`TR=2.1`$ 秒。

组间效应：

```math
\Delta D_{OFF-HC}
=
\overline D_{OFF}-\overline D_{HC}
```

### 实验结果

| 状态 | HC | OFF | OFF−HC | BH4 q |
|---|---:|---:|---:|---:|
| M1 | 8.21 s | 8.01 s | −0.20 s | 0.66485 |
| M2 | 8.30 s | 10.51 s | +2.21 s | 0.12488 |
| M3 | 7.41 s | 6.60 s | −0.81 s | 0.07427 |
| **M4** | **7.67 s** | **11.98 s** | **+4.31 s** | **0.000119** |

M4 的平均差异 95% CI：

```math
[2.59,\ 6.06]\ \mathrm{s}
```

固定 FD 删帧后，M4 的 OFF−HC 均值差为 +3.62 s（95% CI [1.88, 5.44] s，BH4 q=0.00175）。 [OFF–HC 持续时间报告](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/report/behavior-offhc/BOLD_Microstate_Behavior_OFF_HC/reports/Behavior_OFF_HC_Report.md)

### 结论

**OFF 患者的 M4 平均连续持续时间显著长于 HC，且在固定头动质量窗下结果仍然成立。**

### 解释

M4 在患者 OFF 条件下表现出更长的连续驻留，说明该空间状态的时间组织与健康对照不同。

这属于疾病相关的微状态时间特征，不代表 M4 必然是帕金森病特异性状态，也不能直接将其解释为运动抑制或某个功能网络的异常激活。

**与 WEiDA 的对应**

两种分析均发现了 OFF 患者与 HC 之间的脑状态动态异常，但 WEiDA 主要报告特定状态占比的异常，本研究的主要阳性指标是 M4 持续时间。

---

## 三、结论二｜ON 条件下 M2、M4 持续时间显著缩短

### 方法与公式

**方法流程**

在相同患者的 ON/OFF 扫描中计算各状态平均持续时间，以患者为单位进行配对差异检验。

```math
\Delta D_{i,k}
=
D_{i,k}^{ON}-D_{i,k}^{OFF}
```

配对 t 检验的零假设为 $`H_0:E(\Delta D_k)=0`$。

根据配对差值分布使用双侧配对 t 检验或 Wilcoxon 检验，并对四态进行 BH-FDR 校正。

### 实验结果

| 状态 | OFF | ON | ON−OFF | BH4 q |
|---|---:|---:|---:|---:|
| M1 | 8.01 s | 8.09 s | +0.08 s | 0.9067 |
| **M2** | **10.51 s** | **8.28 s** | **−2.23 s** | **0.04375** |
| M3 | 6.60 s | 7.95 s | +1.35 s | 0.06871 |
| **M4** | **11.98 s** | **8.92 s** | **−3.07 s** | **0.006415** |

M4 在 25 名患者中：

- 19 人持续时间缩短。
- 6 人持续时间延长。

### 结论

**DBS ON 条件下，M2 和 M4 的平均连续持续时间显著缩短，其中 M4 的变化更明确。**

### 解释

ON 条件与 M2、M4 的连续驻留特征变化有关。它说明特定 BOLD 空间模式的连续停留时间发生改变，脑功能改善与灵活性需要相应的测量证据。

**与 WEiDA 的对应**

两种方法均观察到 ON/OFF 条件下的脑状态时间动力学变化。但 WEiDA 未报告持续时间的显著正常化，因此本研究的 M2、M4 结果属于互补发现，而不是对该项指标的直接复现。

---

## 四、结论三｜ON 条件下 M4 持续时间向 HC 参照靠近

### 方法与公式

**方法流程**

以 HC 组的 M4 平均持续时间为参照，分别计算每名患者 OFF 和 ON 时的绝对距离，再比较患者内部的距离变化。

```math
d_i^{OFF}
=
|D_{i,M4}^{OFF}-\overline D_{M4}^{HC}|
```

```math
d_i^{ON}
=
|D_{i,M4}^{ON}-\overline D_{M4}^{HC}|
```

```math
A_i=d_i^{OFF}-d_i^{ON}
```

当 $`A_i>0`$ 时，表示 ON 时更接近 HC 参照。

### 实验结果

| 指标 | 结果 |
|---|---:|
| HC M4 均值 | 7.67 s |
| OFF 平均个体距离 | 4.65 s |
| ON 平均个体距离 | 2.01 s |
| 平均距离减少 | 2.64 s |
| 95% Bootstrap CI | [1.13, 4.22] s |
| 向 HC 均值靠近 | 18/25 人 |

### 结论

**ON 条件下，M4 持续时间在个体平均层面向 HC 参照靠近。**

### 解释

M4 的疾病相关持续时间差异在 ON 条件下有所减小。

该方向与 WEiDA 部分动态指标向健康参照靠近的现象相似。此处估计量是单个持续时间指标与 HC 均值的绝对距离，统计等效性尚未判定。 [Round 2 健康参照报告](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/58bb1ad27964150cfa5765018967f4604804222f/BOLD_Microstate_Behavior_ON_OFF/round2/reports/ON_OFF_Round2_Report.md)

---

## 五、结论四｜ON/OFF 条件下整体微状态转换组织显著改变

### 方法与公式

**方法流程**

根据逐 TR 状态标签计算每名患者的 4×4 转移矩阵，提取 12 条非对角路径，使用配对多变量置换检验评估整体变化。

状态转移计数：

```math
N_{ij}=
\sum_{t=1}^{T-1}
I(s_t=i,s_{t+1}=j)
```

仅统计同一连续有效时间块内的相邻标签。

转移概率：

```math
P_{ij}=\frac{N_{ij}}{\sum_{k=1}^{4}N_{ik}}
```

每行分母保留自循环 $`P_{ii}`$，整体向量取矩阵的 12 个非对角元素。

每名患者的 12 维转移变化向量：

```math
\Delta\boldsymbol P_i
=
\boldsymbol P_i^{ON}
-
\boldsymbol P_i^{OFF}
```

整体检验采用固定 0.10 迹收缩协方差的 Wald 统计量，并对每名患者的整条 12 维差值向量进行符号翻转置换。

### 实验结果

| 指标 | 结果 |
|---|---:|
| 配对患者 | 25 |
| 转移维度 | 12 |
| Wald 统计量 | 57.581 |
| 置换次数 | 10,000 |
| 原始 P | **0.001800** |
| 整体变化向量长度 | 0.0999 |
| 向量长度 95% CI | [0.0769, 0.1519] |

固定收缩参数为 0、0.05、0.10、0.20 时，原始 P 分别为：

```math
0.00610,\quad0.00270,\quad0.00180,\quad0.00150
```

Round 5 整体主检验家族只有一项，BH q 与 Holm P 均为 0.00180。V6 在同一队列与冻结标签上的整体检验原始 P 也为 0.00180。Round 4 单路径家族的 BH 和 Holm 各通过 0/36 项。 [Round 4 路径报告](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/58bb1ad27964150cfa5765018967f4604804222f/BOLD_Microstate_Behavior_ON_OFF/round4/transition/reports/A3_Transition_Dynamics_Report.md)

### 结论

**在原始转移概率尺度下，25 名患者的整体 12 维微状态转移模式在 ON/OFF 条件之间存在显著差异。**

### 解释

置换检验支持联合向量在 ON/OFF 条件间发生变化。各路径的方向、幅度和校正证据见 Round 4 路径报告。

**与 WEiDA 的对应**

两项研究均观察到神经调控条件相关的脑状态转换重组。WEiDA 主要定位了特定路径，本研究则获得了多维整体转移组织变化的统计证据。

---

## 六、结论五｜M4 的维持、进入和退出表现出方向性重组

### 方法与公式

**方法流程**

将 M4 的动态组织分为自循环、进入和退出三个部分，分别描述 OFF、ON 和 HC 条件下的转移概率。

M4 自循环概率：

```math
P_{44}=\frac{N_{44}}{\sum_jN_{4j}}
```

M4 总离开概率：

```math
P_{\mathrm{exit},4}=1-P_{44}
```

离开 M4 后到状态 $`j`$ 的条件概率：

```math
P_{4j}^{exit}
=
\frac{N_{4j}}{\sum_{k\ne4}N_{4k}}
```

### 实验结果

**1. M4 自循环**

| HC | OFF | ON | ON−OFF |
|---:|---:|---:|---:|
| 72.31% | 80.55% | 75.29% | −5.25 pp |

变化 95% CI：

```math
[-8.762,-1.645]\ \mathrm{pp}
```

25 对中，有 17 对的 M4 自循环概率和持续时间同时下降。自循环配对区间用于描述效应。

**2. M4 退出后的去向**

| 退出方向 | OFF | ON | 变化 |
|---|---:|---:|---:|
| M4→M1 | 27.57% | 42.50% | +14.93 pp |
| M4→M2 | 44.13% | 31.98% | −12.14 pp |
| M4→M3 | 28.30% | 25.52% | −2.78 pp |

**3. 进入 M4 的路径**

| 路径 | OFF | ON | 变化 | 原 BH36 q |
|---|---:|---:|---:|---:|
| M1→M4 | 12.64% | 8.71% | −3.93 pp | 0.08084 |
| M2→M4 | 10.69% | 12.35% | +1.66 pp | 0.63817 |
| M3→M4 | 15.64% | 10.03% | −5.60 pp | 0.08084 |

采用完整 WEiDA 分母的 M4→M1 概率从 OFF 的 5.37% 增至 ON 的 11.03%，原 BH36 q=0.08084。

### 结论

**ON 条件下 M4 自循环概率降低，并表现出向 M1 转移增加、M1/M3 进入 M4 减少的候选变化方向。**

### 解释

M4 自循环下降与连续驻留缩短来自同一标签序列。自循环与总离开概率在数学上互补。退出后最常见的组均值去向从 OFF 的 M2 变为 ON 的 M1。完整行分母和退出条件分母各有一个 36 项路径家族，两家族均无 BH 或 Holm 通过项。进入和退出方向保留为候选线索。 [M4 动力学与配对效应](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/58bb1ad27964150cfa5765018967f4604804222f/BOLD_Microstate_Behavior_ON_OFF/round5/reports/Round5_M4_Mechanistic_Report.md)

---

## 七、结论六｜M4 占用率降低主要由连续驻留时间缩短构成

### 方法与公式

**方法流程**

将 M4 的时间占用比例表示为平均持续时间与出现率的乘积，并将 ON/OFF 变化分解为两个算术分量。

```math
Coverage_k
=
Duration_k\times Occurrence_k
```

其中 Occurrence 使用每秒出现段数，与 Duration 的秒单位一致。

对 ON/OFF 变化采用对称分解：

```math
\Delta C_k
=
\overline O_k\Delta D_k
+
\overline D_k\Delta O_k
```

其中：

```math
\overline O_k=\frac{O_k^{ON}+O_k^{OFF}}{2},
\quad
\overline D_k=\frac{D_k^{ON}+D_k^{OFF}}{2}
```

逐患者计算后再求组平均。

### 实验结果

| M4 指标 | OFF | ON |
|---|---:|---:|
| 持续时间 | 11.98 s | 8.92 s |
| Coverage | 37.02% | 28.82% |
| Occurrence | 1.85 段/分钟 | 1.89 段/分钟 |

Coverage 变化分解：

| 分量 | 对 Coverage 的贡献 |
|---|---:|
| 持续时间变化 | −9.91 pp |
| 出现率变化 | +1.72 pp |
| 合计 | −8.19 pp |

### 结论

**M4 占用率在 ON 条件下平均下降约 8.19 个百分点，驻留时间缩短是占用减少的主要算术分量，出现率变化较小。**

### 解释

本分解适用于同一冻结标签序列，反映持续时间和出现率如何共同构成占用变化。生理机制需要独立验证。 [Round 5 M4 分解](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/58bb1ad27964150cfa5765018967f4604804222f/BOLD_Microstate_Behavior_ON_OFF/round5/reports/Round5_M4_Mechanistic_Report.md)

---

## 八、结论七｜微状态整体转移差异在头动调整后仍然存在

### 方法与公式

**方法流程**

使用患者 ON/OFF 的转移概率变化作为响应量，分别加入平均 FD 和标准化 DVARS 变化进行敏感性分析。

对于任意路径：

```math
\Delta P_{ij}
=
\beta_0+\beta_1\Delta FD+\epsilon
```

整体 12 维分析对应多变量版本：

```math
\Delta\boldsymbol P_i
=
\boldsymbol\beta_0+
\boldsymbol\beta_1\Delta FD_i+
\boldsymbol\epsilon_i
```

DVARS 采用相同框架单独分析。

### 实验结果

| 模型 | 原始 P | BH q | Holm P |
|---|---:|---:|---:|
| 整体转移 FD 调整 | 0.00380 | 0.01056 | 0.02660 |
| 整体转移 DVARS 调整 | 0.00130 | 0.01040 | 0.01040 |

八项头动敏感性检验中 BH 通过 7/8，Holm 通过 6/8。固定 FD 质量窗内，M4→M1 增加 4.62 个百分点，M4→M4 下降 4.73 个百分点，M3→M4 下降 3.56 个百分点且区间跨零。 [头动、顺序与日期敏感性报告](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/58bb1ad27964150cfa5765018967f4604804222f/BOLD_Microstate_Behavior_ON_OFF/round5/reports/Transition_Robustness_Report.md)

### 结论

**整体转移模式的 ON/OFF 差异在现有 FD 与 DVARS 调整模型下仍获得统计支持。**

### 解释

分别调整平均 FD 和标准化 DVARS 后，整体差异仍有统计支持。FD 变化与整体向量的关联仅通过 BH（q=0.03131，Holm P=0.05479）。可核实的 24 对扫描均先 ON 后 OFF，另 1 对顺序未知。扫描顺序与刺激条件效应无法分离。

---

## 九、结论八｜组成型 ILR 分析保留主要变化方向，但未通过完整校正

### 方法与公式

**方法流程**

对各来源状态的四个转移计数加入固定 Jeffreys 平滑后，进行 ILR 变换，检验转移概率组成结构的 ON/OFF 变化。

平滑概率为：

```math
\widetilde P_{ij}
=
\frac{N_{ij}+0.5}
{\sum_{k=1}^{4}N_{ik}+2}
```

然后应用正交对数比坐标：

```math
\boldsymbol z_i=ILR(\widetilde{\boldsymbol P}_i)
```

### 实验结果

| 分析 | 原始 P | BH5 q |
|---|---:|---:|
| 12 维整体 | 0.03710 | 0.06183 |
| M3 来源行 | 0.03610 | 0.06183 |
| M4 来源行 | 0.01010 | 0.05050 |

所有五项组成型检验均未通过 BH 或 Holm 校正。

M3→M4 下降、M4→M1 上升、M4 自循环下降的方向在平滑及 ILR 组中心回变换后保持。 [组成型稳健性报告](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/58bb1ad27964150cfa5765018967f4604804222f/BOLD_Microstate_Behavior_ON_OFF/round5/reports/Round5_Robustness_Report.md)

### 结论

**组成型分析未获得校正后的显著证据，但主要候选转移方向没有发生反转。**

### 解释

原始概率尺度下的整体显著性与 ILR 尺度下的未显著结果需要并列报告。两套分析在数据变换、效应定义和统计假设上不同，不能将方向一致直接解释为相互独立的显著验证。

---

## 十、结论九｜ON 条件下运动评分显著降低

### 方法与公式

**方法流程**

按 33 项人工条目重算 ON/OFF 运动总分，另计算预设症状分项，再对同一患者进行配对比较。正式量表版本待核实。

绝对改善量：

```math
I_i=S_i^{OFF}-S_i^{ON}
```

相对改善率：

```math
R_i=
\frac{S_i^{OFF}-S_i^{ON}}{S_i^{OFF}}
```

当 OFF 分数为零时，不定义该项目的相对改善率。

### 实验结果

| 指标 | OFF | ON | 平均减分 | BH5 q |
|---|---:|---:|---:|---:|
| 运动总分 | 53.32 | 32.64 | 20.68 | 1.03×10⁻⁷ |
| 强直 | 10.48 | 5.92 | 4.56 | 2.11×10⁻⁷ |
| 运动徐缓 | 24.00 | 16.00 | 8.00 | 8.43×10⁻⁶ |
| 震颤 | 6.84 | 1.04 | 5.80 | 0.000236 |
| 步态与平衡三项合计 | 5.28 | 4.32 | 0.96 | 0.001067 |

25/25 名患者的运动总分下降。该方向计数未使用预设临床重要改善阈值。 [临床配对评分结果](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/58bb1ad27964150cfa5765018967f4604804222f/BOLD_Microstate_Behavior_ON_OFF/reports/Behavior_ON_OFF_Report.md)

### 结论

**25 名 STN-DBS 患者在 ON 条件下运动评分整体显著降低，其中运动徐缓和震颤贡献了较多的平均减分。**

### 解释

运动总分、强直、运动徐缓和震颤的 ON/OFF 均值与 WEiDA 论文表 1 的报告数值一致。本地步态与平衡为三项合计，论文单列 Gait 采用不同条目组合。症状评分差异与脑—行为关联分别检验。 [WEiDA 原论文](https://doi.org/10.1038/s41531-026-01354-3)

---

## 十一、结论十｜微状态变化与个体运动改善尚未建立校正后的显著关联

### 方法与公式

**方法流程**

计算每名患者的微状态动态指标 ON−OFF 变化，以及临床评分 OFF−ON 改善，再采用 Spearman 相关和预设 BH-FDR 家族检验。

```math
\Delta X_i=X_i^{ON}-X_i^{OFF}
```

```math
I_i=S_i^{OFF}-S_i^{ON}
```

```math
\rho_s=
Corr\left(
Rank(\Delta X),Rank(I)
\right)
```

### 实验结果

| 分析 | 校正家族 | 显著项 |
|---|---|---:|
| Duration 变化—绝对减分 | BH20 | 0 |
| Coverage 变化—改善率 | BH20 | 0 |
| 转移概率变化—绝对减分 | BH80 | 0 |
| M4 三路径联合关联 | 置换 P=0.09429 | 未显著 |
| 基线调整模型 | BH7、Holm7 | 均为 0 |

转移概率中部分候选关联：

| 转移指标 | 临床指标 | Spearman ρ | 原始 P | BH80 q |
|---|---|---:|---:|---:|
| M4→M1 | 运动总分改善 | +0.486 | 0.01383 | 0.41432 |
| M4→M4 | 运动总分改善 | −0.448 | 0.02470 | 0.41432 |
| M4→M4 | 运动徐缓改善 | −0.488 | 0.01338 | 0.41432 |

联合模型：

```math
I_i=
\beta_0+
\beta_1\Delta P_{44,i}+
\beta_2\Delta P_{41,i}+
\beta_3\Delta P_{34,i}+
\epsilon_i
```

结果：

```math
R^2=0.259,\qquad P_{\mathrm{perm}}=0.09429
```

联合模型的 $`R^2`$ 为样本内估计。 [Round 5 历史评分关联](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/58bb1ad27964150cfa5765018967f4604804222f/BOLD_Microstate_Behavior_ON_OFF/round5/reports/M4_Clinical_Interpretation.md)

### 结论

**目前尚未发现微状态持续时间、占比或转移概率的变化与患者个体运动改善程度之间存在通过预设多重比较校正的显著关联。**

### 解释

虽然 M4→M1 增加、M4 自循环减少与运动改善表现出具有研究价值的候选相关，但校正后证据不足。

因此，现阶段不能将 M4 定义为 DBS 临床获益的预测性生物标志物。

**与 WEiDA 的对应**

这是当前两条研究线的重要差异。WEiDA 对部分状态占比、特定转移与运动改善率报告了校正后的显著关联，而我们的 BOLD 微状态分析尚未建立相同层次的临床对应。

---

## 十二、与 WEiDA 原论文的结论对照

将本地 A3 与论文的 WEiDA 结果在研究现象层面对照。 [WEiDA 原论文](https://doi.org/10.1038/s41531-026-01354-3)

| WEiDA 论文主要发现 | BOLD 微状态结果 | 判断 |
|---|---|---|
| OFF 患者存在状态动态异常 | M4 持续时间显著延长 | 疾病相关动态异常层面一致 |
| STN-DBS 使部分脑状态指标向 HC 靠近 | M4 Duration 在 ON 时向 HC 靠近 | 部分一致，指标不同 |
| STN-DBS 改变脑状态转换 | 整体 12 维转移检验显著 | 现象层面一致 |
| 特定状态转移改变 | M4 相关路径存在候选变化 | 具体路径尚未建立一一对应 |
| 动态变化与运动改善率显著相关 | 目前主要临床关联均未通过校正 | 尚未对应 |
| 局部亚稳态与功能分离用于解释转换变化 | 本报告的驻留和占用分解来自 A3 状态标签 | 等价机制尚未核实 |
| 独立 tTIS 队列获得相似结果 | 当前未完成独立队列验证 | 尚未对应 |

特别说明：两种方法均得到四个状态，但 **微状态 M1–M4 与 WEiDA 的 LMB-SM、V-VA/SM、FPC-V、SM-DM 尚未建立空间或时间的一一映射**。

比较对象为两项研究报告的科学现象和统计结论。

---

## 十三、总体结论

### 总结 1｜存在疾病相关的微状态时间组织异常

OFF 患者 M4 持续时间显著长于 HC，提示疾病状态下特定 BOLD 空间配置的连续驻留特征发生改变。

### 总结 2｜DBS ON/OFF 与微状态持续时间变化相关

ON 条件下 M2、M4 持续时间显著缩短，其中 M4 平均持续时间向 HC 参照靠近，但尚不能称为完全正常化。

### 总结 3｜ON/OFF 与整体微状态转换重组相关

患者的 12 维整体状态转移模式在原始概率尺度下存在显著配对差异，说明 DBS ON/OFF 条件对应着更广泛的脑状态转换组织变化。

### 总结 4｜M4 的变化主要体现为驻留缩短和转换组织改变

M4 自循环概率降低，占用率下降主要由持续时间缩短构成。进入、退出路径存在候选方向变化，但具体路径的校正后显著性尚未建立。

### 总结 5｜临床改善明确，但脑—行为关联证据不足

患者 ON 条件下运动评分显著降低。然而，目前尚未建立微状态变化幅度与患者运动获益幅度之间稳定的校正后统计关联。

### 总结 6｜微状态与 WEiDA 得到部分一致、部分互补的发现

两种方法均观察到疾病及 ON/OFF 条件相关的脑动态变化，但在具体状态、显著指标和临床关联上并不完全相同。

这些结果支持将 BOLD 微状态作为描述帕金森病脑动态组织的一种补充分析方法，但尚不足以声称两种方法揭示了同一个神经机制。

---

## 十四、研究局限与待验证问题

**第一，状态空间解释仍然有限。** M1–M4 的空间模板已有初步网络注释，但尚未充分验证其功能身份，不能直接对应 WEiDA 的四个状态。

**第二，部分动态特征具有数学依赖。** 自循环、持续时间、占用率及出现率来源于同一标签序列，相关变化不应被解释为多项独立机制证据。

**第三，整体显著性与单路径显著性需要区分。** 当前整体转移结果具有统计支持，具体 M4 路径沿用原家族校正，组成型 ILR 家族 BH/Holm 均为 0/5。

**第四，扫描顺序限制因果解释。** 可核实的患者扫描均为 ON 先于 OFF，因此无法充分区分刺激条件与顺序效应。

**第五，临床对应仍需进一步验证。** 原件核验支持 21/25 对的 ON 和 OFF 两端各自同日，双条件完整同次访视为 0/25 对。临床关联基于历史评分，保留为探索性分析。 [临床访视审计](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/58bb1ad27964150cfa5765018967f4604804222f/BOLD_Microstate_Behavior_ON_OFF/round4/audit/Clinical_Timing_Audit_Report.md)

M1–M4 的空间功能表征、与 WEiDA 的状态映射，以及在独立队列中的可重复性仍待验证。

---

## 最终研究结论

**基于冻结的 A3 BOLD 微状态模型，本研究在 STN-DBS 帕金森病队列中识别出疾病状态及 ON/OFF 条件相关的脑状态时间动力学差异。**

其中，M4 在 OFF 条件下表现出显著延长的连续持续时间，ON 时显著缩短并向健康参照靠近。与此同时，12 维整体转移概率向量在 ON/OFF 条件之间存在显著差异，提示大尺度 BOLD 微状态转换组织发生重组。

这些现象与 WEiDA 论文关于 STN 靶向神经调控改变大尺度脑状态动力学的部分结论相呼应，并从微状态连续驻留与离散转移的角度提供了补充观察。

但当前尚未确立微状态变化与个体临床改善程度之间经过多重校正的显著关联，也尚未证实微状态与 WEiDA 状态之间的一一对应关系。

**本阶段的证据支持冻结 A3 BOLD 微状态在本地 STN-DBS 队列中描述疾病和刺激条件相关的时序差异。群体差异以 M4 持续时间和整体转移组织最为明确，状态功能及个体临床对应仍需验证。**
