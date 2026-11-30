# STN-DBS 帕金森病 BOLD 微状态动力学研究阶段性报告

本研究用静息态 fMRI 比较同一批帕金森病患者在脑深部刺激开启（ON）和关闭（OFF）时的脑活动。**ON 时，M2 和 M4 每次连续出现的时间平均缩短了 2.23 秒和 3.07 秒。**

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

HC 指健康对照。本队列有 15 名 HC 提供影像参照，WEiDA 原论文报告了 16 名。 [WEiDA 原论文](https://doi.org/10.1038/s41531-026-01354-3)

### 1.2 微状态怎么计算

**1. 提取脑区信号**　每个时刻取各脑区的体素均值，一次扫描得到 78 列 BOLD 时序。

```math
x_{ti}=\frac{1}{|V_i|}\sum_{v\in V_i} B_v(t),\qquad
\mathbf X=(x_{ti})\in\mathbb R^{T\times78}.
```

**2. 标准化空间图**　脑区时序去线性趋势得 $`y_{ti}`$，沿时间标准化后逐帧减去空间均值。

```math
z_{ti}=\frac{y_{ti}-\bar y_i}{s_i},\qquad
u_{ti}=z_{ti}-\frac{1}{78}\sum_{j=1}^{78} z_{tj}.
```

**3. 选取训练峰**　取空间幅度 $`A_t`$ 高于前后有效帧的时刻，用其单位空间图 $`\mathbf q_t`$ 训练。

```math
A_t=\frac{\|\mathbf u_t\|_2}{\sqrt{78}},\qquad
\mathbf q_t=\frac{\mathbf u_t}{\|\mathbf u_t\|_2},\qquad
A_t>\max(A_{t-1}, A_{t+1}).
```

**4. 学习四张模板**　按人分五折（同人 ON/OFF 同折），在训练折用参与者等权的改进 K 均值将峰图聚为四类。

```math
\widehat{\mathbf M}=\arg\max_{\|\mathbf m_k\|_2=1}
\sum_{p\in\mathcal P_{\mathrm{train}}} w_p
\max_{1\le k\le4}(\mathbf q_p^{\mathsf T}\mathbf m_k)^2.
```

**5. 逐帧标注状态**　对留出扫描逐帧算空间相关绝对值，在每个连续块内选总代价最低的序列，每切换一次加 0.04。

```math
\begin{aligned}
r_{tk}&=\left|\mathbf q_t^{\mathsf T}\mathbf m_k\right|,\qquad
c_t(k)=\frac{A_t^2}{\langle A^2\rangle_{\mathrm{valid}}}(1-r_{tk}^2),\\[0pt]
\widehat{\boldsymbol\ell}_B&=\arg\min_{\boldsymbol\ell}
\left[\sum_{t\in B}c_t(\ell_t)+0.04\sum_{t,\,t+1\in B}\mathbb I(\ell_t\ne\ell_{t+1})\right].
\end{aligned}
```

**6. 汇总每次扫描**　在 $`N`$ 帧内按各态帧数 $`n_k`$、段数 $`b_k`$ 和拟合度，求占用率、平均停留时间与解释方差贡献（GEV）。

```math
C_k=\frac{n_k}{N},\qquad
D_k=2.1\,\frac{n_k}{b_k}\ \mathrm{s},\qquad
\mathrm{GEV}_k=\frac{\sum_{t:\,\hat\ell_t=k} A_t^2 r_{tk}^2}{\sum_{t\in\mathcal W}A_t^2}.
```

### 1.3 计算口径与表格读法

**差值和校正。** 同一患者的影像变化按 ON 减 OFF 计算。原始 $`P`$ 来自单项检验，BH4 和 BH36 分别表示对同一检验族中的 4 项或 36 项比较一起校正。

```math
q_{(i)}=\min\left(1,\min_{i\le j\le m}\frac{m}{j}p_{(j)}\right)
```

**符号**　$`m`$ 是该家族的检验总数，$`p_{(j)}`$ 是按从小到大排列的第 $`j`$ 个原始 P 值。$`q_{(i)}`$ 是第 $`i`$ 项的 BH 校正值，报表时还原到原检验项目，$`q\lt 0.05`$ 表示该项通过本家族校正。

**冻结 A3 的计算细节。** 每次扫描使用原有的 210 帧时间轴。五折训练、解码和统一编号依照既有结果，本次统计复用冻结标签。 [六步流程原文](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/9f28e37e7ea377ce4cb836bca52a6e5e566c1a9a/reports/BOLD_Microstate_Research_Progress_and_Methods.md#bold-微状态是怎样计算的) · [输入与滤波核查](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/2d66fb12b5883aa3a81f30c5cf9bd749d6ffaaad/V3_BOLD_Microstate_Method_Optimization/reports/input_and_filter_audit.md) · [冻结 A3 方法](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/2d66fb12b5883aa3a81f30c5cf9bd749d6ffaaad/V4_Microstate_Statistical_Significance/reports/Statistical_Methods.md) · [标签核验](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/58bb1ad27964150cfa5765018967f4604804222f/BOLD_Microstate_Behavior_ON_OFF/round4/transition/results/Transition_Run_Manifest.json)

---

## 二、结论一｜帕金森患者 OFF 状态下 M4 持续时间显著延长

### 方法与公式

先算每个人每种状态的平均持续时间，再比较 25 名 OFF 患者与 15 名健康对照。表中报告组均值之差，分布符合预定条件时用 Welch t 检验，其余情况用 Mann–Whitney U 检验。

```math
\Delta\bar D_k^{\mathrm{OFF-HC}}=\bar D_{k,\mathrm{OFF}}-\bar D_{k,\mathrm{HC}}
```

**符号**　$`k`$ 是状态编号，两项 $`\bar D`$ 分别是 OFF 患者与 HC 的组内平均持续时间。左侧差值以秒计，正值表示 OFF 组停留更久。

### 实验结果

| 状态 | HC（秒） | OFF（秒） | OFF−HC（秒） | BH4 q |
|---|---:|---:|---:|---:|
| M1 | 8.21 | 8.01 | −0.20 | 0.66485 |
| M2 | 8.30 | 10.51 | +2.21 | 0.12488 |
| M3 | 7.41 | 6.60 | −0.81 | 0.07427 |
| **M4** | **7.67** | **11.98** | **+4.31** | **0.000119** |

M4 平均差值为 4.31 秒，95% 置信区间为 2.59 至 6.06 秒。按固定头动规则删帧后，M4 仍平均长 3.62 秒（95% 置信区间 1.88 至 5.44 秒，BH4 q = 0.00175）。 [OFF–HC 持续时间报告](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/report/behavior-offhc/BOLD_Microstate_Behavior_OFF_HC/reports/Behavior_OFF_HC_Report.md)

### 结论

**OFF 患者的 M4 平均连续持续时间显著长于 HC，且在固定头动质量窗下结果仍然成立。**

![OFF 与 HC 的四态持续时间分布，以及两个窗口中 M4 的 OFF−HC 均值差](summary_figures/01_off_hc_duration.png)

*图 1　左图矩形覆盖第 25–75 百分位，横线为中位数，圆点为均值。右图横线为 M4 均值差的 95% 自助区间。*

### 解释

M4 在患者 OFF 条件下表现出更长的连续驻留，说明该空间状态的时间组织与健康对照不同。

这属于疾病相关的微状态时间特征，不代表 M4 必然是帕金森病特异性状态，也不能直接将其解释为运动抑制或某个功能网络的异常激活。

**与 WEiDA 的对应**

两种分析均发现了 OFF 患者与 HC 之间的脑状态动态异常，但 WEiDA 主要报告特定状态占比的异常，本研究的主要阳性指标是 M4 持续时间。

---

## 三、结论二｜ON 条件下 M2、M4 持续时间显著缩短

### 方法与公式

分别计算每名患者四种状态的 ON/OFF 持续时间差，再根据各态配对差值的分布使用双侧配对 t 检验或 Wilcoxon 符号秩检验，对四态一起做 BH 校正。

```math
\begin{aligned}
\Delta D_{p,k} &= D_{p,k}^{\mathrm{ON}}-D_{p,k}^{\mathrm{OFF}} \\[2pt]
\overline{\Delta D}_k &= \frac{1}{n}\sum_{p=1}^{n}\Delta D_{p,k}
\end{aligned}
```

**符号**　$`p`$ 表示患者，$`k`$ 表示状态，$`D_{p,k}`$ 是该患者在所标条件下的平均段长。$`\Delta D_{p,k}`$ 是患者的配对变化，负值表示 ON 时缩短。横线表示对 $`n=25`$ 名患者求平均。

### 实验结果

| 状态 | OFF（秒） | ON（秒） | ON−OFF（秒） | BH4 q |
|---|---:|---:|---:|---:|
| M1 | 8.01 | 8.09 | +0.08 | 0.9067 |
| **M2** | **10.51** | **8.28** | **−2.23** | **0.04375** |
| M3 | 6.60 | 7.95 | +1.35 | 0.06871 |
| **M4** | **11.98** | **8.92** | **−3.07** | **0.006415** |

25 名患者中，19 人的 M4 持续时间缩短，6 人延长。配对差值先用原始精度计算，再四舍五入显示。

### 结论

**DBS ON 条件下，M2 和 M4 的平均连续持续时间显著缩短，其中 M4 的变化更明确。**

![四态持续时间的 ON−OFF 配对均差、区间与变化方向人数](summary_figures/02_on_off_duration.png)

*图 2　左图显示配对均差及 95% 自助区间，右图按状态统计持续时间缩短或延长的人数。*

### 解释

ON 条件与 M2、M4 的连续驻留特征变化有关。它说明特定 BOLD 空间模式的连续停留时间发生改变，脑功能改善与灵活性需要相应的测量证据。

**与 WEiDA 的对应**

两种方法均观察到 ON/OFF 条件下的脑状态时间动力学变化。但 WEiDA 未报告持续时间的显著正常化，因此本研究的 M2、M4 结果属于互补发现，而不是对该项指标的直接复现。

---

## 四、结论三｜ON 条件下 M4 持续时间向 HC 参照靠近

### 方法与公式

15 名健康对照的 M4 平均持续时间为 7.67 秒。对每名患者，分别算 ON 和 OFF 的 M4 持续时间与此均值相差多少秒，再比较这两个距离。

```math
\begin{aligned}
d_p^{\mathrm{OFF}} &= \left|D_{p,4}^{\mathrm{OFF}}-\bar D_{4,\mathrm{HC}}\right| \\[2pt]
d_p^{\mathrm{ON}} &= \left|D_{p,4}^{\mathrm{ON}}-\bar D_{4,\mathrm{HC}}\right| \\[2pt]
\Delta d_p &= d_p^{\mathrm{OFF}}-d_p^{\mathrm{ON}}
\end{aligned}
```

**符号**　$`D_{p,4}`$ 是患者 $`p`$ 的 M4 平均持续时间，$`\bar D_{4,\mathrm{HC}}`$ 是健康对照的 M4 均值。$`d_p`$ 是竖线内差值的绝对值，上标表示刺激条件。$`\Delta d_p`$ 为正表示 ON 时更接近健康参照。

### 实验结果

| 指标 | 结果 |
|---|---:|
| HC M4 均值 | 7.67 秒 |
| OFF 平均个体距离 | 4.65 秒 |
| ON 平均个体距离 | 2.01 秒 |
| 平均距离减少 | 2.64 秒 |
| 平均距离减少的 95% 自助法置信区间 | 1.13 至 4.22 秒 |
| 向 HC 均值靠近 | 18/25 人 |

按表中均值计算，$`4.65-2.01=2.64`$ 秒。

### 结论

**ON 条件下，M4 持续时间在个体平均层面向 HC 参照靠近。**

![M4 距 HC 均值的平均绝对距离，以及 18 人更近和 7 人更远的分布](summary_figures/03_m4_hc_distance.png)

*图 3　每名患者分别计算 ON 和 OFF 时距 HC 均值的绝对差。左图汇总距离，右图汇总变化方向。*

### 解释

M4 的疾病相关持续时间差异在 ON 条件下有所减小。

该方向与 WEiDA 部分动态指标向健康参照靠近的现象相似。此处估计量是单个持续时间指标与 HC 均值的绝对距离，统计等效性尚未判定。 [Round 2 健康参照报告](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/58bb1ad27964150cfa5765018967f4604804222f/BOLD_Microstate_Behavior_ON_OFF/round2/reports/ON_OFF_Round2_Report.md)

---

## 五、结论四｜ON/OFF 条件下整体微状态转换组织显著改变

### 方法与公式

在同一连续有效时间段内，对每一帧都记录紧接着的下一帧去了哪个状态，段末无下一帧时停止计数。四种起点各有四种去向，形成一张 4 行 4 列的表。

```math
P_{ij}=\frac{N_{ij}}{\sum_{k=1}^{4}N_{ik}}
```

**符号**　$`i`$ 是当前状态，$`j`$ 是下一帧的状态，$`N_{ij}`$ 数同一有效段内这样的相邻帧对。分母让 $`k`$ 遍历四个可能去向，包含仍停在 $`i`$ 的次数。$`P_{ij}`$ 是从 $`i`$ 出发下一帧到 $`j`$ 的概率。

对每名患者计算 12 条非对角路径的 ON−OFF 概率差，将它们放在同一个向量中，用固定比例收缩协方差。

```math
\begin{aligned}
\Delta P_{p,ij} &= P_{p,ij}^{\mathrm{ON}}-P_{p,ij}^{\mathrm{OFF}} \\[2pt]
\boldsymbol\delta_p &= (\Delta P_{p,ij})_{i\ne j} \\[2pt]
\bar{\boldsymbol\delta} &= \frac{1}{n}\sum_{p=1}^{n}\boldsymbol\delta_p \\[2pt]
\widehat\Sigma_\alpha &= (1-\alpha)\widehat\Sigma
+\frac{\alpha\,\mathrm{tr}(\widehat\Sigma)}{12}I_{12}
\end{aligned}
```

**符号**　$`\boldsymbol\delta_p`$ 是患者 $`p`$ 的 12 维配对差向量，$`\bar{\boldsymbol\delta}`$ 是 $`n=25`$ 人的平均向量。$`\widehat\Sigma`$ 是这些向量的样本协方差，$`\mathrm{tr}`$ 是对角线之和，$`I_{12}`$ 是 12 维单位矩阵。$`\alpha=0.10`$ 是固定收缩比例。

把同一患者的 12 个差值一起翻转符号，每次置换都重估协方差，并计算平方 Wald 统计量。

```math
\begin{aligned}
W_{\mathrm{obs}} &= n\,\bar{\boldsymbol\delta}^{\mathsf T}
  \widehat\Sigma_\alpha^{+}\bar{\boldsymbol\delta} \\[2pt]
p_{\mathrm{perm}} &= \frac{1+\sum_{b=1}^{B}\mathbf 1(W_b\ge W_{\mathrm{obs}}-\epsilon)}{B+1}
\end{aligned}
```

**符号**　上标 $`\mathsf T`$ 表示转置，上标 $`+`$ 表示按冻结代码计算的谱伪逆，本次主模型满秩，等于通常的逆矩阵。$`W_b`$ 是第 $`b`$ 次置换的统计量，$`\epsilon=10^{-12}`$ 是比较时的数值容差。$`B=10000`$ 次置换中有 17 次达到观察值，右尾置换 P 值为 $`18/10001\approx0.00180`$，用于检验任一方向的整体变化。

### 实验结果

| 指标 | 结果 |
|---|---:|
| 配对患者 | 25 |
| 转移维度 | 12 |
| Wald 统计量 | 57.581 |
| 置换次数 | 10,000 |
| 原始 P | **0.001800** |
| 整体变化向量长度 | 0.0999 |
| 向量长度的 95% 置信区间 | 0.0769 至 0.1519 |

收缩参数取 0、0.05、0.10 和 0.20 时，对应的原始 P 分别为 0.00610、0.00270、0.00180 和 0.00150。

Round 5 整体主检验家族只有一项，BH q 与 Holm P 均为 0.00180。V6 在同一队列与冻结标签上的整体检验原始 P 也为 0.00180。Round 4 单路径家族的 BH 和 Holm 各通过 0/36 项。 [Round 4 路径报告](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/58bb1ad27964150cfa5765018967f4604804222f/BOLD_Microstate_Behavior_ON_OFF/round4/transition/reports/A3_Transition_Dynamics_Report.md)

### 结论

**在原始转移概率尺度下，25 名患者的整体 12 维微状态转移模式在 ON/OFF 条件之间存在显著差异。**

![四态的 OFF、ON 转移概率及 12 条非对角路径的配对差值热图](summary_figures/04_transition_matrices.png)

*图 4　右图以百分点表示 ON−OFF。整体 P 值对应 12 条非对角路径的联合检验，原 36 项单路径比较中 0 项通过 BH 校正。*

### 解释

置换检验支持联合向量在 ON/OFF 条件间发生变化。各路径的方向、幅度和校正证据见 Round 4 路径报告。

**与 WEiDA 的对应**

两项研究均观察到神经调控条件相关的脑状态转换重组。WEiDA 主要定位了特定路径，本研究则获得了多维整体转移组织变化的统计证据。

---

## 六、结论五｜M4 的维持、进入和退出表现出方向性重组

### 方法与公式

当前帧是 M4 时，可以问两个不同的问题。第一个是下一帧有多大概率仍是 M4，第二个是已经离开 M4 时有多大概率去了 M1。两者的分母不同。

```math
P_{44}=\frac{N_{44}}{N_{41}+N_{42}+N_{43}+N_{44}}
```

**符号**　$`N_{4j}`$ 是当前帧为 M4、下一帧为状态 $`j`$ 的次数。$`P_{44}`$ 是下一帧仍为 M4 的概率，分母涵盖从 M4 出发的全部有效帧对。

```math
P_{41}^{\mathrm{exit}}=\frac{N_{41}}{N_{41}+N_{42}+N_{43}}
```

**符号**　上标 $`\mathrm{exit}`$ 表示已经离开 M4，$`P_{41}^{\mathrm{exit}}`$ 是这些离开事件中下一帧为 M1 的比例。

```math
\begin{aligned}
P_{i4} &= \frac{N_{i4}}{\sum_{j=1}^{4}N_{ij}} \\[2pt]
P_{\mathrm{leave},4} &= 1-P_{44}
\end{aligned}
```

**符号**　$`P_{i4}`$ 是从状态 $`i`$ 进入 M4 的概率，$`i`$ 依次取 1、2、3，分母各用该来源状态的全部有效帧对。$`P_{\mathrm{leave},4}`$ 是从 M4 离开的总概率，与 M4 自循环概率之和为 1。

### 实验结果

**1. M4 自循环**

| HC | OFF | ON | ON−OFF（百分点） |
|---:|---:|---:|---:|
| 72.31% | 80.55% | 75.29% | −5.25 |

ON 减 OFF 的平均变化为 −5.25 个百分点，95% 置信区间为 −8.762 至 −1.645 个百分点。25 对中有 17 对的 M4 自循环概率和持续时间同时下降。该区间用于描述配对变化的大小。

**2. M4 退出后的去向**

| 退出方向 | OFF | ON | 变化（百分点） |
|---|---:|---:|---:|
| M4→M1 | 27.57% | 42.50% | +14.93 |
| M4→M2 | 44.13% | 31.98% | −12.14 |
| M4→M3 | 28.30% | 25.52% | −2.78 |

**3. 进入 M4 的路径**

| 路径 | OFF | ON | 变化（百分点） | 原 BH36 q |
|---|---:|---:|---:|---:|
| M1→M4 | 12.64% | 8.71% | −3.93 | 0.08084 |
| M2→M4 | 10.69% | 12.35% | +1.66 | 0.63817 |
| M3→M4 | 15.64% | 10.03% | −5.60 | 0.08084 |

采用完整 WEiDA 分母的 M4→M1 概率从 OFF 的 5.37% 增至 ON 的 11.03%，原 BH36 q=0.08084。

### 结论

**ON 条件下 M4 自循环概率降低，并表现出向 M1 转移增加、M1/M3 进入 M4 减少的候选变化方向。**

![M4 的自循环概率、进入路径的变化和离开后去往各状态的比例](summary_figures/05_m4_entry_exit.png)

*图 5　A、B 按来源状态的全部有效帧对计算。C 的分母只包括已离开 M4 的帧对，三种去向合计 100%。*

### 解释

M4 自循环下降与连续驻留缩短来自同一标签序列。自循环与总离开概率在数学上互补。退出后最常见的组均值去向从 OFF 的 M2 变为 ON 的 M1。完整行分母和退出条件分母各有一个 36 项路径家族，两家族均无 BH 或 Holm 通过项。进入和退出方向保留为候选线索。 [M4 动力学与配对效应](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/58bb1ad27964150cfa5765018967f4604804222f/BOLD_Microstate_Behavior_ON_OFF/round5/reports/Round5_M4_Mechanistic_Report.md)

---

## 七、结论六｜M4 占用率降低主要由连续驻留时间缩短构成

### 方法与公式

占用率是该状态帧数占全部有效帧的比例，出现率是该状态的连续段数除以总有效时间。在同一窗口内计算时，两者与平均段长满足下式。

```math
\begin{aligned}
O_k &= \frac{R_k}{\tau F} \\[2pt]
C_k &= \frac{F_k}{F}=D_k\cdot O_k
\end{aligned}
```

**符号**　$`F_k`$、$`F`$ 分别是状态 $`k`$ 和全部状态的有效帧数，$`R_k`$ 是该状态的段数，$`\tau`$ 是 2.1 秒。$`D_k`$ 按秒/段计，$`O_k`$ 按段/秒计，$`C_k`$ 是 0 到 1 的比例。以段/分钟显示的出现率等于 $`60O_k`$，代入乘积前要换回段/秒。

对每个人，先算 ON 与 OFF 两个条件的平均出现率和平均持续时间，再把占用率变化拆成两部分。

```math
\begin{aligned}
\bar O_k &= (O_k^{\mathrm{ON}}+O_k^{\mathrm{OFF}})/2 \\[2pt]
\bar D_k &= (D_k^{\mathrm{ON}}+D_k^{\mathrm{OFF}})/2 \\[2pt]
\Delta D_k &= D_k^{\mathrm{ON}}-D_k^{\mathrm{OFF}} \\[2pt]
\Delta O_k &= O_k^{\mathrm{ON}}-O_k^{\mathrm{OFF}} \\[2pt]
\Delta C_k &= \bar O_k\cdot\Delta D_k+\bar D_k\cdot\Delta O_k
\end{aligned}
```

**符号**　$`\Delta`$ 表示同一患者的 ON 减 OFF，横线表示该患者两个条件的算术平均。最后一行的第一项是持续时间的贡献，第二项是出现率的贡献。表中数值先逐人分解，再取 25 人的平均，换算为百分点。

### 实验结果

| M4 指标 | OFF | ON |
|---|---:|---:|
| 持续时间 | 11.98 秒 | 8.92 秒 |
| 占用率 | 37.02% | 28.82% |
| 出现率（表中按分钟展示） | 1.85 段/分钟 | 1.89 段/分钟 |

两部分对占用率变化的贡献如下。

| 分量 | 对占用率的贡献（百分点） |
|---|---:|
| 持续时间变化 | −9.91 |
| 出现率变化 | +1.72 |
| 合计 | −8.19 |

### 结论

**M4 占用率在 ON 条件下平均下降约 8.19 个百分点，驻留时间缩短是占用减少的主要算术分量，出现率变化较小。**

![M4 占用率从 OFF 到 ON 的变化，分为驻留时间和出现率两部分](summary_figures/06_m4_coverage.png)

*图 6　两端柱为占用率，中间柱为配对变化的算术分量，单位为百分点。各分量先按每名患者的原始精度计算，再取均值。*

### 解释

本分解适用于同一冻结标签序列，反映持续时间和出现率如何共同构成占用变化。生理机制需要独立验证。 [Round 5 M4 分解](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/58bb1ad27964150cfa5765018967f4604804222f/BOLD_Microstate_Behavior_ON_OFF/round5/reports/Round5_M4_Mechanistic_Report.md)

---

## 八、与 WEiDA 原论文的结论对照

将本地 A3 与论文的 WEiDA 结果在研究现象层面对照。 [WEiDA 原论文](https://doi.org/10.1038/s41531-026-01354-3)

| WEiDA 论文主要发现 | BOLD 微状态结果 | 判断 |
|---|---|---|
| OFF 患者存在状态动态异常 | M4 持续时间显著延长 | 疾病相关动态异常层面一致 |
| STN-DBS 使部分脑状态指标向 HC 靠近 | M4 持续时间在 ON 时向 HC 靠近 | 部分一致，指标不同 |
| STN-DBS 改变脑状态转换 | 整体 12 维转移检验显著 | 现象层面一致 |
| 特定状态转移改变 | M4 相关路径存在候选变化 | 具体路径尚未建立一一对应 |
| 局部亚稳态与功能分离用于解释转换变化 | 本报告的驻留和占用分解来自 A3 状态标签 | 等价机制尚未核实 |
| 独立 tTIS 队列获得相似结果 | 当前未完成独立队列验证 | 尚未对应 |

特别说明：两种方法均得到四个状态，但 **微状态 M1–M4 与 WEiDA 的 LMB-SM、V-VA/SM、FPC-V、SM-DM 尚未建立空间或时间的一一映射**。

比较对象为两项研究报告的科学现象和统计结论。

---

## 九、总体结论

### 总结 1｜存在疾病相关的微状态时间组织异常

OFF 患者 M4 持续时间显著长于 HC，提示疾病状态下特定 BOLD 空间配置的连续驻留特征发生改变。

### 总结 2｜DBS ON/OFF 与微状态持续时间变化相关

ON 条件下 M2、M4 持续时间显著缩短，其中 M4 平均持续时间向 HC 参照靠近，但尚不能称为完全正常化。

### 总结 3｜ON/OFF 与整体微状态转换重组相关

患者的 12 维整体状态转移模式在原始概率尺度下存在显著配对差异，说明 DBS ON/OFF 条件对应着更广泛的脑状态转换组织变化。

### 总结 4｜M4 的变化主要体现为驻留缩短和转换组织改变

M4 自循环概率降低，占用率下降主要由持续时间缩短构成。进入、退出路径存在候选方向变化，但具体路径的校正后显著性尚未建立。

### 总结 5｜微状态与 WEiDA 得到部分一致、部分互补的发现

两种方法均观察到疾病及 ON/OFF 条件相关的脑动态变化，涉及的具体状态和显著指标有所不同。

这些结果支持将 BOLD 微状态作为描述帕金森病脑动态组织的一种补充分析方法，但尚不足以声称两种方法揭示了同一个神经机制。

---

## 十、研究局限与待验证问题

**第一，状态空间解释仍然有限。** M1–M4 的空间模板已有初步网络注释，但尚未充分验证其功能身份，不能直接对应 WEiDA 的四个状态。

**第二，部分动态特征具有数学依赖。** 自循环、持续时间、占用率及出现率来源于同一标签序列，相关变化不应被解释为多项独立机制证据。

**第三，整体显著性与单路径显著性需要区分。** 原始概率尺度下的整体转移差异有统计支持。具体 M4 路径均未通过原 36 项路径家族的多重比较校正。

**第四，扫描顺序限制因果解释。** 25 对扫描中，24 对先 ON 后 OFF，另 1 对顺序未知，因此难以区分刺激条件与扫描顺序的影响。

M1–M4 的空间功能表征、与 WEiDA 的状态映射，以及在独立队列中的可重复性仍待验证。

---

## 最终研究结论

**基于冻结的 A3 BOLD 微状态模型，本研究在 STN-DBS 帕金森病队列中识别出疾病状态及 ON/OFF 条件相关的脑状态时间动力学差异。**

其中，M4 在 OFF 条件下表现出显著延长的连续持续时间，ON 时显著缩短并向健康参照靠近。在原始概率尺度上，12 维整体转移概率向量在 ON/OFF 条件之间也存在显著差异，提示大尺度 BOLD 微状态转换组织发生重组。

这些现象与 WEiDA 论文关于 STN 靶向神经调控改变大尺度脑状态动力学的部分结论相呼应，并从微状态连续驻留与离散转移的角度提供了补充观察。

微状态 M1–M4 与 WEiDA 各状态之间的对应关系仍待验证。

**本阶段的证据支持冻结 A3 BOLD 微状态在本地 STN-DBS 队列中描述疾病和刺激条件相关的时序差异。群体差异以 M4 持续时间和整体转移组织最为明确，各状态的功能含义仍需验证。**
