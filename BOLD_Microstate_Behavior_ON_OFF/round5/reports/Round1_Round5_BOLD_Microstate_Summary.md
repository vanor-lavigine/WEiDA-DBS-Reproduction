# STN-DBS 帕金森病 BOLD 微状态动力学研究阶段性报告

本研究用静息态 fMRI 比较同一批帕金森病患者在脑深部刺激开启（ON）和关闭（OFF）时的脑活动。**ON 时，M2 和 M4 每次连续出现的时间平均缩短了 2.23 秒和 3.07 秒。** 患者的运动总分也平均下降了 20.68 分，但微状态变化幅度与个人运动改善幅度的关联均未通过预设的多重比较校正。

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

HC 指健康对照。本队列有 15 名 HC 提供影像参照，WEiDA 原论文报告了 16 名。项目中的 HC 评分零值是描述性约定，原始运动评估记录待核实。脑—行为关联使用患者的 ON/OFF 配对历史评分。 [临床访视审计](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/58bb1ad27964150cfa5765018967f4604804222f/BOLD_Microstate_Behavior_ON_OFF/round4/audit/Clinical_Timing_Audit_Report.md) · [WEiDA 原论文](https://doi.org/10.1038/s41531-026-01354-3)

### 1.2 微状态怎么计算

**方法流程：** 将 BOLD 信号转换为 78 个脑区的时间序列，计算 GFP 峰值，使用五折折外训练生成四张空间模板，逐帧解码并统一状态编号，最后提取时间动力学指标。

M1–M4 是四种 78 维**空间模式**；每次扫描对每帧分配一个状态标签，标签随时间的变化才是微状态序列。空间模板整体反号不影响极性不敏感的匹配结果。

#### 第一步　提取 78 个 ROI 的 BOLD 时间序列

对预处理后的 BOLD 影像按 AAL78 图谱提取各 ROI 的体素均值，之后沿用冻结流程中的 0.01–0.08 Hz 信号口径、去趋势和标准化。

$$
x_{t,r}=\frac{1}{|V_r|}\sum_{v\in V_r}b_{t,v},
\qquad X=(x_{t,r})\in\mathbb{R}^{T\times78}
$$

**符号：** $t$ 是帧号，$r\in\{1,\ldots,78\}$ 是脑区编号，$V_r$ 是该脑区的体素集合，$b_{t,v}$ 为体素信号，$x_{t,r}$ 为 ROI 均值，$T$ 为扫描时间点数。TR 为 2.1 秒。此式表示 ROI 提取，不意味着重新滤波已滤波的体素图像。

#### 第二步　计算 GFP 并选择峰值帧

对每个 ROI 在有效连续段内去趋势、在扫描内按时间标准化为 $y_{t,r}$，计算一帧的空间标准差，仅选取严格高于前后相邻有效帧的局部峰用于训练。

$$
\begin{aligned}
\bar y_t&=\frac{1}{78}\sum_{r=1}^{78}y_{t,r},\\
g_t&=\sqrt{\frac{1}{78}\sum_{r=1}^{78}(y_{t,r}-\bar y_t)^2},\\
t\in\mathcal T_{\mathrm{peak}}
&\iff g_t>g_{t-1}\ \text{且}\ g_t>g_{t+1}.
\end{aligned}
$$

**符号：** $\bar y_t$ 是该帧的 ROI 空间均值，$g_t$ 为全局场功率（GFP），$\mathcal T_{\mathrm{peak}}$ 为峰值时间点集合。前后两帧必须属于同一连续有效段。

#### 第三步　从峰值帧训练四张空间模板

对每个峰值脑图进行空间去均值与 L2 归一化，以空间相关系数平方和 GFP 峰权重衡量模板拟合，并将同一患者的 ON/OFF 放在同一留出折。

$$
\begin{aligned}
\widetilde{\boldsymbol y}_t
&=\frac{\boldsymbol y_t-\bar y_t\boldsymbol 1}
{\|\boldsymbol y_t-\bar y_t\boldsymbol 1\|_2},\\
c_{m,k}&=\operatorname{corr}
(\widetilde{\boldsymbol y}_m,\boldsymbol M_k),\\
Q&=\frac{\displaystyle\sum_{m=1}^{M}a_m\max_{1\le k\le4}c_{m,k}^{\,2}}
{\displaystyle\sum_{m=1}^{M}a_m}.
\end{aligned}
$$

**符号：** $\boldsymbol M_k\in\mathbb R^{78}$ 为第 $k$ 张空间模板，$m$ 为峰值帧编号，$M$ 为训练峰值总数，$c_{m,k}$ 为 Pearson 空间相关，$a_m$ 为训练权重。每位受试者的总训练权重为 1，同一患者的 ON/OFF 各占 0.5，再分配给峰值帧。$Q$ 是加权拟合分数，相关平方使模板整体正负号不改变得分。

#### 第四步　使用动态规划逐帧解码

对留出扫描的每个连续有效块，联合最小化逐帧模板拟合误差与状态切换惩罚，得到该块的最优标签序列。

$$
\begin{aligned}
\boldsymbol z_B^{\,*}
&=\underset{\boldsymbol z_B\in\{1,2,3,4\}^{|B|}}{\arg\min}L_B(\boldsymbol z_B),\\
L_B(\boldsymbol z_B)
&=\sum_{t\in B}w_t(1-c_{t,z_t}^{\,2})
+\lambda\!\!\sum_{\substack{t\in B\\t-1\in B}}
\mathbf1(z_t\ne z_{t-1}),\\
w_t&=\frac{g_t^2}
{\displaystyle\frac{1}{F}\sum_{u\in\mathcal T_{\mathrm{valid}}}g_u^2},
\qquad\lambda=0.04.
\end{aligned}
$$

**符号：** $B$ 是连续有效时间块，$z_t\in\{1,2,3,4\}$ 是候选状态标签，$c_{t,z_t}$ 为该帧与所选模板的空间相关，$w_t$ 为本扫描 GFP 平方归一化权重，$F$ 是有效帧数。指示函数 $\mathbf1(\cdot)$ 在相邻标签不同时为 1；不同有效块之间不累计切换次数。

#### 第五步　五折模板统一 M1–M4 编号

将各折的四张模板与第 0 折的参考模板做一一匹配，以绝对空间相关总和最大的映射统一状态编号。

$$
\begin{aligned}
h_{k,j}&=\operatorname{corr}
(\boldsymbol M_k^{(\mathrm{fold})},\boldsymbol M_j^{(0)}),\\
\pi^*&=\underset{\pi\in\mathfrak S_4}{\arg\max}
\sum_{k=1}^{4}|h_{k,\pi(k)}|,\\
s_t&=\pi^*(z_t).
\end{aligned}
$$

**符号：** $\mathfrak S_4$ 为四个状态的一一排列集合，$\pi^*(k)$ 为本折状态 $k$ 对应的参考编号，$s_t$ 为统一后的状态标签。本研究复用已冻结的匹配及质量门槛，不重新训练或重新匹配。

#### 第六步　从标签序列提取时间动力学

把每个状态的相邻有效帧合并为连续段，缺帧和状态改变均构成分段边界，据此计算平均持续时间、占用率、出现率与转移概率。

$$
\begin{aligned}
D_k&=\frac{F_k\,\mathrm{TR}}{R_k}
&&\text{(平均持续时间，秒)},\\
C_k&=\frac{F_k}{F}
&&\text{(占用率)},\\
O_k&=\frac{R_k}{F\,\mathrm{TR}}
&&\text{(出现率，段/秒)},\\
C_k&=D_k\,O_k
&&\text{(同一窗口下的恒等式)},\\
P_{ij}&=\frac{N_{ij}}{\sum_{j'=1}^{4}N_{ij'}}
&&\text{(包含自循环的转移概率)}.
\end{aligned}
$$

**符号：** $F_k$ 为状态 $k$ 的有效帧数，$R_k$ 为其连续段数，$F=\sum_k F_k$ 为全部有效帧数，$N_{ij}$ 是同一连续有效块内从状态 $i$ 到状态 $j$ 的相邻标签对数。无可计算分母时对应指标记为未定义。若出现率显示为“段/分钟”，需使用 $60O_k$。

### 1.3 计算口径与表格读法

**差值怎么看。** 同一患者的影像差值按 ON 减 OFF 计算，负数表示 ON 时该指标较小；运动改善按 OFF 减 ON 计算，正数表示评分下降。原始 $P$ 为单项检验结果，$q$ 为同一预设检验家族中的 BH-FDR 校正值。BH4、BH20、BH36、BH80 的检验家族不同，不应混用。

$
q_{(i)}=\min\left\{1,\ \min_{j\ge i}\frac{m}{j}p_{(j)}\right\},
\qquad p_{(1)}\le\cdots\le p_{(m)}.
$

**符号：** $m$ 为预先规定的检验总数，$i$ 为升序排列位置。报告 $q<0.05$ 时，表示该项通过对应家族的 BH-FDR 校正。

**复核 A3 时用到的细节。** 每次扫描保留原有的 210 帧时间轴，仅分析有效帧。 [输入与滤波核查](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/2d66fb12b5883aa3a81f30c5cf9bd749d6ffaaad/V3_BOLD_Microstate_Method_Optimization/reports/input_and_filter_audit.md) · [冻结 A3 方法](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/2d66fb12b5883aa3a81f30c5cf9bd749d6ffaaad/V4_Microstate_Statistical_Significance/reports/Statistical_Methods.md) · [标签核验](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/58bb1ad27964150cfa5765018967f4604804222f/BOLD_Microstate_Behavior_ON_OFF/round4/transition/results/Transition_Run_Manifest.json)

- F1 和 N0 用于处理信号。每个连续有效段先去线性趋势和均值，各脑区再在扫描内做时间标准化。比较脑图形状时，每帧减去 78 区的平均值，再缩放到单位长度。
- G1 用于学习模板。每位受试者的总训练权重为 1，患者的 ON 和 OFF 各占 0.5，每次扫描再把自身权重均分给峰值帧。
- S1 用动态规划逐段求出第四步的最小代价序列，缺帧两侧分别标记。

---

## 二、结论一｜帕金森患者 OFF 状态下 M4 持续时间显著延长

### 方法与公式

先算每个人每种状态的平均持续时间，再比较 25 名 OFF 患者与 15 名健康对照。表中报告组均值之差，分布符合预定条件时用 Welch t 检验，其余情况用 Mann–Whitney U 检验。

$$
\Delta\bar D_k^{\,\mathrm{OFF-HC}}
=\bar D_{k,\mathrm{OFF}}-\bar D_{k,\mathrm{HC}}
$$

**符号**　# STN-DBS 帕金森病 BOLD 微状态动力学研究阶段性报告

本研究用静息态 fMRI 比较同一批帕金森病患者在脑深部刺激开启（ON）和关闭（OFF）时的脑活动。**ON 时，M2 和 M4 每次连续出现的时间平均缩短了 2.23 秒和 3.07 秒。** 患者的运动总分也平均下降了 20.68 分，但微状态变化幅度与个人运动改善幅度的关联均未通过预设的多重比较校正。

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

HC 指健康对照。本队列有 15 名 HC 提供影像参照，WEiDA 原论文报告了 16 名。项目中的 HC 评分零值是描述性约定，原始运动评估记录待核实。脑—行为关联使用患者的 ON/OFF 配对历史评分。 [临床访视审计](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/58bb1ad27964150cfa5765018967f4604804222f/BOLD_Microstate_Behavior_ON_OFF/round4/audit/Clinical_Timing_Audit_Report.md) · [WEiDA 原论文](https://doi.org/10.1038/s41531-026-01354-3)

### 1.2 微状态怎么计算

**方法流程：** 将 BOLD 信号转换为 78 个脑区的时间序列，计算 GFP 峰值，使用五折折外训练生成四张空间模板，逐帧解码并统一状态编号，最后提取时间动力学指标。

M1–M4 是四种 78 维**空间模式**；每次扫描对每帧分配一个状态标签，标签随时间的变化才是微状态序列。空间模板整体反号不影响极性不敏感的匹配结果。

#### 第一步　提取 78 个 ROI 的 BOLD 时间序列

对预处理后的 BOLD 影像按 AAL78 图谱提取各 ROI 的体素均值，之后沿用冻结流程中的 0.01–0.08 Hz 信号口径、去趋势和标准化。

$$
x_{t,r}=\frac{1}{|V_r|}\sum_{v\in V_r}b_{t,v},
\qquad X=(x_{t,r})\in\mathbb{R}^{T\times78}
$$

**符号：** $t$ 是帧号，$r\in\{1,\ldots,78\}$ 是脑区编号，$V_r$ 是该脑区的体素集合，$b_{t,v}$ 为体素信号，$x_{t,r}$ 为 ROI 均值，$T$ 为扫描时间点数。TR 为 2.1 秒。此式表示 ROI 提取，不意味着重新滤波已滤波的体素图像。

#### 第二步　计算 GFP 并选择峰值帧

对每个 ROI 在有效连续段内去趋势、在扫描内按时间标准化为 $y_{t,r}$，计算一帧的空间标准差，仅选取严格高于前后相邻有效帧的局部峰用于训练。

$$
\begin{aligned}
\bar y_t&=\frac{1}{78}\sum_{r=1}^{78}y_{t,r},\\
g_t&=\sqrt{\frac{1}{78}\sum_{r=1}^{78}(y_{t,r}-\bar y_t)^2},\\
t\in\mathcal T_{\mathrm{peak}}
&\iff g_t>g_{t-1}\ \text{且}\ g_t>g_{t+1}.
\end{aligned}
$$

**符号：** $\bar y_t$ 是该帧的 ROI 空间均值，$g_t$ 为全局场功率（GFP），$\mathcal T_{\mathrm{peak}}$ 为峰值时间点集合。前后两帧必须属于同一连续有效段。

#### 第三步　从峰值帧训练四张空间模板

对每个峰值脑图进行空间去均值与 L2 归一化，以空间相关系数平方和 GFP 峰权重衡量模板拟合，并将同一患者的 ON/OFF 放在同一留出折。

$$
\begin{aligned}
\widetilde{\boldsymbol y}_t
&=\frac{\boldsymbol y_t-\bar y_t\boldsymbol 1}
{\|\boldsymbol y_t-\bar y_t\boldsymbol 1\|_2},\\
c_{m,k}&=\operatorname{corr}
(\widetilde{\boldsymbol y}_m,\boldsymbol M_k),\\
Q&=\frac{\displaystyle\sum_{m=1}^{M}a_m\max_{1\le k\le4}c_{m,k}^{\,2}}
{\displaystyle\sum_{m=1}^{M}a_m}.
\end{aligned}
$$

**符号：** $\boldsymbol M_k\in\mathbb R^{78}$ 为第 $k$ 张空间模板，$m$ 为峰值帧编号，$M$ 为训练峰值总数，$c_{m,k}$ 为 Pearson 空间相关，$a_m$ 为训练权重。每位受试者的总训练权重为 1，同一患者的 ON/OFF 各占 0.5，再分配给峰值帧。$Q$ 是加权拟合分数，相关平方使模板整体正负号不改变得分。

#### 第四步　使用动态规划逐帧解码

对留出扫描的每个连续有效块，联合最小化逐帧模板拟合误差与状态切换惩罚，得到该块的最优标签序列。

$$
\begin{aligned}
\boldsymbol z_B^{\,*}
&=\underset{\boldsymbol z_B\in\{1,2,3,4\}^{|B|}}{\arg\min}L_B(\boldsymbol z_B),\\
L_B(\boldsymbol z_B)
&=\sum_{t\in B}w_t(1-c_{t,z_t}^{\,2})
+\lambda\!\!\sum_{\substack{t\in B\\t-1\in B}}
\mathbf1(z_t\ne z_{t-1}),\\
w_t&=\frac{g_t^2}
{\displaystyle\frac{1}{F}\sum_{u\in\mathcal T_{\mathrm{valid}}}g_u^2},
\qquad\lambda=0.04.
\end{aligned}
$$

**符号：** $B$ 是连续有效时间块，$z_t\in\{1,2,3,4\}$ 是候选状态标签，$c_{t,z_t}$ 为该帧与所选模板的空间相关，$w_t$ 为本扫描 GFP 平方归一化权重，$F$ 是有效帧数。指示函数 $\mathbf1(\cdot)$ 在相邻标签不同时为 1；不同有效块之间不累计切换次数。

#### 第五步　五折模板统一 M1–M4 编号

将各折的四张模板与第 0 折的参考模板做一一匹配，以绝对空间相关总和最大的映射统一状态编号。

$$
\begin{aligned}
h_{k,j}&=\operatorname{corr}
(\boldsymbol M_k^{(\mathrm{fold})},\boldsymbol M_j^{(0)}),\\
\pi^*&=\underset{\pi\in\mathfrak S_4}{\arg\max}
\sum_{k=1}^{4}|h_{k,\pi(k)}|,\\
s_t&=\pi^*(z_t).
\end{aligned}
$$

**符号：** $\mathfrak S_4$ 为四个状态的一一排列集合，$\pi^*(k)$ 为本折状态 $k$ 对应的参考编号，$s_t$ 为统一后的状态标签。本研究复用已冻结的匹配及质量门槛，不重新训练或重新匹配。

#### 第六步　从标签序列提取时间动力学

把每个状态的相邻有效帧合并为连续段，缺帧和状态改变均构成分段边界，据此计算平均持续时间、占用率、出现率与转移概率。

$$
\begin{aligned}
D_k&=\frac{F_k\,\mathrm{TR}}{R_k}
&&\text{(平均持续时间，秒)},\\
C_k&=\frac{F_k}{F}
&&\text{(占用率)},\\
O_k&=\frac{R_k}{F\,\mathrm{TR}}
&&\text{(出现率，段/秒)},\\
C_k&=D_k\,O_k
&&\text{(同一窗口下的恒等式)},\\
P_{ij}&=\frac{N_{ij}}{\sum_{j'=1}^{4}N_{ij'}}
&&\text{(包含自循环的转移概率)}.
\end{aligned}
$$

**符号：** $F_k$ 为状态 $k$ 的有效帧数，$R_k$ 为其连续段数，$F=\sum_k F_k$ 为全部有效帧数，$N_{ij}$ 是同一连续有效块内从状态 $i$ 到状态 $j$ 的相邻标签对数。无可计算分母时对应指标记为未定义。若出现率显示为“段/分钟”，需使用 $60O_k$。

### 1.3 计算口径与表格读法

**差值怎么看。** 同一患者的影像差值按 ON 减 OFF 计算，负数表示 ON 时该指标较小；运动改善按 OFF 减 ON 计算，正数表示评分下降。原始 $P$ 为单项检验结果，$q$ 为同一预设检验家族中的 BH-FDR 校正值。BH4、BH20、BH36、BH80 的检验家族不同，不应混用。

$
q_{(i)}=\min\left\{1,\ \min_{j\ge i}\frac{m}{j}p_{(j)}\right\},
\qquad p_{(1)}\le\cdots\le p_{(m)}.
$

**符号：** $m$ 为预先规定的检验总数，$i$ 为升序排列位置。报告 $q<0.05$ 时，表示该项通过对应家族的 BH-FDR 校正。

**复核 A3 时用到的细节。** 每次扫描保留原有的 210 帧时间轴，仅分析有效帧。 [输入与滤波核查](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/2d66fb12b5883aa3a81f30c5cf9bd749d6ffaaad/V3_BOLD_Microstate_Method_Optimization/reports/input_and_filter_audit.md) · [冻结 A3 方法](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/2d66fb12b5883aa3a81f30c5cf9bd749d6ffaaad/V4_Microstate_Statistical_Significance/reports/Statistical_Methods.md) · [标签核验](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/58bb1ad27964150cfa5765018967f4604804222f/BOLD_Microstate_Behavior_ON_OFF/round4/transition/results/Transition_Run_Manifest.json)

- F1 和 N0 用于处理信号。每个连续有效段先去线性趋势和均值，各脑区再在扫描内做时间标准化。比较脑图形状时，每帧减去 78 区的平均值，再缩放到单位长度。
- G1 用于学习模板。每位受试者的总训练权重为 1，患者的 ON 和 OFF 各占 0.5，每次扫描再把自身权重均分给峰值帧。
- S1 用动态规划逐段求出第四步的最小代价序列，缺帧两侧分别标记。

---

## 二、结论一｜帕金森患者 OFF 状态下 M4 持续时间显著延长

### 方法与公式

先算每个人每种状态的平均持续时间，再比较 25 名 OFF 患者与 15 名健康对照。表中报告组均值之差，分布符合预定条件时用 Welch t 检验，其余情况用 Mann–Whitney U 检验。

$$
\Delta\bar D_k^{\,\mathrm{OFF-HC}}
=\bar D_{k,\mathrm{OFF}}-\bar D_{k,\mathrm{HC}}
$$

k`$ 是状态编号，两项 # STN-DBS 帕金森病 BOLD 微状态动力学研究阶段性报告

本研究用静息态 fMRI 比较同一批帕金森病患者在脑深部刺激开启（ON）和关闭（OFF）时的脑活动。**ON 时，M2 和 M4 每次连续出现的时间平均缩短了 2.23 秒和 3.07 秒。** 患者的运动总分也平均下降了 20.68 分，但微状态变化幅度与个人运动改善幅度的关联均未通过预设的多重比较校正。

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

HC 指健康对照。本队列有 15 名 HC 提供影像参照，WEiDA 原论文报告了 16 名。项目中的 HC 评分零值是描述性约定，原始运动评估记录待核实。脑—行为关联使用患者的 ON/OFF 配对历史评分。 [临床访视审计](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/58bb1ad27964150cfa5765018967f4604804222f/BOLD_Microstate_Behavior_ON_OFF/round4/audit/Clinical_Timing_Audit_Report.md) · [WEiDA 原论文](https://doi.org/10.1038/s41531-026-01354-3)

### 1.2 微状态怎么计算

**方法流程：** 将 BOLD 信号转换为 78 个脑区的时间序列，计算 GFP 峰值，使用五折折外训练生成四张空间模板，逐帧解码并统一状态编号，最后提取时间动力学指标。

M1–M4 是四种 78 维**空间模式**；每次扫描对每帧分配一个状态标签，标签随时间的变化才是微状态序列。空间模板整体反号不影响极性不敏感的匹配结果。

#### 第一步　提取 78 个 ROI 的 BOLD 时间序列

对预处理后的 BOLD 影像按 AAL78 图谱提取各 ROI 的体素均值，之后沿用冻结流程中的 0.01–0.08 Hz 信号口径、去趋势和标准化。

$$
x_{t,r}=\frac{1}{|V_r|}\sum_{v\in V_r}b_{t,v},
\qquad X=(x_{t,r})\in\mathbb{R}^{T\times78}
$$

**符号：** $t$ 是帧号，$r\in\{1,\ldots,78\}$ 是脑区编号，$V_r$ 是该脑区的体素集合，$b_{t,v}$ 为体素信号，$x_{t,r}$ 为 ROI 均值，$T$ 为扫描时间点数。TR 为 2.1 秒。此式表示 ROI 提取，不意味着重新滤波已滤波的体素图像。

#### 第二步　计算 GFP 并选择峰值帧

对每个 ROI 在有效连续段内去趋势、在扫描内按时间标准化为 $y_{t,r}$，计算一帧的空间标准差，仅选取严格高于前后相邻有效帧的局部峰用于训练。

$$
\begin{aligned}
\bar y_t&=\frac{1}{78}\sum_{r=1}^{78}y_{t,r},\\
g_t&=\sqrt{\frac{1}{78}\sum_{r=1}^{78}(y_{t,r}-\bar y_t)^2},\\
t\in\mathcal T_{\mathrm{peak}}
&\iff g_t>g_{t-1}\ \text{且}\ g_t>g_{t+1}.
\end{aligned}
$$

**符号：** $\bar y_t$ 是该帧的 ROI 空间均值，$g_t$ 为全局场功率（GFP），$\mathcal T_{\mathrm{peak}}$ 为峰值时间点集合。前后两帧必须属于同一连续有效段。

#### 第三步　从峰值帧训练四张空间模板

对每个峰值脑图进行空间去均值与 L2 归一化，以空间相关系数平方和 GFP 峰权重衡量模板拟合，并将同一患者的 ON/OFF 放在同一留出折。

$$
\begin{aligned}
\widetilde{\boldsymbol y}_t
&=\frac{\boldsymbol y_t-\bar y_t\boldsymbol 1}
{\|\boldsymbol y_t-\bar y_t\boldsymbol 1\|_2},\\
c_{m,k}&=\operatorname{corr}
(\widetilde{\boldsymbol y}_m,\boldsymbol M_k),\\
Q&=\frac{\displaystyle\sum_{m=1}^{M}a_m\max_{1\le k\le4}c_{m,k}^{\,2}}
{\displaystyle\sum_{m=1}^{M}a_m}.
\end{aligned}
$$

**符号：** $\boldsymbol M_k\in\mathbb R^{78}$ 为第 $k$ 张空间模板，$m$ 为峰值帧编号，$M$ 为训练峰值总数，$c_{m,k}$ 为 Pearson 空间相关，$a_m$ 为训练权重。每位受试者的总训练权重为 1，同一患者的 ON/OFF 各占 0.5，再分配给峰值帧。$Q$ 是加权拟合分数，相关平方使模板整体正负号不改变得分。

#### 第四步　使用动态规划逐帧解码

对留出扫描的每个连续有效块，联合最小化逐帧模板拟合误差与状态切换惩罚，得到该块的最优标签序列。

$$
\begin{aligned}
\boldsymbol z_B^{\,*}
&=\underset{\boldsymbol z_B\in\{1,2,3,4\}^{|B|}}{\arg\min}L_B(\boldsymbol z_B),\\
L_B(\boldsymbol z_B)
&=\sum_{t\in B}w_t(1-c_{t,z_t}^{\,2})
+\lambda\!\!\sum_{\substack{t\in B\\t-1\in B}}
\mathbf1(z_t\ne z_{t-1}),\\
w_t&=\frac{g_t^2}
{\displaystyle\frac{1}{F}\sum_{u\in\mathcal T_{\mathrm{valid}}}g_u^2},
\qquad\lambda=0.04.
\end{aligned}
$$

**符号：** $B$ 是连续有效时间块，$z_t\in\{1,2,3,4\}$ 是候选状态标签，$c_{t,z_t}$ 为该帧与所选模板的空间相关，$w_t$ 为本扫描 GFP 平方归一化权重，$F$ 是有效帧数。指示函数 $\mathbf1(\cdot)$ 在相邻标签不同时为 1；不同有效块之间不累计切换次数。

#### 第五步　五折模板统一 M1–M4 编号

将各折的四张模板与第 0 折的参考模板做一一匹配，以绝对空间相关总和最大的映射统一状态编号。

$$
\begin{aligned}
h_{k,j}&=\operatorname{corr}
(\boldsymbol M_k^{(\mathrm{fold})},\boldsymbol M_j^{(0)}),\\
\pi^*&=\underset{\pi\in\mathfrak S_4}{\arg\max}
\sum_{k=1}^{4}|h_{k,\pi(k)}|,\\
s_t&=\pi^*(z_t).
\end{aligned}
$$

**符号：** $\mathfrak S_4$ 为四个状态的一一排列集合，$\pi^*(k)$ 为本折状态 $k$ 对应的参考编号，$s_t$ 为统一后的状态标签。本研究复用已冻结的匹配及质量门槛，不重新训练或重新匹配。

#### 第六步　从标签序列提取时间动力学

把每个状态的相邻有效帧合并为连续段，缺帧和状态改变均构成分段边界，据此计算平均持续时间、占用率、出现率与转移概率。

$$
\begin{aligned}
D_k&=\frac{F_k\,\mathrm{TR}}{R_k}
&&\text{(平均持续时间，秒)},\\
C_k&=\frac{F_k}{F}
&&\text{(占用率)},\\
O_k&=\frac{R_k}{F\,\mathrm{TR}}
&&\text{(出现率，段/秒)},\\
C_k&=D_k\,O_k
&&\text{(同一窗口下的恒等式)},\\
P_{ij}&=\frac{N_{ij}}{\sum_{j'=1}^{4}N_{ij'}}
&&\text{(包含自循环的转移概率)}.
\end{aligned}
$$

**符号：** $F_k$ 为状态 $k$ 的有效帧数，$R_k$ 为其连续段数，$F=\sum_k F_k$ 为全部有效帧数，$N_{ij}$ 是同一连续有效块内从状态 $i$ 到状态 $j$ 的相邻标签对数。无可计算分母时对应指标记为未定义。若出现率显示为“段/分钟”，需使用 $60O_k$。

### 1.3 计算口径与表格读法

**差值怎么看。** 同一患者的影像差值按 ON 减 OFF 计算，负数表示 ON 时该指标较小；运动改善按 OFF 减 ON 计算，正数表示评分下降。原始 $P$ 为单项检验结果，$q$ 为同一预设检验家族中的 BH-FDR 校正值。BH4、BH20、BH36、BH80 的检验家族不同，不应混用。

$
q_{(i)}=\min\left\{1,\ \min_{j\ge i}\frac{m}{j}p_{(j)}\right\},
\qquad p_{(1)}\le\cdots\le p_{(m)}.
$

**符号：** $m$ 为预先规定的检验总数，$i$ 为升序排列位置。报告 $q<0.05$ 时，表示该项通过对应家族的 BH-FDR 校正。

**复核 A3 时用到的细节。** 每次扫描保留原有的 210 帧时间轴，仅分析有效帧。 [输入与滤波核查](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/2d66fb12b5883aa3a81f30c5cf9bd749d6ffaaad/V3_BOLD_Microstate_Method_Optimization/reports/input_and_filter_audit.md) · [冻结 A3 方法](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/2d66fb12b5883aa3a81f30c5cf9bd749d6ffaaad/V4_Microstate_Statistical_Significance/reports/Statistical_Methods.md) · [标签核验](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/58bb1ad27964150cfa5765018967f4604804222f/BOLD_Microstate_Behavior_ON_OFF/round4/transition/results/Transition_Run_Manifest.json)

- F1 和 N0 用于处理信号。每个连续有效段先去线性趋势和均值，各脑区再在扫描内做时间标准化。比较脑图形状时，每帧减去 78 区的平均值，再缩放到单位长度。
- G1 用于学习模板。每位受试者的总训练权重为 1，患者的 ON 和 OFF 各占 0.5，每次扫描再把自身权重均分给峰值帧。
- S1 用动态规划逐段求出第四步的最小代价序列，缺帧两侧分别标记。

---

## 二、结论一｜帕金森患者 OFF 状态下 M4 持续时间显著延长

### 方法与公式

先算每个人每种状态的平均持续时间，再比较 25 名 OFF 患者与 15 名健康对照。表中报告组均值之差，分布符合预定条件时用 Welch t 检验，其余情况用 Mann–Whitney U 检验。

$$
\Delta\bar D_k^{\,\mathrm{OFF-HC}}
=\bar D_{k,\mathrm{OFF}}-\bar D_{k,\mathrm{HC}}
$$

\bar D`$ 分别是 OFF 患者与 HC 的组内平均持续时间；差值单位为秒，正值表示 OFF 组持续时间更长。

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

### 解释

M4 在患者 OFF 条件下表现出更长的连续驻留，说明该空间状态的时间组织与健康对照不同。

这属于疾病相关的微状态时间特征，不代表 M4 必然是帕金森病特异性状态，也不能直接将其解释为运动抑制或某个功能网络的异常激活。

**与 WEiDA 的对应**

两种分析均发现了 OFF 患者与 HC 之间的脑状态动态异常，但 WEiDA 主要报告特定状态占比的异常，本研究的主要阳性指标是 M4 持续时间。

---

## 三、结论二｜ON 条件下 M2、M4 持续时间显著缩短

### 方法与公式

分别计算每名患者四种状态的 ON/OFF 持续时间差，再根据各态配对差值的分布使用双侧配对 t 检验或 Wilcoxon 符号秩检验，对四态一起做 BH 校正。

$$
\begin{aligned}
\Delta D_{p,k}&=D_{p,k}^{\mathrm{ON}}-D_{p,k}^{\mathrm{OFF}},\\
\overline{\Delta D}_k&=\frac{1}{n}\sum_{p=1}^{n}\Delta D_{p,k},
\qquad n=25.
\end{aligned}
$$

**符号**　$`p`$ 表示患者，$`k`$ 表示状态，两项 $`D`$ 是同一患者在 ON 和 OFF 时该状态的平均持续时间。$`\Delta D_{pk}`$ 是配对变化，负值表示 ON 时缩短。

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

### 解释

ON 条件与 M2、M4 的连续驻留特征变化有关。它说明特定 BOLD 空间模式的连续停留时间发生改变，脑功能改善与灵活性需要相应的测量证据。

**与 WEiDA 的对应**

两种方法均观察到 ON/OFF 条件下的脑状态时间动力学变化。但 WEiDA 未报告持续时间的显著正常化，因此本研究的 M2、M4 结果属于互补发现，而不是对该项指标的直接复现。

---

## 四、结论三｜ON 条件下 M4 持续时间向 HC 参照靠近

### 方法与公式

15 名健康对照的 M4 平均持续时间为 7.67 秒。对每名患者，分别算 ON 和 OFF 的 M4 持续时间与此均值相差多少秒，两个距离都取绝对值。

$$
\begin{aligned}
d_p^{\mathrm{OFF}}&=\left|D_{p,4}^{\mathrm{OFF}}-\bar D_{4,\mathrm{HC}}\right|,\\
d_p^{\mathrm{ON}}&=\left|D_{p,4}^{\mathrm{ON}}-\bar D_{4,\mathrm{HC}}\right|,\\
\Delta d_p&=d_p^{\mathrm{OFF}}-d_p^{\mathrm{ON}}.
\end{aligned}
$$

**符号**　$`D_{p4}`$ 是患者 $`p`$ 的 M4 平均持续时间，上标表示刺激条件，$`\bar{D}_{4,\mathrm{HC}}`$ 是健康对照的 M4 均值。每对竖线取距离的绝对值，$`\Delta d_p`$ 为正表示 ON 时更接近健康参照。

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

### 解释

M4 的疾病相关持续时间差异在 ON 条件下有所减小。

该方向与 WEiDA 部分动态指标向健康参照靠近的现象相似。此处估计量是单个持续时间指标与 HC 均值的绝对距离，统计等效性尚未判定。 [Round 2 健康参照报告](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/58bb1ad27964150cfa5765018967f4604804222f/BOLD_Microstate_Behavior_ON_OFF/round2/reports/ON_OFF_Round2_Report.md)

---

## 五、结论四｜ON/OFF 条件下整体微状态转换组织显著改变

### 方法与公式

在同一连续有效时间段内，对每一帧都记录紧接着的下一帧去了哪个状态，段末无下一帧时停止计数。四种起点各有四种去向，形成一张 4 行 4 列的表。以 M4 到 M1 为例，下一帧仍是 M4 的情况也计入分母。

$$
P_{ij}=\frac{N_{ij}}{\sum_{k=1}^{4}N_{ik}}
$$

**符号**　$`i`$ 是当前状态，$`j`$ 是下一帧的状态，$`N_{ij}`$ 数同一有效段内这样的相邻帧对。分母让 $`k`$ 遍历四个可能去向，包含仍停在 $`i`$ 的次数。$`P_{ij}`$ 是从 $`i`$ 出发下一帧到 $`j`$ 的概率。

对每名患者计算 12 条非对角路径的 ON−OFF 概率差，对**整条 12 维向量**做配对符号翻转，并在每次置换后重新计算固定迹收缩的 Wald 统计量。

$
\begin{aligned}
\boldsymbol\delta_p
&=\left(P_{p,ij}^{\mathrm{ON}}-P_{p,ij}^{\mathrm{OFF}}\right)_{i\ne j}
\in\mathbb R^{12},\\
\bar{\boldsymbol\delta}
&=\frac{1}{n}\sum_{p=1}^{n}\boldsymbol\delta_p,\\
\widehat\Sigma_{\alpha}
&=(1-\alpha)\widehat\Sigma+
\alpha\frac{\operatorname{tr}(\widehat\Sigma)}{12}I_{12},
\qquad\alpha=0.10,\\
W_{\mathrm{obs}}
&=n\,\bar{\boldsymbol\delta}^{\,\mathsf T}
\widehat\Sigma_{\alpha}^{-1}\bar{\boldsymbol\delta},
\qquad n=25,\\
p_{\mathrm{perm}}
&=\frac{1+\sum_{b=1}^{B}\mathbf1(W_b\ge W_{\mathrm{obs}})}{B+1},
\qquad B=10\,000.
\end{aligned}
$

**符号：** $\widehat\Sigma$ 为配对差向量的样本协方差矩阵，$I_{12}$ 为单位矩阵，$W_b$ 是第 $b$ 次**整人同号翻转**后重新估计协方差得到的平方 Wald 统计量。使用其右尾置换分布检验整体双侧变化。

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

### 解释

置换检验支持联合向量在 ON/OFF 条件间发生变化。各路径的方向、幅度和校正证据见 Round 4 路径报告。

**与 WEiDA 的对应**

两项研究均观察到神经调控条件相关的脑状态转换重组。WEiDA 主要定位了特定路径，本研究则获得了多维整体转移组织变化的统计证据。

---

## 六、结论五｜M4 的维持、进入和退出表现出方向性重组

### 方法与公式

当前帧是 M4 时，可以问两个不同的问题。第一个是下一帧有多大概率仍是 M4，第二个是已经离开 M4 时有多大概率去了 M1。两者的分母不同。

$$
P_{44}=\frac{N_{44}}{N_{41}+N_{42}+N_{43}+N_{44}}
$$

**符号**　$`N_{4j}`$ 是当前帧为 M4、下一帧为状态 $`j`$ 的次数。$`P_{44}`$ 是下一帧仍为 M4 的概率，离开 M4 的概率为 $`1-P_{44}`$。

$$
P_{41}^{\mathrm{exit}}=\frac{N_{41}}{N_{41}+N_{42}+N_{43}}
$$

**符号**　上标 $\mathrm{exit}$ 表示已经离开 M4，$P_{41}^{\mathrm{exit}}$ 是这些离开事件中下一帧为 M1 的比例。

$
P_{i4}=\frac{N_{i4}}{\sum_{j=1}^{4}N_{ij}},
\quad i\in\{1,2,3\},
\qquad P_{\mathrm{leave},4}=1-P_{44}.
$

进入 M4 的三条路径各自以 M1、M2、M3 的全部有效来源邻对为分母；离开概率与 M4 自循环概率严格互补。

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

### 解释

M4 自循环下降与连续驻留缩短来自同一标签序列。自循环与总离开概率在数学上互补。退出后最常见的组均值去向从 OFF 的 M2 变为 ON 的 M1。完整行分母和退出条件分母各有一个 36 项路径家族，两家族均无 BH 或 Holm 通过项。进入和退出方向保留为候选线索。 [M4 动力学与配对效应](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/58bb1ad27964150cfa5765018967f4604804222f/BOLD_Microstate_Behavior_ON_OFF/round5/reports/Round5_M4_Mechanistic_Report.md)

---

## 七、结论六｜M4 占用率降低主要由连续驻留时间缩短构成

### 方法与公式

占用率是该状态帧数占全部有效帧的比例，出现率是该状态的连续段数除以总有效时间。把时间都换算成秒，就能区分某种状态是每次停留变短，还是出现次数变少。

$$
C_k=\frac{F_k}{F}=D_k O_k,
\qquad O_k=\frac{R_k}{F\,\mathrm{TR}}\quad(\text{段/秒})
$$

**符号**　# STN-DBS 帕金森病 BOLD 微状态动力学研究阶段性报告

本研究用静息态 fMRI 比较同一批帕金森病患者在脑深部刺激开启（ON）和关闭（OFF）时的脑活动。**ON 时，M2 和 M4 每次连续出现的时间平均缩短了 2.23 秒和 3.07 秒。** 患者的运动总分也平均下降了 20.68 分，但微状态变化幅度与个人运动改善幅度的关联均未通过预设的多重比较校正。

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

HC 指健康对照。本队列有 15 名 HC 提供影像参照，WEiDA 原论文报告了 16 名。项目中的 HC 评分零值是描述性约定，原始运动评估记录待核实。脑—行为关联使用患者的 ON/OFF 配对历史评分。 [临床访视审计](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/58bb1ad27964150cfa5765018967f4604804222f/BOLD_Microstate_Behavior_ON_OFF/round4/audit/Clinical_Timing_Audit_Report.md) · [WEiDA 原论文](https://doi.org/10.1038/s41531-026-01354-3)

### 1.2 微状态怎么计算

**方法流程：** 将 BOLD 信号转换为 78 个脑区的时间序列，计算 GFP 峰值，使用五折折外训练生成四张空间模板，逐帧解码并统一状态编号，最后提取时间动力学指标。

M1–M4 是四种 78 维**空间模式**；每次扫描对每帧分配一个状态标签，标签随时间的变化才是微状态序列。空间模板整体反号不影响极性不敏感的匹配结果。

#### 第一步　提取 78 个 ROI 的 BOLD 时间序列

对预处理后的 BOLD 影像按 AAL78 图谱提取各 ROI 的体素均值，之后沿用冻结流程中的 0.01–0.08 Hz 信号口径、去趋势和标准化。

$$
x_{t,r}=\frac{1}{|V_r|}\sum_{v\in V_r}b_{t,v},
\qquad X=(x_{t,r})\in\mathbb{R}^{T\times78}
$$

**符号：** $t$ 是帧号，$r\in\{1,\ldots,78\}$ 是脑区编号，$V_r$ 是该脑区的体素集合，$b_{t,v}$ 为体素信号，$x_{t,r}$ 为 ROI 均值，$T$ 为扫描时间点数。TR 为 2.1 秒。此式表示 ROI 提取，不意味着重新滤波已滤波的体素图像。

#### 第二步　计算 GFP 并选择峰值帧

对每个 ROI 在有效连续段内去趋势、在扫描内按时间标准化为 $y_{t,r}$，计算一帧的空间标准差，仅选取严格高于前后相邻有效帧的局部峰用于训练。

$$
\begin{aligned}
\bar y_t&=\frac{1}{78}\sum_{r=1}^{78}y_{t,r},\\
g_t&=\sqrt{\frac{1}{78}\sum_{r=1}^{78}(y_{t,r}-\bar y_t)^2},\\
t\in\mathcal T_{\mathrm{peak}}
&\iff g_t>g_{t-1}\ \text{且}\ g_t>g_{t+1}.
\end{aligned}
$$

**符号：** $\bar y_t$ 是该帧的 ROI 空间均值，$g_t$ 为全局场功率（GFP），$\mathcal T_{\mathrm{peak}}$ 为峰值时间点集合。前后两帧必须属于同一连续有效段。

#### 第三步　从峰值帧训练四张空间模板

对每个峰值脑图进行空间去均值与 L2 归一化，以空间相关系数平方和 GFP 峰权重衡量模板拟合，并将同一患者的 ON/OFF 放在同一留出折。

$$
\begin{aligned}
\widetilde{\boldsymbol y}_t
&=\frac{\boldsymbol y_t-\bar y_t\boldsymbol 1}
{\|\boldsymbol y_t-\bar y_t\boldsymbol 1\|_2},\\
c_{m,k}&=\operatorname{corr}
(\widetilde{\boldsymbol y}_m,\boldsymbol M_k),\\
Q&=\frac{\displaystyle\sum_{m=1}^{M}a_m\max_{1\le k\le4}c_{m,k}^{\,2}}
{\displaystyle\sum_{m=1}^{M}a_m}.
\end{aligned}
$$

**符号：** $\boldsymbol M_k\in\mathbb R^{78}$ 为第 $k$ 张空间模板，$m$ 为峰值帧编号，$M$ 为训练峰值总数，$c_{m,k}$ 为 Pearson 空间相关，$a_m$ 为训练权重。每位受试者的总训练权重为 1，同一患者的 ON/OFF 各占 0.5，再分配给峰值帧。$Q$ 是加权拟合分数，相关平方使模板整体正负号不改变得分。

#### 第四步　使用动态规划逐帧解码

对留出扫描的每个连续有效块，联合最小化逐帧模板拟合误差与状态切换惩罚，得到该块的最优标签序列。

$$
\begin{aligned}
\boldsymbol z_B^{\,*}
&=\underset{\boldsymbol z_B\in\{1,2,3,4\}^{|B|}}{\arg\min}L_B(\boldsymbol z_B),\\
L_B(\boldsymbol z_B)
&=\sum_{t\in B}w_t(1-c_{t,z_t}^{\,2})
+\lambda\!\!\sum_{\substack{t\in B\\t-1\in B}}
\mathbf1(z_t\ne z_{t-1}),\\
w_t&=\frac{g_t^2}
{\displaystyle\frac{1}{F}\sum_{u\in\mathcal T_{\mathrm{valid}}}g_u^2},
\qquad\lambda=0.04.
\end{aligned}
$$

**符号：** $B$ 是连续有效时间块，$z_t\in\{1,2,3,4\}$ 是候选状态标签，$c_{t,z_t}$ 为该帧与所选模板的空间相关，$w_t$ 为本扫描 GFP 平方归一化权重，$F$ 是有效帧数。指示函数 $\mathbf1(\cdot)$ 在相邻标签不同时为 1；不同有效块之间不累计切换次数。

#### 第五步　五折模板统一 M1–M4 编号

将各折的四张模板与第 0 折的参考模板做一一匹配，以绝对空间相关总和最大的映射统一状态编号。

$$
\begin{aligned}
h_{k,j}&=\operatorname{corr}
(\boldsymbol M_k^{(\mathrm{fold})},\boldsymbol M_j^{(0)}),\\
\pi^*&=\underset{\pi\in\mathfrak S_4}{\arg\max}
\sum_{k=1}^{4}|h_{k,\pi(k)}|,\\
s_t&=\pi^*(z_t).
\end{aligned}
$$

**符号：** $\mathfrak S_4$ 为四个状态的一一排列集合，$\pi^*(k)$ 为本折状态 $k$ 对应的参考编号，$s_t$ 为统一后的状态标签。本研究复用已冻结的匹配及质量门槛，不重新训练或重新匹配。

#### 第六步　从标签序列提取时间动力学

把每个状态的相邻有效帧合并为连续段，缺帧和状态改变均构成分段边界，据此计算平均持续时间、占用率、出现率与转移概率。

$$
\begin{aligned}
D_k&=\frac{F_k\,\mathrm{TR}}{R_k}
&&\text{(平均持续时间，秒)},\\
C_k&=\frac{F_k}{F}
&&\text{(占用率)},\\
O_k&=\frac{R_k}{F\,\mathrm{TR}}
&&\text{(出现率，段/秒)},\\
C_k&=D_k\,O_k
&&\text{(同一窗口下的恒等式)},\\
P_{ij}&=\frac{N_{ij}}{\sum_{j'=1}^{4}N_{ij'}}
&&\text{(包含自循环的转移概率)}.
\end{aligned}
$$

**符号：** $F_k$ 为状态 $k$ 的有效帧数，$R_k$ 为其连续段数，$F=\sum_k F_k$ 为全部有效帧数，$N_{ij}$ 是同一连续有效块内从状态 $i$ 到状态 $j$ 的相邻标签对数。无可计算分母时对应指标记为未定义。若出现率显示为“段/分钟”，需使用 $60O_k$。

### 1.3 计算口径与表格读法

**差值怎么看。** 同一患者的影像差值按 ON 减 OFF 计算，负数表示 ON 时该指标较小；运动改善按 OFF 减 ON 计算，正数表示评分下降。原始 $P$ 为单项检验结果，$q$ 为同一预设检验家族中的 BH-FDR 校正值。BH4、BH20、BH36、BH80 的检验家族不同，不应混用。

$
q_{(i)}=\min\left\{1,\ \min_{j\ge i}\frac{m}{j}p_{(j)}\right\},
\qquad p_{(1)}\le\cdots\le p_{(m)}.
$

**符号：** $m$ 为预先规定的检验总数，$i$ 为升序排列位置。报告 $q<0.05$ 时，表示该项通过对应家族的 BH-FDR 校正。

**复核 A3 时用到的细节。** 每次扫描保留原有的 210 帧时间轴，仅分析有效帧。 [输入与滤波核查](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/2d66fb12b5883aa3a81f30c5cf9bd749d6ffaaad/V3_BOLD_Microstate_Method_Optimization/reports/input_and_filter_audit.md) · [冻结 A3 方法](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/2d66fb12b5883aa3a81f30c5cf9bd749d6ffaaad/V4_Microstate_Statistical_Significance/reports/Statistical_Methods.md) · [标签核验](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/58bb1ad27964150cfa5765018967f4604804222f/BOLD_Microstate_Behavior_ON_OFF/round4/transition/results/Transition_Run_Manifest.json)

- F1 和 N0 用于处理信号。每个连续有效段先去线性趋势和均值，各脑区再在扫描内做时间标准化。比较脑图形状时，每帧减去 78 区的平均值，再缩放到单位长度。
- G1 用于学习模板。每位受试者的总训练权重为 1，患者的 ON 和 OFF 各占 0.5，每次扫描再把自身权重均分给峰值帧。
- S1 用动态规划逐段求出第四步的最小代价序列，缺帧两侧分别标记。

---

## 二、结论一｜帕金森患者 OFF 状态下 M4 持续时间显著延长

### 方法与公式

先算每个人每种状态的平均持续时间，再比较 25 名 OFF 患者与 15 名健康对照。表中报告组均值之差，分布符合预定条件时用 Welch t 检验，其余情况用 Mann–Whitney U 检验。

$$
\Delta\bar D_k^{\,\mathrm{OFF-HC}}
=\bar D_{k,\mathrm{OFF}}-\bar D_{k,\mathrm{HC}}
$$

**符号**　# STN-DBS 帕金森病 BOLD 微状态动力学研究阶段性报告

本研究用静息态 fMRI 比较同一批帕金森病患者在脑深部刺激开启（ON）和关闭（OFF）时的脑活动。**ON 时，M2 和 M4 每次连续出现的时间平均缩短了 2.23 秒和 3.07 秒。** 患者的运动总分也平均下降了 20.68 分，但微状态变化幅度与个人运动改善幅度的关联均未通过预设的多重比较校正。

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

HC 指健康对照。本队列有 15 名 HC 提供影像参照，WEiDA 原论文报告了 16 名。项目中的 HC 评分零值是描述性约定，原始运动评估记录待核实。脑—行为关联使用患者的 ON/OFF 配对历史评分。 [临床访视审计](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/58bb1ad27964150cfa5765018967f4604804222f/BOLD_Microstate_Behavior_ON_OFF/round4/audit/Clinical_Timing_Audit_Report.md) · [WEiDA 原论文](https://doi.org/10.1038/s41531-026-01354-3)

### 1.2 微状态怎么计算

**方法流程：** 将 BOLD 信号转换为 78 个脑区的时间序列，计算 GFP 峰值，使用五折折外训练生成四张空间模板，逐帧解码并统一状态编号，最后提取时间动力学指标。

M1–M4 是四种 78 维**空间模式**；每次扫描对每帧分配一个状态标签，标签随时间的变化才是微状态序列。空间模板整体反号不影响极性不敏感的匹配结果。

#### 第一步　提取 78 个 ROI 的 BOLD 时间序列

对预处理后的 BOLD 影像按 AAL78 图谱提取各 ROI 的体素均值，之后沿用冻结流程中的 0.01–0.08 Hz 信号口径、去趋势和标准化。

$$
x_{t,r}=\frac{1}{|V_r|}\sum_{v\in V_r}b_{t,v},
\qquad X=(x_{t,r})\in\mathbb{R}^{T\times78}
$$

**符号：** $t$ 是帧号，$r\in\{1,\ldots,78\}$ 是脑区编号，$V_r$ 是该脑区的体素集合，$b_{t,v}$ 为体素信号，$x_{t,r}$ 为 ROI 均值，$T$ 为扫描时间点数。TR 为 2.1 秒。此式表示 ROI 提取，不意味着重新滤波已滤波的体素图像。

#### 第二步　计算 GFP 并选择峰值帧

对每个 ROI 在有效连续段内去趋势、在扫描内按时间标准化为 $y_{t,r}$，计算一帧的空间标准差，仅选取严格高于前后相邻有效帧的局部峰用于训练。

$$
\begin{aligned}
\bar y_t&=\frac{1}{78}\sum_{r=1}^{78}y_{t,r},\\
g_t&=\sqrt{\frac{1}{78}\sum_{r=1}^{78}(y_{t,r}-\bar y_t)^2},\\
t\in\mathcal T_{\mathrm{peak}}
&\iff g_t>g_{t-1}\ \text{且}\ g_t>g_{t+1}.
\end{aligned}
$$

**符号：** $\bar y_t$ 是该帧的 ROI 空间均值，$g_t$ 为全局场功率（GFP），$\mathcal T_{\mathrm{peak}}$ 为峰值时间点集合。前后两帧必须属于同一连续有效段。

#### 第三步　从峰值帧训练四张空间模板

对每个峰值脑图进行空间去均值与 L2 归一化，以空间相关系数平方和 GFP 峰权重衡量模板拟合，并将同一患者的 ON/OFF 放在同一留出折。

$$
\begin{aligned}
\widetilde{\boldsymbol y}_t
&=\frac{\boldsymbol y_t-\bar y_t\boldsymbol 1}
{\|\boldsymbol y_t-\bar y_t\boldsymbol 1\|_2},\\
c_{m,k}&=\operatorname{corr}
(\widetilde{\boldsymbol y}_m,\boldsymbol M_k),\\
Q&=\frac{\displaystyle\sum_{m=1}^{M}a_m\max_{1\le k\le4}c_{m,k}^{\,2}}
{\displaystyle\sum_{m=1}^{M}a_m}.
\end{aligned}
$$

**符号：** $\boldsymbol M_k\in\mathbb R^{78}$ 为第 $k$ 张空间模板，$m$ 为峰值帧编号，$M$ 为训练峰值总数，$c_{m,k}$ 为 Pearson 空间相关，$a_m$ 为训练权重。每位受试者的总训练权重为 1，同一患者的 ON/OFF 各占 0.5，再分配给峰值帧。$Q$ 是加权拟合分数，相关平方使模板整体正负号不改变得分。

#### 第四步　使用动态规划逐帧解码

对留出扫描的每个连续有效块，联合最小化逐帧模板拟合误差与状态切换惩罚，得到该块的最优标签序列。

$$
\begin{aligned}
\boldsymbol z_B^{\,*}
&=\underset{\boldsymbol z_B\in\{1,2,3,4\}^{|B|}}{\arg\min}L_B(\boldsymbol z_B),\\
L_B(\boldsymbol z_B)
&=\sum_{t\in B}w_t(1-c_{t,z_t}^{\,2})
+\lambda\!\!\sum_{\substack{t\in B\\t-1\in B}}
\mathbf1(z_t\ne z_{t-1}),\\
w_t&=\frac{g_t^2}
{\displaystyle\frac{1}{F}\sum_{u\in\mathcal T_{\mathrm{valid}}}g_u^2},
\qquad\lambda=0.04.
\end{aligned}
$$

**符号：** $B$ 是连续有效时间块，$z_t\in\{1,2,3,4\}$ 是候选状态标签，$c_{t,z_t}$ 为该帧与所选模板的空间相关，$w_t$ 为本扫描 GFP 平方归一化权重，$F$ 是有效帧数。指示函数 $\mathbf1(\cdot)$ 在相邻标签不同时为 1；不同有效块之间不累计切换次数。

#### 第五步　五折模板统一 M1–M4 编号

将各折的四张模板与第 0 折的参考模板做一一匹配，以绝对空间相关总和最大的映射统一状态编号。

$$
\begin{aligned}
h_{k,j}&=\operatorname{corr}
(\boldsymbol M_k^{(\mathrm{fold})},\boldsymbol M_j^{(0)}),\\
\pi^*&=\underset{\pi\in\mathfrak S_4}{\arg\max}
\sum_{k=1}^{4}|h_{k,\pi(k)}|,\\
s_t&=\pi^*(z_t).
\end{aligned}
$$

**符号：** $\mathfrak S_4$ 为四个状态的一一排列集合，$\pi^*(k)$ 为本折状态 $k$ 对应的参考编号，$s_t$ 为统一后的状态标签。本研究复用已冻结的匹配及质量门槛，不重新训练或重新匹配。

#### 第六步　从标签序列提取时间动力学

把每个状态的相邻有效帧合并为连续段，缺帧和状态改变均构成分段边界，据此计算平均持续时间、占用率、出现率与转移概率。

$$
\begin{aligned}
D_k&=\frac{F_k\,\mathrm{TR}}{R_k}
&&\text{(平均持续时间，秒)},\\
C_k&=\frac{F_k}{F}
&&\text{(占用率)},\\
O_k&=\frac{R_k}{F\,\mathrm{TR}}
&&\text{(出现率，段/秒)},\\
C_k&=D_k\,O_k
&&\text{(同一窗口下的恒等式)},\\
P_{ij}&=\frac{N_{ij}}{\sum_{j'=1}^{4}N_{ij'}}
&&\text{(包含自循环的转移概率)}.
\end{aligned}
$$

**符号：** $F_k$ 为状态 $k$ 的有效帧数，$R_k$ 为其连续段数，$F=\sum_k F_k$ 为全部有效帧数，$N_{ij}$ 是同一连续有效块内从状态 $i$ 到状态 $j$ 的相邻标签对数。无可计算分母时对应指标记为未定义。若出现率显示为“段/分钟”，需使用 $60O_k$。

### 1.3 计算口径与表格读法

**差值怎么看。** 同一患者的影像差值按 ON 减 OFF 计算，负数表示 ON 时该指标较小；运动改善按 OFF 减 ON 计算，正数表示评分下降。原始 $P$ 为单项检验结果，$q$ 为同一预设检验家族中的 BH-FDR 校正值。BH4、BH20、BH36、BH80 的检验家族不同，不应混用。

$
q_{(i)}=\min\left\{1,\ \min_{j\ge i}\frac{m}{j}p_{(j)}\right\},
\qquad p_{(1)}\le\cdots\le p_{(m)}.
$

**符号：** $m$ 为预先规定的检验总数，$i$ 为升序排列位置。报告 $q<0.05$ 时，表示该项通过对应家族的 BH-FDR 校正。

**复核 A3 时用到的细节。** 每次扫描保留原有的 210 帧时间轴，仅分析有效帧。 [输入与滤波核查](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/2d66fb12b5883aa3a81f30c5cf9bd749d6ffaaad/V3_BOLD_Microstate_Method_Optimization/reports/input_and_filter_audit.md) · [冻结 A3 方法](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/2d66fb12b5883aa3a81f30c5cf9bd749d6ffaaad/V4_Microstate_Statistical_Significance/reports/Statistical_Methods.md) · [标签核验](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/58bb1ad27964150cfa5765018967f4604804222f/BOLD_Microstate_Behavior_ON_OFF/round4/transition/results/Transition_Run_Manifest.json)

- F1 和 N0 用于处理信号。每个连续有效段先去线性趋势和均值，各脑区再在扫描内做时间标准化。比较脑图形状时，每帧减去 78 区的平均值，再缩放到单位长度。
- G1 用于学习模板。每位受试者的总训练权重为 1，患者的 ON 和 OFF 各占 0.5，每次扫描再把自身权重均分给峰值帧。
- S1 用动态规划逐段求出第四步的最小代价序列，缺帧两侧分别标记。

---

## 二、结论一｜帕金森患者 OFF 状态下 M4 持续时间显著延长

### 方法与公式

先算每个人每种状态的平均持续时间，再比较 25 名 OFF 患者与 15 名健康对照。表中报告组均值之差，分布符合预定条件时用 Welch t 检验，其余情况用 Mann–Whitney U 检验。

$$
\Delta\bar D_k^{\,\mathrm{OFF-HC}}
=\bar D_{k,\mathrm{OFF}}-\bar D_{k,\mathrm{HC}}
$$

k`$ 是状态编号，两项 # STN-DBS 帕金森病 BOLD 微状态动力学研究阶段性报告

本研究用静息态 fMRI 比较同一批帕金森病患者在脑深部刺激开启（ON）和关闭（OFF）时的脑活动。**ON 时，M2 和 M4 每次连续出现的时间平均缩短了 2.23 秒和 3.07 秒。** 患者的运动总分也平均下降了 20.68 分，但微状态变化幅度与个人运动改善幅度的关联均未通过预设的多重比较校正。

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

HC 指健康对照。本队列有 15 名 HC 提供影像参照，WEiDA 原论文报告了 16 名。项目中的 HC 评分零值是描述性约定，原始运动评估记录待核实。脑—行为关联使用患者的 ON/OFF 配对历史评分。 [临床访视审计](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/58bb1ad27964150cfa5765018967f4604804222f/BOLD_Microstate_Behavior_ON_OFF/round4/audit/Clinical_Timing_Audit_Report.md) · [WEiDA 原论文](https://doi.org/10.1038/s41531-026-01354-3)

### 1.2 微状态怎么计算

**方法流程：** 将 BOLD 信号转换为 78 个脑区的时间序列，计算 GFP 峰值，使用五折折外训练生成四张空间模板，逐帧解码并统一状态编号，最后提取时间动力学指标。

M1–M4 是四种 78 维**空间模式**；每次扫描对每帧分配一个状态标签，标签随时间的变化才是微状态序列。空间模板整体反号不影响极性不敏感的匹配结果。

#### 第一步　提取 78 个 ROI 的 BOLD 时间序列

对预处理后的 BOLD 影像按 AAL78 图谱提取各 ROI 的体素均值，之后沿用冻结流程中的 0.01–0.08 Hz 信号口径、去趋势和标准化。

$$
x_{t,r}=\frac{1}{|V_r|}\sum_{v\in V_r}b_{t,v},
\qquad X=(x_{t,r})\in\mathbb{R}^{T\times78}
$$

**符号：** $t$ 是帧号，$r\in\{1,\ldots,78\}$ 是脑区编号，$V_r$ 是该脑区的体素集合，$b_{t,v}$ 为体素信号，$x_{t,r}$ 为 ROI 均值，$T$ 为扫描时间点数。TR 为 2.1 秒。此式表示 ROI 提取，不意味着重新滤波已滤波的体素图像。

#### 第二步　计算 GFP 并选择峰值帧

对每个 ROI 在有效连续段内去趋势、在扫描内按时间标准化为 $y_{t,r}$，计算一帧的空间标准差，仅选取严格高于前后相邻有效帧的局部峰用于训练。

$$
\begin{aligned}
\bar y_t&=\frac{1}{78}\sum_{r=1}^{78}y_{t,r},\\
g_t&=\sqrt{\frac{1}{78}\sum_{r=1}^{78}(y_{t,r}-\bar y_t)^2},\\
t\in\mathcal T_{\mathrm{peak}}
&\iff g_t>g_{t-1}\ \text{且}\ g_t>g_{t+1}.
\end{aligned}
$$

**符号：** $\bar y_t$ 是该帧的 ROI 空间均值，$g_t$ 为全局场功率（GFP），$\mathcal T_{\mathrm{peak}}$ 为峰值时间点集合。前后两帧必须属于同一连续有效段。

#### 第三步　从峰值帧训练四张空间模板

对每个峰值脑图进行空间去均值与 L2 归一化，以空间相关系数平方和 GFP 峰权重衡量模板拟合，并将同一患者的 ON/OFF 放在同一留出折。

$$
\begin{aligned}
\widetilde{\boldsymbol y}_t
&=\frac{\boldsymbol y_t-\bar y_t\boldsymbol 1}
{\|\boldsymbol y_t-\bar y_t\boldsymbol 1\|_2},\\
c_{m,k}&=\operatorname{corr}
(\widetilde{\boldsymbol y}_m,\boldsymbol M_k),\\
Q&=\frac{\displaystyle\sum_{m=1}^{M}a_m\max_{1\le k\le4}c_{m,k}^{\,2}}
{\displaystyle\sum_{m=1}^{M}a_m}.
\end{aligned}
$$

**符号：** $\boldsymbol M_k\in\mathbb R^{78}$ 为第 $k$ 张空间模板，$m$ 为峰值帧编号，$M$ 为训练峰值总数，$c_{m,k}$ 为 Pearson 空间相关，$a_m$ 为训练权重。每位受试者的总训练权重为 1，同一患者的 ON/OFF 各占 0.5，再分配给峰值帧。$Q$ 是加权拟合分数，相关平方使模板整体正负号不改变得分。

#### 第四步　使用动态规划逐帧解码

对留出扫描的每个连续有效块，联合最小化逐帧模板拟合误差与状态切换惩罚，得到该块的最优标签序列。

$$
\begin{aligned}
\boldsymbol z_B^{\,*}
&=\underset{\boldsymbol z_B\in\{1,2,3,4\}^{|B|}}{\arg\min}L_B(\boldsymbol z_B),\\
L_B(\boldsymbol z_B)
&=\sum_{t\in B}w_t(1-c_{t,z_t}^{\,2})
+\lambda\!\!\sum_{\substack{t\in B\\t-1\in B}}
\mathbf1(z_t\ne z_{t-1}),\\
w_t&=\frac{g_t^2}
{\displaystyle\frac{1}{F}\sum_{u\in\mathcal T_{\mathrm{valid}}}g_u^2},
\qquad\lambda=0.04.
\end{aligned}
$$

**符号：** $B$ 是连续有效时间块，$z_t\in\{1,2,3,4\}$ 是候选状态标签，$c_{t,z_t}$ 为该帧与所选模板的空间相关，$w_t$ 为本扫描 GFP 平方归一化权重，$F$ 是有效帧数。指示函数 $\mathbf1(\cdot)$ 在相邻标签不同时为 1；不同有效块之间不累计切换次数。

#### 第五步　五折模板统一 M1–M4 编号

将各折的四张模板与第 0 折的参考模板做一一匹配，以绝对空间相关总和最大的映射统一状态编号。

$$
\begin{aligned}
h_{k,j}&=\operatorname{corr}
(\boldsymbol M_k^{(\mathrm{fold})},\boldsymbol M_j^{(0)}),\\
\pi^*&=\underset{\pi\in\mathfrak S_4}{\arg\max}
\sum_{k=1}^{4}|h_{k,\pi(k)}|,\\
s_t&=\pi^*(z_t).
\end{aligned}
$$

**符号：** $\mathfrak S_4$ 为四个状态的一一排列集合，$\pi^*(k)$ 为本折状态 $k$ 对应的参考编号，$s_t$ 为统一后的状态标签。本研究复用已冻结的匹配及质量门槛，不重新训练或重新匹配。

#### 第六步　从标签序列提取时间动力学

把每个状态的相邻有效帧合并为连续段，缺帧和状态改变均构成分段边界，据此计算平均持续时间、占用率、出现率与转移概率。

$$
\begin{aligned}
D_k&=\frac{F_k\,\mathrm{TR}}{R_k}
&&\text{(平均持续时间，秒)},\\
C_k&=\frac{F_k}{F}
&&\text{(占用率)},\\
O_k&=\frac{R_k}{F\,\mathrm{TR}}
&&\text{(出现率，段/秒)},\\
C_k&=D_k\,O_k
&&\text{(同一窗口下的恒等式)},\\
P_{ij}&=\frac{N_{ij}}{\sum_{j'=1}^{4}N_{ij'}}
&&\text{(包含自循环的转移概率)}.
\end{aligned}
$$

**符号：** $F_k$ 为状态 $k$ 的有效帧数，$R_k$ 为其连续段数，$F=\sum_k F_k$ 为全部有效帧数，$N_{ij}$ 是同一连续有效块内从状态 $i$ 到状态 $j$ 的相邻标签对数。无可计算分母时对应指标记为未定义。若出现率显示为“段/分钟”，需使用 $60O_k$。

### 1.3 计算口径与表格读法

**差值怎么看。** 同一患者的影像差值按 ON 减 OFF 计算，负数表示 ON 时该指标较小；运动改善按 OFF 减 ON 计算，正数表示评分下降。原始 $P$ 为单项检验结果，$q$ 为同一预设检验家族中的 BH-FDR 校正值。BH4、BH20、BH36、BH80 的检验家族不同，不应混用。

$
q_{(i)}=\min\left\{1,\ \min_{j\ge i}\frac{m}{j}p_{(j)}\right\},
\qquad p_{(1)}\le\cdots\le p_{(m)}.
$

**符号：** $m$ 为预先规定的检验总数，$i$ 为升序排列位置。报告 $q<0.05$ 时，表示该项通过对应家族的 BH-FDR 校正。

**复核 A3 时用到的细节。** 每次扫描保留原有的 210 帧时间轴，仅分析有效帧。 [输入与滤波核查](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/2d66fb12b5883aa3a81f30c5cf9bd749d6ffaaad/V3_BOLD_Microstate_Method_Optimization/reports/input_and_filter_audit.md) · [冻结 A3 方法](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/2d66fb12b5883aa3a81f30c5cf9bd749d6ffaaad/V4_Microstate_Statistical_Significance/reports/Statistical_Methods.md) · [标签核验](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/58bb1ad27964150cfa5765018967f4604804222f/BOLD_Microstate_Behavior_ON_OFF/round4/transition/results/Transition_Run_Manifest.json)

- F1 和 N0 用于处理信号。每个连续有效段先去线性趋势和均值，各脑区再在扫描内做时间标准化。比较脑图形状时，每帧减去 78 区的平均值，再缩放到单位长度。
- G1 用于学习模板。每位受试者的总训练权重为 1，患者的 ON 和 OFF 各占 0.5，每次扫描再把自身权重均分给峰值帧。
- S1 用动态规划逐段求出第四步的最小代价序列，缺帧两侧分别标记。

---

## 二、结论一｜帕金森患者 OFF 状态下 M4 持续时间显著延长

### 方法与公式

先算每个人每种状态的平均持续时间，再比较 25 名 OFF 患者与 15 名健康对照。表中报告组均值之差，分布符合预定条件时用 Welch t 检验，其余情况用 Mann–Whitney U 检验。

$$
\Delta\bar D_k^{\,\mathrm{OFF-HC}}
=\bar D_{k,\mathrm{OFF}}-\bar D_{k,\mathrm{HC}}
$$

\bar D`$ 分别是 OFF 患者与 HC 的组内平均持续时间；差值单位为秒，正值表示 OFF 组持续时间更长。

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

### 解释

M4 在患者 OFF 条件下表现出更长的连续驻留，说明该空间状态的时间组织与健康对照不同。

这属于疾病相关的微状态时间特征，不代表 M4 必然是帕金森病特异性状态，也不能直接将其解释为运动抑制或某个功能网络的异常激活。

**与 WEiDA 的对应**

两种分析均发现了 OFF 患者与 HC 之间的脑状态动态异常，但 WEiDA 主要报告特定状态占比的异常，本研究的主要阳性指标是 M4 持续时间。

---

## 三、结论二｜ON 条件下 M2、M4 持续时间显著缩短

### 方法与公式

分别计算每名患者四种状态的 ON/OFF 持续时间差，再根据各态配对差值的分布使用双侧配对 t 检验或 Wilcoxon 符号秩检验，对四态一起做 BH 校正。

$$
\begin{aligned}
\Delta D_{p,k}&=D_{p,k}^{\mathrm{ON}}-D_{p,k}^{\mathrm{OFF}},\\
\overline{\Delta D}_k&=\frac{1}{n}\sum_{p=1}^{n}\Delta D_{p,k},
\qquad n=25.
\end{aligned}
$$

**符号**　$`p`$ 表示患者，$`k`$ 表示状态，两项 $`D`$ 是同一患者在 ON 和 OFF 时该状态的平均持续时间。$`\Delta D_{pk}`$ 是配对变化，负值表示 ON 时缩短。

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

### 解释

ON 条件与 M2、M4 的连续驻留特征变化有关。它说明特定 BOLD 空间模式的连续停留时间发生改变，脑功能改善与灵活性需要相应的测量证据。

**与 WEiDA 的对应**

两种方法均观察到 ON/OFF 条件下的脑状态时间动力学变化。但 WEiDA 未报告持续时间的显著正常化，因此本研究的 M2、M4 结果属于互补发现，而不是对该项指标的直接复现。

---

## 四、结论三｜ON 条件下 M4 持续时间向 HC 参照靠近

### 方法与公式

15 名健康对照的 M4 平均持续时间为 7.67 秒。对每名患者，分别算 ON 和 OFF 的 M4 持续时间与此均值相差多少秒，两个距离都取绝对值。

$$
\begin{aligned}
d_p^{\mathrm{OFF}}&=\left|D_{p,4}^{\mathrm{OFF}}-\bar D_{4,\mathrm{HC}}\right|,\\
d_p^{\mathrm{ON}}&=\left|D_{p,4}^{\mathrm{ON}}-\bar D_{4,\mathrm{HC}}\right|,\\
\Delta d_p&=d_p^{\mathrm{OFF}}-d_p^{\mathrm{ON}}.
\end{aligned}
$$

**符号**　$`D_{p4}`$ 是患者 $`p`$ 的 M4 平均持续时间，上标表示刺激条件，$`\bar{D}_{4,\mathrm{HC}}`$ 是健康对照的 M4 均值。每对竖线取距离的绝对值，$`\Delta d_p`$ 为正表示 ON 时更接近健康参照。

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

### 解释

M4 的疾病相关持续时间差异在 ON 条件下有所减小。

该方向与 WEiDA 部分动态指标向健康参照靠近的现象相似。此处估计量是单个持续时间指标与 HC 均值的绝对距离，统计等效性尚未判定。 [Round 2 健康参照报告](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/58bb1ad27964150cfa5765018967f4604804222f/BOLD_Microstate_Behavior_ON_OFF/round2/reports/ON_OFF_Round2_Report.md)

---

## 五、结论四｜ON/OFF 条件下整体微状态转换组织显著改变

### 方法与公式

在同一连续有效时间段内，对每一帧都记录紧接着的下一帧去了哪个状态，段末无下一帧时停止计数。四种起点各有四种去向，形成一张 4 行 4 列的表。以 M4 到 M1 为例，下一帧仍是 M4 的情况也计入分母。

$$
P_{ij}=\frac{N_{ij}}{\sum_{k=1}^{4}N_{ik}}
$$

**符号**　$`i`$ 是当前状态，$`j`$ 是下一帧的状态，$`N_{ij}`$ 数同一有效段内这样的相邻帧对。分母让 $`k`$ 遍历四个可能去向，包含仍停在 $`i`$ 的次数。$`P_{ij}`$ 是从 $`i`$ 出发下一帧到 $`j`$ 的概率。

对每名患者计算 12 条非对角路径的 ON−OFF 概率差，对**整条 12 维向量**做配对符号翻转，并在每次置换后重新计算固定迹收缩的 Wald 统计量。

$
\begin{aligned}
\boldsymbol\delta_p
&=\left(P_{p,ij}^{\mathrm{ON}}-P_{p,ij}^{\mathrm{OFF}}\right)_{i\ne j}
\in\mathbb R^{12},\\
\bar{\boldsymbol\delta}
&=\frac{1}{n}\sum_{p=1}^{n}\boldsymbol\delta_p,\\
\widehat\Sigma_{\alpha}
&=(1-\alpha)\widehat\Sigma+
\alpha\frac{\operatorname{tr}(\widehat\Sigma)}{12}I_{12},
\qquad\alpha=0.10,\\
W_{\mathrm{obs}}
&=n\,\bar{\boldsymbol\delta}^{\,\mathsf T}
\widehat\Sigma_{\alpha}^{-1}\bar{\boldsymbol\delta},
\qquad n=25,\\
p_{\mathrm{perm}}
&=\frac{1+\sum_{b=1}^{B}\mathbf1(W_b\ge W_{\mathrm{obs}})}{B+1},
\qquad B=10\,000.
\end{aligned}
$

**符号：** $\widehat\Sigma$ 为配对差向量的样本协方差矩阵，$I_{12}$ 为单位矩阵，$W_b$ 是第 $b$ 次**整人同号翻转**后重新估计协方差得到的平方 Wald 统计量。使用其右尾置换分布检验整体双侧变化。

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

### 解释

置换检验支持联合向量在 ON/OFF 条件间发生变化。各路径的方向、幅度和校正证据见 Round 4 路径报告。

**与 WEiDA 的对应**

两项研究均观察到神经调控条件相关的脑状态转换重组。WEiDA 主要定位了特定路径，本研究则获得了多维整体转移组织变化的统计证据。

---

## 六、结论五｜M4 的维持、进入和退出表现出方向性重组

### 方法与公式

当前帧是 M4 时，可以问两个不同的问题。第一个是下一帧有多大概率仍是 M4，第二个是已经离开 M4 时有多大概率去了 M1。两者的分母不同。

$$
P_{44}=\frac{N_{44}}{N_{41}+N_{42}+N_{43}+N_{44}}
$$

**符号**　$`N_{4j}`$ 是当前帧为 M4、下一帧为状态 $`j`$ 的次数。$`P_{44}`$ 是下一帧仍为 M4 的概率，离开 M4 的概率为 $`1-P_{44}`$。

$$
P_{41}^{\mathrm{exit}}=\frac{N_{41}}{N_{41}+N_{42}+N_{43}}
$$

**符号**　上标 $\mathrm{exit}$ 表示已经离开 M4，$P_{41}^{\mathrm{exit}}$ 是这些离开事件中下一帧为 M1 的比例。

$
P_{i4}=\frac{N_{i4}}{\sum_{j=1}^{4}N_{ij}},
\quad i\in\{1,2,3\},
\qquad P_{\mathrm{leave},4}=1-P_{44}.
$

进入 M4 的三条路径各自以 M1、M2、M3 的全部有效来源邻对为分母；离开概率与 M4 自循环概率严格互补。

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

### 解释

M4 自循环下降与连续驻留缩短来自同一标签序列。自循环与总离开概率在数学上互补。退出后最常见的组均值去向从 OFF 的 M2 变为 ON 的 M1。完整行分母和退出条件分母各有一个 36 项路径家族，两家族均无 BH 或 Holm 通过项。进入和退出方向保留为候选线索。 [M4 动力学与配对效应](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/58bb1ad27964150cfa5765018967f4604804222f/BOLD_Microstate_Behavior_ON_OFF/round5/reports/Round5_M4_Mechanistic_Report.md)

---

## 七、结论六｜M4 占用率降低主要由连续驻留时间缩短构成

### 方法与公式

占用率是该状态帧数占全部有效帧的比例，出现率是该状态的连续段数除以总有效时间。把时间都换算成秒，就能区分某种状态是每次停留变短，还是出现次数变少。

$$
C_k=\frac{F_k}{F}=D_k O_k,
\qquad O_k=\frac{R_k}{F\,\mathrm{TR}}\quad(\text{段/秒})
$$

F_k`$、# STN-DBS 帕金森病 BOLD 微状态动力学研究阶段性报告

本研究用静息态 fMRI 比较同一批帕金森病患者在脑深部刺激开启（ON）和关闭（OFF）时的脑活动。**ON 时，M2 和 M4 每次连续出现的时间平均缩短了 2.23 秒和 3.07 秒。** 患者的运动总分也平均下降了 20.68 分，但微状态变化幅度与个人运动改善幅度的关联均未通过预设的多重比较校正。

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

HC 指健康对照。本队列有 15 名 HC 提供影像参照，WEiDA 原论文报告了 16 名。项目中的 HC 评分零值是描述性约定，原始运动评估记录待核实。脑—行为关联使用患者的 ON/OFF 配对历史评分。 [临床访视审计](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/58bb1ad27964150cfa5765018967f4604804222f/BOLD_Microstate_Behavior_ON_OFF/round4/audit/Clinical_Timing_Audit_Report.md) · [WEiDA 原论文](https://doi.org/10.1038/s41531-026-01354-3)

### 1.2 微状态怎么计算

**方法流程：** 将 BOLD 信号转换为 78 个脑区的时间序列，计算 GFP 峰值，使用五折折外训练生成四张空间模板，逐帧解码并统一状态编号，最后提取时间动力学指标。

M1–M4 是四种 78 维**空间模式**；每次扫描对每帧分配一个状态标签，标签随时间的变化才是微状态序列。空间模板整体反号不影响极性不敏感的匹配结果。

#### 第一步　提取 78 个 ROI 的 BOLD 时间序列

对预处理后的 BOLD 影像按 AAL78 图谱提取各 ROI 的体素均值，之后沿用冻结流程中的 0.01–0.08 Hz 信号口径、去趋势和标准化。

$$
x_{t,r}=\frac{1}{|V_r|}\sum_{v\in V_r}b_{t,v},
\qquad X=(x_{t,r})\in\mathbb{R}^{T\times78}
$$

**符号：** $t$ 是帧号，$r\in\{1,\ldots,78\}$ 是脑区编号，$V_r$ 是该脑区的体素集合，$b_{t,v}$ 为体素信号，$x_{t,r}$ 为 ROI 均值，$T$ 为扫描时间点数。TR 为 2.1 秒。此式表示 ROI 提取，不意味着重新滤波已滤波的体素图像。

#### 第二步　计算 GFP 并选择峰值帧

对每个 ROI 在有效连续段内去趋势、在扫描内按时间标准化为 $y_{t,r}$，计算一帧的空间标准差，仅选取严格高于前后相邻有效帧的局部峰用于训练。

$$
\begin{aligned}
\bar y_t&=\frac{1}{78}\sum_{r=1}^{78}y_{t,r},\\
g_t&=\sqrt{\frac{1}{78}\sum_{r=1}^{78}(y_{t,r}-\bar y_t)^2},\\
t\in\mathcal T_{\mathrm{peak}}
&\iff g_t>g_{t-1}\ \text{且}\ g_t>g_{t+1}.
\end{aligned}
$$

**符号：** $\bar y_t$ 是该帧的 ROI 空间均值，$g_t$ 为全局场功率（GFP），$\mathcal T_{\mathrm{peak}}$ 为峰值时间点集合。前后两帧必须属于同一连续有效段。

#### 第三步　从峰值帧训练四张空间模板

对每个峰值脑图进行空间去均值与 L2 归一化，以空间相关系数平方和 GFP 峰权重衡量模板拟合，并将同一患者的 ON/OFF 放在同一留出折。

$$
\begin{aligned}
\widetilde{\boldsymbol y}_t
&=\frac{\boldsymbol y_t-\bar y_t\boldsymbol 1}
{\|\boldsymbol y_t-\bar y_t\boldsymbol 1\|_2},\\
c_{m,k}&=\operatorname{corr}
(\widetilde{\boldsymbol y}_m,\boldsymbol M_k),\\
Q&=\frac{\displaystyle\sum_{m=1}^{M}a_m\max_{1\le k\le4}c_{m,k}^{\,2}}
{\displaystyle\sum_{m=1}^{M}a_m}.
\end{aligned}
$$

**符号：** $\boldsymbol M_k\in\mathbb R^{78}$ 为第 $k$ 张空间模板，$m$ 为峰值帧编号，$M$ 为训练峰值总数，$c_{m,k}$ 为 Pearson 空间相关，$a_m$ 为训练权重。每位受试者的总训练权重为 1，同一患者的 ON/OFF 各占 0.5，再分配给峰值帧。$Q$ 是加权拟合分数，相关平方使模板整体正负号不改变得分。

#### 第四步　使用动态规划逐帧解码

对留出扫描的每个连续有效块，联合最小化逐帧模板拟合误差与状态切换惩罚，得到该块的最优标签序列。

$$
\begin{aligned}
\boldsymbol z_B^{\,*}
&=\underset{\boldsymbol z_B\in\{1,2,3,4\}^{|B|}}{\arg\min}L_B(\boldsymbol z_B),\\
L_B(\boldsymbol z_B)
&=\sum_{t\in B}w_t(1-c_{t,z_t}^{\,2})
+\lambda\!\!\sum_{\substack{t\in B\\t-1\in B}}
\mathbf1(z_t\ne z_{t-1}),\\
w_t&=\frac{g_t^2}
{\displaystyle\frac{1}{F}\sum_{u\in\mathcal T_{\mathrm{valid}}}g_u^2},
\qquad\lambda=0.04.
\end{aligned}
$$

**符号：** $B$ 是连续有效时间块，$z_t\in\{1,2,3,4\}$ 是候选状态标签，$c_{t,z_t}$ 为该帧与所选模板的空间相关，$w_t$ 为本扫描 GFP 平方归一化权重，$F$ 是有效帧数。指示函数 $\mathbf1(\cdot)$ 在相邻标签不同时为 1；不同有效块之间不累计切换次数。

#### 第五步　五折模板统一 M1–M4 编号

将各折的四张模板与第 0 折的参考模板做一一匹配，以绝对空间相关总和最大的映射统一状态编号。

$$
\begin{aligned}
h_{k,j}&=\operatorname{corr}
(\boldsymbol M_k^{(\mathrm{fold})},\boldsymbol M_j^{(0)}),\\
\pi^*&=\underset{\pi\in\mathfrak S_4}{\arg\max}
\sum_{k=1}^{4}|h_{k,\pi(k)}|,\\
s_t&=\pi^*(z_t).
\end{aligned}
$$

**符号：** $\mathfrak S_4$ 为四个状态的一一排列集合，$\pi^*(k)$ 为本折状态 $k$ 对应的参考编号，$s_t$ 为统一后的状态标签。本研究复用已冻结的匹配及质量门槛，不重新训练或重新匹配。

#### 第六步　从标签序列提取时间动力学

把每个状态的相邻有效帧合并为连续段，缺帧和状态改变均构成分段边界，据此计算平均持续时间、占用率、出现率与转移概率。

$$
\begin{aligned}
D_k&=\frac{F_k\,\mathrm{TR}}{R_k}
&&\text{(平均持续时间，秒)},\\
C_k&=\frac{F_k}{F}
&&\text{(占用率)},\\
O_k&=\frac{R_k}{F\,\mathrm{TR}}
&&\text{(出现率，段/秒)},\\
C_k&=D_k\,O_k
&&\text{(同一窗口下的恒等式)},\\
P_{ij}&=\frac{N_{ij}}{\sum_{j'=1}^{4}N_{ij'}}
&&\text{(包含自循环的转移概率)}.
\end{aligned}
$$

**符号：** $F_k$ 为状态 $k$ 的有效帧数，$R_k$ 为其连续段数，$F=\sum_k F_k$ 为全部有效帧数，$N_{ij}$ 是同一连续有效块内从状态 $i$ 到状态 $j$ 的相邻标签对数。无可计算分母时对应指标记为未定义。若出现率显示为“段/分钟”，需使用 $60O_k$。

### 1.3 计算口径与表格读法

**差值怎么看。** 同一患者的影像差值按 ON 减 OFF 计算，负数表示 ON 时该指标较小；运动改善按 OFF 减 ON 计算，正数表示评分下降。原始 $P$ 为单项检验结果，$q$ 为同一预设检验家族中的 BH-FDR 校正值。BH4、BH20、BH36、BH80 的检验家族不同，不应混用。

$
q_{(i)}=\min\left\{1,\ \min_{j\ge i}\frac{m}{j}p_{(j)}\right\},
\qquad p_{(1)}\le\cdots\le p_{(m)}.
$

**符号：** $m$ 为预先规定的检验总数，$i$ 为升序排列位置。报告 $q<0.05$ 时，表示该项通过对应家族的 BH-FDR 校正。

**复核 A3 时用到的细节。** 每次扫描保留原有的 210 帧时间轴，仅分析有效帧。 [输入与滤波核查](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/2d66fb12b5883aa3a81f30c5cf9bd749d6ffaaad/V3_BOLD_Microstate_Method_Optimization/reports/input_and_filter_audit.md) · [冻结 A3 方法](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/2d66fb12b5883aa3a81f30c5cf9bd749d6ffaaad/V4_Microstate_Statistical_Significance/reports/Statistical_Methods.md) · [标签核验](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/58bb1ad27964150cfa5765018967f4604804222f/BOLD_Microstate_Behavior_ON_OFF/round4/transition/results/Transition_Run_Manifest.json)

- F1 和 N0 用于处理信号。每个连续有效段先去线性趋势和均值，各脑区再在扫描内做时间标准化。比较脑图形状时，每帧减去 78 区的平均值，再缩放到单位长度。
- G1 用于学习模板。每位受试者的总训练权重为 1，患者的 ON 和 OFF 各占 0.5，每次扫描再把自身权重均分给峰值帧。
- S1 用动态规划逐段求出第四步的最小代价序列，缺帧两侧分别标记。

---

## 二、结论一｜帕金森患者 OFF 状态下 M4 持续时间显著延长

### 方法与公式

先算每个人每种状态的平均持续时间，再比较 25 名 OFF 患者与 15 名健康对照。表中报告组均值之差，分布符合预定条件时用 Welch t 检验，其余情况用 Mann–Whitney U 检验。

$$
\Delta\bar D_k^{\,\mathrm{OFF-HC}}
=\bar D_{k,\mathrm{OFF}}-\bar D_{k,\mathrm{HC}}
$$

**符号**　# STN-DBS 帕金森病 BOLD 微状态动力学研究阶段性报告

本研究用静息态 fMRI 比较同一批帕金森病患者在脑深部刺激开启（ON）和关闭（OFF）时的脑活动。**ON 时，M2 和 M4 每次连续出现的时间平均缩短了 2.23 秒和 3.07 秒。** 患者的运动总分也平均下降了 20.68 分，但微状态变化幅度与个人运动改善幅度的关联均未通过预设的多重比较校正。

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

HC 指健康对照。本队列有 15 名 HC 提供影像参照，WEiDA 原论文报告了 16 名。项目中的 HC 评分零值是描述性约定，原始运动评估记录待核实。脑—行为关联使用患者的 ON/OFF 配对历史评分。 [临床访视审计](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/58bb1ad27964150cfa5765018967f4604804222f/BOLD_Microstate_Behavior_ON_OFF/round4/audit/Clinical_Timing_Audit_Report.md) · [WEiDA 原论文](https://doi.org/10.1038/s41531-026-01354-3)

### 1.2 微状态怎么计算

**方法流程：** 将 BOLD 信号转换为 78 个脑区的时间序列，计算 GFP 峰值，使用五折折外训练生成四张空间模板，逐帧解码并统一状态编号，最后提取时间动力学指标。

M1–M4 是四种 78 维**空间模式**；每次扫描对每帧分配一个状态标签，标签随时间的变化才是微状态序列。空间模板整体反号不影响极性不敏感的匹配结果。

#### 第一步　提取 78 个 ROI 的 BOLD 时间序列

对预处理后的 BOLD 影像按 AAL78 图谱提取各 ROI 的体素均值，之后沿用冻结流程中的 0.01–0.08 Hz 信号口径、去趋势和标准化。

$$
x_{t,r}=\frac{1}{|V_r|}\sum_{v\in V_r}b_{t,v},
\qquad X=(x_{t,r})\in\mathbb{R}^{T\times78}
$$

**符号：** $t$ 是帧号，$r\in\{1,\ldots,78\}$ 是脑区编号，$V_r$ 是该脑区的体素集合，$b_{t,v}$ 为体素信号，$x_{t,r}$ 为 ROI 均值，$T$ 为扫描时间点数。TR 为 2.1 秒。此式表示 ROI 提取，不意味着重新滤波已滤波的体素图像。

#### 第二步　计算 GFP 并选择峰值帧

对每个 ROI 在有效连续段内去趋势、在扫描内按时间标准化为 $y_{t,r}$，计算一帧的空间标准差，仅选取严格高于前后相邻有效帧的局部峰用于训练。

$$
\begin{aligned}
\bar y_t&=\frac{1}{78}\sum_{r=1}^{78}y_{t,r},\\
g_t&=\sqrt{\frac{1}{78}\sum_{r=1}^{78}(y_{t,r}-\bar y_t)^2},\\
t\in\mathcal T_{\mathrm{peak}}
&\iff g_t>g_{t-1}\ \text{且}\ g_t>g_{t+1}.
\end{aligned}
$$

**符号：** $\bar y_t$ 是该帧的 ROI 空间均值，$g_t$ 为全局场功率（GFP），$\mathcal T_{\mathrm{peak}}$ 为峰值时间点集合。前后两帧必须属于同一连续有效段。

#### 第三步　从峰值帧训练四张空间模板

对每个峰值脑图进行空间去均值与 L2 归一化，以空间相关系数平方和 GFP 峰权重衡量模板拟合，并将同一患者的 ON/OFF 放在同一留出折。

$$
\begin{aligned}
\widetilde{\boldsymbol y}_t
&=\frac{\boldsymbol y_t-\bar y_t\boldsymbol 1}
{\|\boldsymbol y_t-\bar y_t\boldsymbol 1\|_2},\\
c_{m,k}&=\operatorname{corr}
(\widetilde{\boldsymbol y}_m,\boldsymbol M_k),\\
Q&=\frac{\displaystyle\sum_{m=1}^{M}a_m\max_{1\le k\le4}c_{m,k}^{\,2}}
{\displaystyle\sum_{m=1}^{M}a_m}.
\end{aligned}
$$

**符号：** $\boldsymbol M_k\in\mathbb R^{78}$ 为第 $k$ 张空间模板，$m$ 为峰值帧编号，$M$ 为训练峰值总数，$c_{m,k}$ 为 Pearson 空间相关，$a_m$ 为训练权重。每位受试者的总训练权重为 1，同一患者的 ON/OFF 各占 0.5，再分配给峰值帧。$Q$ 是加权拟合分数，相关平方使模板整体正负号不改变得分。

#### 第四步　使用动态规划逐帧解码

对留出扫描的每个连续有效块，联合最小化逐帧模板拟合误差与状态切换惩罚，得到该块的最优标签序列。

$$
\begin{aligned}
\boldsymbol z_B^{\,*}
&=\underset{\boldsymbol z_B\in\{1,2,3,4\}^{|B|}}{\arg\min}L_B(\boldsymbol z_B),\\
L_B(\boldsymbol z_B)
&=\sum_{t\in B}w_t(1-c_{t,z_t}^{\,2})
+\lambda\!\!\sum_{\substack{t\in B\\t-1\in B}}
\mathbf1(z_t\ne z_{t-1}),\\
w_t&=\frac{g_t^2}
{\displaystyle\frac{1}{F}\sum_{u\in\mathcal T_{\mathrm{valid}}}g_u^2},
\qquad\lambda=0.04.
\end{aligned}
$$

**符号：** $B$ 是连续有效时间块，$z_t\in\{1,2,3,4\}$ 是候选状态标签，$c_{t,z_t}$ 为该帧与所选模板的空间相关，$w_t$ 为本扫描 GFP 平方归一化权重，$F$ 是有效帧数。指示函数 $\mathbf1(\cdot)$ 在相邻标签不同时为 1；不同有效块之间不累计切换次数。

#### 第五步　五折模板统一 M1–M4 编号

将各折的四张模板与第 0 折的参考模板做一一匹配，以绝对空间相关总和最大的映射统一状态编号。

$$
\begin{aligned}
h_{k,j}&=\operatorname{corr}
(\boldsymbol M_k^{(\mathrm{fold})},\boldsymbol M_j^{(0)}),\\
\pi^*&=\underset{\pi\in\mathfrak S_4}{\arg\max}
\sum_{k=1}^{4}|h_{k,\pi(k)}|,\\
s_t&=\pi^*(z_t).
\end{aligned}
$$

**符号：** $\mathfrak S_4$ 为四个状态的一一排列集合，$\pi^*(k)$ 为本折状态 $k$ 对应的参考编号，$s_t$ 为统一后的状态标签。本研究复用已冻结的匹配及质量门槛，不重新训练或重新匹配。

#### 第六步　从标签序列提取时间动力学

把每个状态的相邻有效帧合并为连续段，缺帧和状态改变均构成分段边界，据此计算平均持续时间、占用率、出现率与转移概率。

$$
\begin{aligned}
D_k&=\frac{F_k\,\mathrm{TR}}{R_k}
&&\text{(平均持续时间，秒)},\\
C_k&=\frac{F_k}{F}
&&\text{(占用率)},\\
O_k&=\frac{R_k}{F\,\mathrm{TR}}
&&\text{(出现率，段/秒)},\\
C_k&=D_k\,O_k
&&\text{(同一窗口下的恒等式)},\\
P_{ij}&=\frac{N_{ij}}{\sum_{j'=1}^{4}N_{ij'}}
&&\text{(包含自循环的转移概率)}.
\end{aligned}
$$

**符号：** $F_k$ 为状态 $k$ 的有效帧数，$R_k$ 为其连续段数，$F=\sum_k F_k$ 为全部有效帧数，$N_{ij}$ 是同一连续有效块内从状态 $i$ 到状态 $j$ 的相邻标签对数。无可计算分母时对应指标记为未定义。若出现率显示为“段/分钟”，需使用 $60O_k$。

### 1.3 计算口径与表格读法

**差值怎么看。** 同一患者的影像差值按 ON 减 OFF 计算，负数表示 ON 时该指标较小；运动改善按 OFF 减 ON 计算，正数表示评分下降。原始 $P$ 为单项检验结果，$q$ 为同一预设检验家族中的 BH-FDR 校正值。BH4、BH20、BH36、BH80 的检验家族不同，不应混用。

$
q_{(i)}=\min\left\{1,\ \min_{j\ge i}\frac{m}{j}p_{(j)}\right\},
\qquad p_{(1)}\le\cdots\le p_{(m)}.
$

**符号：** $m$ 为预先规定的检验总数，$i$ 为升序排列位置。报告 $q<0.05$ 时，表示该项通过对应家族的 BH-FDR 校正。

**复核 A3 时用到的细节。** 每次扫描保留原有的 210 帧时间轴，仅分析有效帧。 [输入与滤波核查](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/2d66fb12b5883aa3a81f30c5cf9bd749d6ffaaad/V3_BOLD_Microstate_Method_Optimization/reports/input_and_filter_audit.md) · [冻结 A3 方法](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/2d66fb12b5883aa3a81f30c5cf9bd749d6ffaaad/V4_Microstate_Statistical_Significance/reports/Statistical_Methods.md) · [标签核验](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/58bb1ad27964150cfa5765018967f4604804222f/BOLD_Microstate_Behavior_ON_OFF/round4/transition/results/Transition_Run_Manifest.json)

- F1 和 N0 用于处理信号。每个连续有效段先去线性趋势和均值，各脑区再在扫描内做时间标准化。比较脑图形状时，每帧减去 78 区的平均值，再缩放到单位长度。
- G1 用于学习模板。每位受试者的总训练权重为 1，患者的 ON 和 OFF 各占 0.5，每次扫描再把自身权重均分给峰值帧。
- S1 用动态规划逐段求出第四步的最小代价序列，缺帧两侧分别标记。

---

## 二、结论一｜帕金森患者 OFF 状态下 M4 持续时间显著延长

### 方法与公式

先算每个人每种状态的平均持续时间，再比较 25 名 OFF 患者与 15 名健康对照。表中报告组均值之差，分布符合预定条件时用 Welch t 检验，其余情况用 Mann–Whitney U 检验。

$$
\Delta\bar D_k^{\,\mathrm{OFF-HC}}
=\bar D_{k,\mathrm{OFF}}-\bar D_{k,\mathrm{HC}}
$$

k`$ 是状态编号，两项 # STN-DBS 帕金森病 BOLD 微状态动力学研究阶段性报告

本研究用静息态 fMRI 比较同一批帕金森病患者在脑深部刺激开启（ON）和关闭（OFF）时的脑活动。**ON 时，M2 和 M4 每次连续出现的时间平均缩短了 2.23 秒和 3.07 秒。** 患者的运动总分也平均下降了 20.68 分，但微状态变化幅度与个人运动改善幅度的关联均未通过预设的多重比较校正。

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

HC 指健康对照。本队列有 15 名 HC 提供影像参照，WEiDA 原论文报告了 16 名。项目中的 HC 评分零值是描述性约定，原始运动评估记录待核实。脑—行为关联使用患者的 ON/OFF 配对历史评分。 [临床访视审计](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/58bb1ad27964150cfa5765018967f4604804222f/BOLD_Microstate_Behavior_ON_OFF/round4/audit/Clinical_Timing_Audit_Report.md) · [WEiDA 原论文](https://doi.org/10.1038/s41531-026-01354-3)

### 1.2 微状态怎么计算

**方法流程：** 将 BOLD 信号转换为 78 个脑区的时间序列，计算 GFP 峰值，使用五折折外训练生成四张空间模板，逐帧解码并统一状态编号，最后提取时间动力学指标。

M1–M4 是四种 78 维**空间模式**；每次扫描对每帧分配一个状态标签，标签随时间的变化才是微状态序列。空间模板整体反号不影响极性不敏感的匹配结果。

#### 第一步　提取 78 个 ROI 的 BOLD 时间序列

对预处理后的 BOLD 影像按 AAL78 图谱提取各 ROI 的体素均值，之后沿用冻结流程中的 0.01–0.08 Hz 信号口径、去趋势和标准化。

$$
x_{t,r}=\frac{1}{|V_r|}\sum_{v\in V_r}b_{t,v},
\qquad X=(x_{t,r})\in\mathbb{R}^{T\times78}
$$

**符号：** $t$ 是帧号，$r\in\{1,\ldots,78\}$ 是脑区编号，$V_r$ 是该脑区的体素集合，$b_{t,v}$ 为体素信号，$x_{t,r}$ 为 ROI 均值，$T$ 为扫描时间点数。TR 为 2.1 秒。此式表示 ROI 提取，不意味着重新滤波已滤波的体素图像。

#### 第二步　计算 GFP 并选择峰值帧

对每个 ROI 在有效连续段内去趋势、在扫描内按时间标准化为 $y_{t,r}$，计算一帧的空间标准差，仅选取严格高于前后相邻有效帧的局部峰用于训练。

$$
\begin{aligned}
\bar y_t&=\frac{1}{78}\sum_{r=1}^{78}y_{t,r},\\
g_t&=\sqrt{\frac{1}{78}\sum_{r=1}^{78}(y_{t,r}-\bar y_t)^2},\\
t\in\mathcal T_{\mathrm{peak}}
&\iff g_t>g_{t-1}\ \text{且}\ g_t>g_{t+1}.
\end{aligned}
$$

**符号：** $\bar y_t$ 是该帧的 ROI 空间均值，$g_t$ 为全局场功率（GFP），$\mathcal T_{\mathrm{peak}}$ 为峰值时间点集合。前后两帧必须属于同一连续有效段。

#### 第三步　从峰值帧训练四张空间模板

对每个峰值脑图进行空间去均值与 L2 归一化，以空间相关系数平方和 GFP 峰权重衡量模板拟合，并将同一患者的 ON/OFF 放在同一留出折。

$$
\begin{aligned}
\widetilde{\boldsymbol y}_t
&=\frac{\boldsymbol y_t-\bar y_t\boldsymbol 1}
{\|\boldsymbol y_t-\bar y_t\boldsymbol 1\|_2},\\
c_{m,k}&=\operatorname{corr}
(\widetilde{\boldsymbol y}_m,\boldsymbol M_k),\\
Q&=\frac{\displaystyle\sum_{m=1}^{M}a_m\max_{1\le k\le4}c_{m,k}^{\,2}}
{\displaystyle\sum_{m=1}^{M}a_m}.
\end{aligned}
$$

**符号：** $\boldsymbol M_k\in\mathbb R^{78}$ 为第 $k$ 张空间模板，$m$ 为峰值帧编号，$M$ 为训练峰值总数，$c_{m,k}$ 为 Pearson 空间相关，$a_m$ 为训练权重。每位受试者的总训练权重为 1，同一患者的 ON/OFF 各占 0.5，再分配给峰值帧。$Q$ 是加权拟合分数，相关平方使模板整体正负号不改变得分。

#### 第四步　使用动态规划逐帧解码

对留出扫描的每个连续有效块，联合最小化逐帧模板拟合误差与状态切换惩罚，得到该块的最优标签序列。

$$
\begin{aligned}
\boldsymbol z_B^{\,*}
&=\underset{\boldsymbol z_B\in\{1,2,3,4\}^{|B|}}{\arg\min}L_B(\boldsymbol z_B),\\
L_B(\boldsymbol z_B)
&=\sum_{t\in B}w_t(1-c_{t,z_t}^{\,2})
+\lambda\!\!\sum_{\substack{t\in B\\t-1\in B}}
\mathbf1(z_t\ne z_{t-1}),\\
w_t&=\frac{g_t^2}
{\displaystyle\frac{1}{F}\sum_{u\in\mathcal T_{\mathrm{valid}}}g_u^2},
\qquad\lambda=0.04.
\end{aligned}
$$

**符号：** $B$ 是连续有效时间块，$z_t\in\{1,2,3,4\}$ 是候选状态标签，$c_{t,z_t}$ 为该帧与所选模板的空间相关，$w_t$ 为本扫描 GFP 平方归一化权重，$F$ 是有效帧数。指示函数 $\mathbf1(\cdot)$ 在相邻标签不同时为 1；不同有效块之间不累计切换次数。

#### 第五步　五折模板统一 M1–M4 编号

将各折的四张模板与第 0 折的参考模板做一一匹配，以绝对空间相关总和最大的映射统一状态编号。

$$
\begin{aligned}
h_{k,j}&=\operatorname{corr}
(\boldsymbol M_k^{(\mathrm{fold})},\boldsymbol M_j^{(0)}),\\
\pi^*&=\underset{\pi\in\mathfrak S_4}{\arg\max}
\sum_{k=1}^{4}|h_{k,\pi(k)}|,\\
s_t&=\pi^*(z_t).
\end{aligned}
$$

**符号：** $\mathfrak S_4$ 为四个状态的一一排列集合，$\pi^*(k)$ 为本折状态 $k$ 对应的参考编号，$s_t$ 为统一后的状态标签。本研究复用已冻结的匹配及质量门槛，不重新训练或重新匹配。

#### 第六步　从标签序列提取时间动力学

把每个状态的相邻有效帧合并为连续段，缺帧和状态改变均构成分段边界，据此计算平均持续时间、占用率、出现率与转移概率。

$$
\begin{aligned}
D_k&=\frac{F_k\,\mathrm{TR}}{R_k}
&&\text{(平均持续时间，秒)},\\
C_k&=\frac{F_k}{F}
&&\text{(占用率)},\\
O_k&=\frac{R_k}{F\,\mathrm{TR}}
&&\text{(出现率，段/秒)},\\
C_k&=D_k\,O_k
&&\text{(同一窗口下的恒等式)},\\
P_{ij}&=\frac{N_{ij}}{\sum_{j'=1}^{4}N_{ij'}}
&&\text{(包含自循环的转移概率)}.
\end{aligned}
$$

**符号：** $F_k$ 为状态 $k$ 的有效帧数，$R_k$ 为其连续段数，$F=\sum_k F_k$ 为全部有效帧数，$N_{ij}$ 是同一连续有效块内从状态 $i$ 到状态 $j$ 的相邻标签对数。无可计算分母时对应指标记为未定义。若出现率显示为“段/分钟”，需使用 $60O_k$。

### 1.3 计算口径与表格读法

**差值怎么看。** 同一患者的影像差值按 ON 减 OFF 计算，负数表示 ON 时该指标较小；运动改善按 OFF 减 ON 计算，正数表示评分下降。原始 $P$ 为单项检验结果，$q$ 为同一预设检验家族中的 BH-FDR 校正值。BH4、BH20、BH36、BH80 的检验家族不同，不应混用。

$
q_{(i)}=\min\left\{1,\ \min_{j\ge i}\frac{m}{j}p_{(j)}\right\},
\qquad p_{(1)}\le\cdots\le p_{(m)}.
$

**符号：** $m$ 为预先规定的检验总数，$i$ 为升序排列位置。报告 $q<0.05$ 时，表示该项通过对应家族的 BH-FDR 校正。

**复核 A3 时用到的细节。** 每次扫描保留原有的 210 帧时间轴，仅分析有效帧。 [输入与滤波核查](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/2d66fb12b5883aa3a81f30c5cf9bd749d6ffaaad/V3_BOLD_Microstate_Method_Optimization/reports/input_and_filter_audit.md) · [冻结 A3 方法](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/2d66fb12b5883aa3a81f30c5cf9bd749d6ffaaad/V4_Microstate_Statistical_Significance/reports/Statistical_Methods.md) · [标签核验](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/58bb1ad27964150cfa5765018967f4604804222f/BOLD_Microstate_Behavior_ON_OFF/round4/transition/results/Transition_Run_Manifest.json)

- F1 和 N0 用于处理信号。每个连续有效段先去线性趋势和均值，各脑区再在扫描内做时间标准化。比较脑图形状时，每帧减去 78 区的平均值，再缩放到单位长度。
- G1 用于学习模板。每位受试者的总训练权重为 1，患者的 ON 和 OFF 各占 0.5，每次扫描再把自身权重均分给峰值帧。
- S1 用动态规划逐段求出第四步的最小代价序列，缺帧两侧分别标记。

---

## 二、结论一｜帕金森患者 OFF 状态下 M4 持续时间显著延长

### 方法与公式

先算每个人每种状态的平均持续时间，再比较 25 名 OFF 患者与 15 名健康对照。表中报告组均值之差，分布符合预定条件时用 Welch t 检验，其余情况用 Mann–Whitney U 检验。

$$
\Delta\bar D_k^{\,\mathrm{OFF-HC}}
=\bar D_{k,\mathrm{OFF}}-\bar D_{k,\mathrm{HC}}
$$

\bar D`$ 分别是 OFF 患者与 HC 的组内平均持续时间；差值单位为秒，正值表示 OFF 组持续时间更长。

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

### 解释

M4 在患者 OFF 条件下表现出更长的连续驻留，说明该空间状态的时间组织与健康对照不同。

这属于疾病相关的微状态时间特征，不代表 M4 必然是帕金森病特异性状态，也不能直接将其解释为运动抑制或某个功能网络的异常激活。

**与 WEiDA 的对应**

两种分析均发现了 OFF 患者与 HC 之间的脑状态动态异常，但 WEiDA 主要报告特定状态占比的异常，本研究的主要阳性指标是 M4 持续时间。

---

## 三、结论二｜ON 条件下 M2、M4 持续时间显著缩短

### 方法与公式

分别计算每名患者四种状态的 ON/OFF 持续时间差，再根据各态配对差值的分布使用双侧配对 t 检验或 Wilcoxon 符号秩检验，对四态一起做 BH 校正。

$$
\begin{aligned}
\Delta D_{p,k}&=D_{p,k}^{\mathrm{ON}}-D_{p,k}^{\mathrm{OFF}},\\
\overline{\Delta D}_k&=\frac{1}{n}\sum_{p=1}^{n}\Delta D_{p,k},
\qquad n=25.
\end{aligned}
$$

**符号**　$`p`$ 表示患者，$`k`$ 表示状态，两项 $`D`$ 是同一患者在 ON 和 OFF 时该状态的平均持续时间。$`\Delta D_{pk}`$ 是配对变化，负值表示 ON 时缩短。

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

### 解释

ON 条件与 M2、M4 的连续驻留特征变化有关。它说明特定 BOLD 空间模式的连续停留时间发生改变，脑功能改善与灵活性需要相应的测量证据。

**与 WEiDA 的对应**

两种方法均观察到 ON/OFF 条件下的脑状态时间动力学变化。但 WEiDA 未报告持续时间的显著正常化，因此本研究的 M2、M4 结果属于互补发现，而不是对该项指标的直接复现。

---

## 四、结论三｜ON 条件下 M4 持续时间向 HC 参照靠近

### 方法与公式

15 名健康对照的 M4 平均持续时间为 7.67 秒。对每名患者，分别算 ON 和 OFF 的 M4 持续时间与此均值相差多少秒，两个距离都取绝对值。

$$
\begin{aligned}
d_p^{\mathrm{OFF}}&=\left|D_{p,4}^{\mathrm{OFF}}-\bar D_{4,\mathrm{HC}}\right|,\\
d_p^{\mathrm{ON}}&=\left|D_{p,4}^{\mathrm{ON}}-\bar D_{4,\mathrm{HC}}\right|,\\
\Delta d_p&=d_p^{\mathrm{OFF}}-d_p^{\mathrm{ON}}.
\end{aligned}
$$

**符号**　$`D_{p4}`$ 是患者 $`p`$ 的 M4 平均持续时间，上标表示刺激条件，$`\bar{D}_{4,\mathrm{HC}}`$ 是健康对照的 M4 均值。每对竖线取距离的绝对值，$`\Delta d_p`$ 为正表示 ON 时更接近健康参照。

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

### 解释

M4 的疾病相关持续时间差异在 ON 条件下有所减小。

该方向与 WEiDA 部分动态指标向健康参照靠近的现象相似。此处估计量是单个持续时间指标与 HC 均值的绝对距离，统计等效性尚未判定。 [Round 2 健康参照报告](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/58bb1ad27964150cfa5765018967f4604804222f/BOLD_Microstate_Behavior_ON_OFF/round2/reports/ON_OFF_Round2_Report.md)

---

## 五、结论四｜ON/OFF 条件下整体微状态转换组织显著改变

### 方法与公式

在同一连续有效时间段内，对每一帧都记录紧接着的下一帧去了哪个状态，段末无下一帧时停止计数。四种起点各有四种去向，形成一张 4 行 4 列的表。以 M4 到 M1 为例，下一帧仍是 M4 的情况也计入分母。

$$
P_{ij}=\frac{N_{ij}}{\sum_{k=1}^{4}N_{ik}}
$$

**符号**　$`i`$ 是当前状态，$`j`$ 是下一帧的状态，$`N_{ij}`$ 数同一有效段内这样的相邻帧对。分母让 $`k`$ 遍历四个可能去向，包含仍停在 $`i`$ 的次数。$`P_{ij}`$ 是从 $`i`$ 出发下一帧到 $`j`$ 的概率。

对每名患者计算 12 条非对角路径的 ON−OFF 概率差，对**整条 12 维向量**做配对符号翻转，并在每次置换后重新计算固定迹收缩的 Wald 统计量。

$
\begin{aligned}
\boldsymbol\delta_p
&=\left(P_{p,ij}^{\mathrm{ON}}-P_{p,ij}^{\mathrm{OFF}}\right)_{i\ne j}
\in\mathbb R^{12},\\
\bar{\boldsymbol\delta}
&=\frac{1}{n}\sum_{p=1}^{n}\boldsymbol\delta_p,\\
\widehat\Sigma_{\alpha}
&=(1-\alpha)\widehat\Sigma+
\alpha\frac{\operatorname{tr}(\widehat\Sigma)}{12}I_{12},
\qquad\alpha=0.10,\\
W_{\mathrm{obs}}
&=n\,\bar{\boldsymbol\delta}^{\,\mathsf T}
\widehat\Sigma_{\alpha}^{-1}\bar{\boldsymbol\delta},
\qquad n=25,\\
p_{\mathrm{perm}}
&=\frac{1+\sum_{b=1}^{B}\mathbf1(W_b\ge W_{\mathrm{obs}})}{B+1},
\qquad B=10\,000.
\end{aligned}
$

**符号：** $\widehat\Sigma$ 为配对差向量的样本协方差矩阵，$I_{12}$ 为单位矩阵，$W_b$ 是第 $b$ 次**整人同号翻转**后重新估计协方差得到的平方 Wald 统计量。使用其右尾置换分布检验整体双侧变化。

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

### 解释

置换检验支持联合向量在 ON/OFF 条件间发生变化。各路径的方向、幅度和校正证据见 Round 4 路径报告。

**与 WEiDA 的对应**

两项研究均观察到神经调控条件相关的脑状态转换重组。WEiDA 主要定位了特定路径，本研究则获得了多维整体转移组织变化的统计证据。

---

## 六、结论五｜M4 的维持、进入和退出表现出方向性重组

### 方法与公式

当前帧是 M4 时，可以问两个不同的问题。第一个是下一帧有多大概率仍是 M4，第二个是已经离开 M4 时有多大概率去了 M1。两者的分母不同。

$$
P_{44}=\frac{N_{44}}{N_{41}+N_{42}+N_{43}+N_{44}}
$$

**符号**　$`N_{4j}`$ 是当前帧为 M4、下一帧为状态 $`j`$ 的次数。$`P_{44}`$ 是下一帧仍为 M4 的概率，离开 M4 的概率为 $`1-P_{44}`$。

$$
P_{41}^{\mathrm{exit}}=\frac{N_{41}}{N_{41}+N_{42}+N_{43}}
$$

**符号**　上标 $\mathrm{exit}$ 表示已经离开 M4，$P_{41}^{\mathrm{exit}}$ 是这些离开事件中下一帧为 M1 的比例。

$
P_{i4}=\frac{N_{i4}}{\sum_{j=1}^{4}N_{ij}},
\quad i\in\{1,2,3\},
\qquad P_{\mathrm{leave},4}=1-P_{44}.
$

进入 M4 的三条路径各自以 M1、M2、M3 的全部有效来源邻对为分母；离开概率与 M4 自循环概率严格互补。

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

### 解释

M4 自循环下降与连续驻留缩短来自同一标签序列。自循环与总离开概率在数学上互补。退出后最常见的组均值去向从 OFF 的 M2 变为 ON 的 M1。完整行分母和退出条件分母各有一个 36 项路径家族，两家族均无 BH 或 Holm 通过项。进入和退出方向保留为候选线索。 [M4 动力学与配对效应](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/58bb1ad27964150cfa5765018967f4604804222f/BOLD_Microstate_Behavior_ON_OFF/round5/reports/Round5_M4_Mechanistic_Report.md)

---

## 七、结论六｜M4 占用率降低主要由连续驻留时间缩短构成

### 方法与公式

占用率是该状态帧数占全部有效帧的比例，出现率是该状态的连续段数除以总有效时间。把时间都换算成秒，就能区分某种状态是每次停留变短，还是出现次数变少。

$$
C_k=\frac{F_k}{F}=D_k O_k,
\qquad O_k=\frac{R_k}{F\,\mathrm{TR}}\quad(\text{段/秒})
$$

F`$ 分别为该态与全部有效帧数，# STN-DBS 帕金森病 BOLD 微状态动力学研究阶段性报告

本研究用静息态 fMRI 比较同一批帕金森病患者在脑深部刺激开启（ON）和关闭（OFF）时的脑活动。**ON 时，M2 和 M4 每次连续出现的时间平均缩短了 2.23 秒和 3.07 秒。** 患者的运动总分也平均下降了 20.68 分，但微状态变化幅度与个人运动改善幅度的关联均未通过预设的多重比较校正。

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

HC 指健康对照。本队列有 15 名 HC 提供影像参照，WEiDA 原论文报告了 16 名。项目中的 HC 评分零值是描述性约定，原始运动评估记录待核实。脑—行为关联使用患者的 ON/OFF 配对历史评分。 [临床访视审计](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/58bb1ad27964150cfa5765018967f4604804222f/BOLD_Microstate_Behavior_ON_OFF/round4/audit/Clinical_Timing_Audit_Report.md) · [WEiDA 原论文](https://doi.org/10.1038/s41531-026-01354-3)

### 1.2 微状态怎么计算

**方法流程：** 将 BOLD 信号转换为 78 个脑区的时间序列，计算 GFP 峰值，使用五折折外训练生成四张空间模板，逐帧解码并统一状态编号，最后提取时间动力学指标。

M1–M4 是四种 78 维**空间模式**；每次扫描对每帧分配一个状态标签，标签随时间的变化才是微状态序列。空间模板整体反号不影响极性不敏感的匹配结果。

#### 第一步　提取 78 个 ROI 的 BOLD 时间序列

对预处理后的 BOLD 影像按 AAL78 图谱提取各 ROI 的体素均值，之后沿用冻结流程中的 0.01–0.08 Hz 信号口径、去趋势和标准化。

$$
x_{t,r}=\frac{1}{|V_r|}\sum_{v\in V_r}b_{t,v},
\qquad X=(x_{t,r})\in\mathbb{R}^{T\times78}
$$

**符号：** $t$ 是帧号，$r\in\{1,\ldots,78\}$ 是脑区编号，$V_r$ 是该脑区的体素集合，$b_{t,v}$ 为体素信号，$x_{t,r}$ 为 ROI 均值，$T$ 为扫描时间点数。TR 为 2.1 秒。此式表示 ROI 提取，不意味着重新滤波已滤波的体素图像。

#### 第二步　计算 GFP 并选择峰值帧

对每个 ROI 在有效连续段内去趋势、在扫描内按时间标准化为 $y_{t,r}$，计算一帧的空间标准差，仅选取严格高于前后相邻有效帧的局部峰用于训练。

$$
\begin{aligned}
\bar y_t&=\frac{1}{78}\sum_{r=1}^{78}y_{t,r},\\
g_t&=\sqrt{\frac{1}{78}\sum_{r=1}^{78}(y_{t,r}-\bar y_t)^2},\\
t\in\mathcal T_{\mathrm{peak}}
&\iff g_t>g_{t-1}\ \text{且}\ g_t>g_{t+1}.
\end{aligned}
$$

**符号：** $\bar y_t$ 是该帧的 ROI 空间均值，$g_t$ 为全局场功率（GFP），$\mathcal T_{\mathrm{peak}}$ 为峰值时间点集合。前后两帧必须属于同一连续有效段。

#### 第三步　从峰值帧训练四张空间模板

对每个峰值脑图进行空间去均值与 L2 归一化，以空间相关系数平方和 GFP 峰权重衡量模板拟合，并将同一患者的 ON/OFF 放在同一留出折。

$$
\begin{aligned}
\widetilde{\boldsymbol y}_t
&=\frac{\boldsymbol y_t-\bar y_t\boldsymbol 1}
{\|\boldsymbol y_t-\bar y_t\boldsymbol 1\|_2},\\
c_{m,k}&=\operatorname{corr}
(\widetilde{\boldsymbol y}_m,\boldsymbol M_k),\\
Q&=\frac{\displaystyle\sum_{m=1}^{M}a_m\max_{1\le k\le4}c_{m,k}^{\,2}}
{\displaystyle\sum_{m=1}^{M}a_m}.
\end{aligned}
$$

**符号：** $\boldsymbol M_k\in\mathbb R^{78}$ 为第 $k$ 张空间模板，$m$ 为峰值帧编号，$M$ 为训练峰值总数，$c_{m,k}$ 为 Pearson 空间相关，$a_m$ 为训练权重。每位受试者的总训练权重为 1，同一患者的 ON/OFF 各占 0.5，再分配给峰值帧。$Q$ 是加权拟合分数，相关平方使模板整体正负号不改变得分。

#### 第四步　使用动态规划逐帧解码

对留出扫描的每个连续有效块，联合最小化逐帧模板拟合误差与状态切换惩罚，得到该块的最优标签序列。

$$
\begin{aligned}
\boldsymbol z_B^{\,*}
&=\underset{\boldsymbol z_B\in\{1,2,3,4\}^{|B|}}{\arg\min}L_B(\boldsymbol z_B),\\
L_B(\boldsymbol z_B)
&=\sum_{t\in B}w_t(1-c_{t,z_t}^{\,2})
+\lambda\!\!\sum_{\substack{t\in B\\t-1\in B}}
\mathbf1(z_t\ne z_{t-1}),\\
w_t&=\frac{g_t^2}
{\displaystyle\frac{1}{F}\sum_{u\in\mathcal T_{\mathrm{valid}}}g_u^2},
\qquad\lambda=0.04.
\end{aligned}
$$

**符号：** $B$ 是连续有效时间块，$z_t\in\{1,2,3,4\}$ 是候选状态标签，$c_{t,z_t}$ 为该帧与所选模板的空间相关，$w_t$ 为本扫描 GFP 平方归一化权重，$F$ 是有效帧数。指示函数 $\mathbf1(\cdot)$ 在相邻标签不同时为 1；不同有效块之间不累计切换次数。

#### 第五步　五折模板统一 M1–M4 编号

将各折的四张模板与第 0 折的参考模板做一一匹配，以绝对空间相关总和最大的映射统一状态编号。

$$
\begin{aligned}
h_{k,j}&=\operatorname{corr}
(\boldsymbol M_k^{(\mathrm{fold})},\boldsymbol M_j^{(0)}),\\
\pi^*&=\underset{\pi\in\mathfrak S_4}{\arg\max}
\sum_{k=1}^{4}|h_{k,\pi(k)}|,\\
s_t&=\pi^*(z_t).
\end{aligned}
$$

**符号：** $\mathfrak S_4$ 为四个状态的一一排列集合，$\pi^*(k)$ 为本折状态 $k$ 对应的参考编号，$s_t$ 为统一后的状态标签。本研究复用已冻结的匹配及质量门槛，不重新训练或重新匹配。

#### 第六步　从标签序列提取时间动力学

把每个状态的相邻有效帧合并为连续段，缺帧和状态改变均构成分段边界，据此计算平均持续时间、占用率、出现率与转移概率。

$$
\begin{aligned}
D_k&=\frac{F_k\,\mathrm{TR}}{R_k}
&&\text{(平均持续时间，秒)},\\
C_k&=\frac{F_k}{F}
&&\text{(占用率)},\\
O_k&=\frac{R_k}{F\,\mathrm{TR}}
&&\text{(出现率，段/秒)},\\
C_k&=D_k\,O_k
&&\text{(同一窗口下的恒等式)},\\
P_{ij}&=\frac{N_{ij}}{\sum_{j'=1}^{4}N_{ij'}}
&&\text{(包含自循环的转移概率)}.
\end{aligned}
$$

**符号：** $F_k$ 为状态 $k$ 的有效帧数，$R_k$ 为其连续段数，$F=\sum_k F_k$ 为全部有效帧数，$N_{ij}$ 是同一连续有效块内从状态 $i$ 到状态 $j$ 的相邻标签对数。无可计算分母时对应指标记为未定义。若出现率显示为“段/分钟”，需使用 $60O_k$。

### 1.3 计算口径与表格读法

**差值怎么看。** 同一患者的影像差值按 ON 减 OFF 计算，负数表示 ON 时该指标较小；运动改善按 OFF 减 ON 计算，正数表示评分下降。原始 $P$ 为单项检验结果，$q$ 为同一预设检验家族中的 BH-FDR 校正值。BH4、BH20、BH36、BH80 的检验家族不同，不应混用。

$
q_{(i)}=\min\left\{1,\ \min_{j\ge i}\frac{m}{j}p_{(j)}\right\},
\qquad p_{(1)}\le\cdots\le p_{(m)}.
$

**符号：** $m$ 为预先规定的检验总数，$i$ 为升序排列位置。报告 $q<0.05$ 时，表示该项通过对应家族的 BH-FDR 校正。

**复核 A3 时用到的细节。** 每次扫描保留原有的 210 帧时间轴，仅分析有效帧。 [输入与滤波核查](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/2d66fb12b5883aa3a81f30c5cf9bd749d6ffaaad/V3_BOLD_Microstate_Method_Optimization/reports/input_and_filter_audit.md) · [冻结 A3 方法](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/2d66fb12b5883aa3a81f30c5cf9bd749d6ffaaad/V4_Microstate_Statistical_Significance/reports/Statistical_Methods.md) · [标签核验](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/58bb1ad27964150cfa5765018967f4604804222f/BOLD_Microstate_Behavior_ON_OFF/round4/transition/results/Transition_Run_Manifest.json)

- F1 和 N0 用于处理信号。每个连续有效段先去线性趋势和均值，各脑区再在扫描内做时间标准化。比较脑图形状时，每帧减去 78 区的平均值，再缩放到单位长度。
- G1 用于学习模板。每位受试者的总训练权重为 1，患者的 ON 和 OFF 各占 0.5，每次扫描再把自身权重均分给峰值帧。
- S1 用动态规划逐段求出第四步的最小代价序列，缺帧两侧分别标记。

---

## 二、结论一｜帕金森患者 OFF 状态下 M4 持续时间显著延长

### 方法与公式

先算每个人每种状态的平均持续时间，再比较 25 名 OFF 患者与 15 名健康对照。表中报告组均值之差，分布符合预定条件时用 Welch t 检验，其余情况用 Mann–Whitney U 检验。

$$
\Delta\bar D_k^{\,\mathrm{OFF-HC}}
=\bar D_{k,\mathrm{OFF}}-\bar D_{k,\mathrm{HC}}
$$

**符号**　# STN-DBS 帕金森病 BOLD 微状态动力学研究阶段性报告

本研究用静息态 fMRI 比较同一批帕金森病患者在脑深部刺激开启（ON）和关闭（OFF）时的脑活动。**ON 时，M2 和 M4 每次连续出现的时间平均缩短了 2.23 秒和 3.07 秒。** 患者的运动总分也平均下降了 20.68 分，但微状态变化幅度与个人运动改善幅度的关联均未通过预设的多重比较校正。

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

HC 指健康对照。本队列有 15 名 HC 提供影像参照，WEiDA 原论文报告了 16 名。项目中的 HC 评分零值是描述性约定，原始运动评估记录待核实。脑—行为关联使用患者的 ON/OFF 配对历史评分。 [临床访视审计](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/58bb1ad27964150cfa5765018967f4604804222f/BOLD_Microstate_Behavior_ON_OFF/round4/audit/Clinical_Timing_Audit_Report.md) · [WEiDA 原论文](https://doi.org/10.1038/s41531-026-01354-3)

### 1.2 微状态怎么计算

**方法流程：** 将 BOLD 信号转换为 78 个脑区的时间序列，计算 GFP 峰值，使用五折折外训练生成四张空间模板，逐帧解码并统一状态编号，最后提取时间动力学指标。

M1–M4 是四种 78 维**空间模式**；每次扫描对每帧分配一个状态标签，标签随时间的变化才是微状态序列。空间模板整体反号不影响极性不敏感的匹配结果。

#### 第一步　提取 78 个 ROI 的 BOLD 时间序列

对预处理后的 BOLD 影像按 AAL78 图谱提取各 ROI 的体素均值，之后沿用冻结流程中的 0.01–0.08 Hz 信号口径、去趋势和标准化。

$$
x_{t,r}=\frac{1}{|V_r|}\sum_{v\in V_r}b_{t,v},
\qquad X=(x_{t,r})\in\mathbb{R}^{T\times78}
$$

**符号：** $t$ 是帧号，$r\in\{1,\ldots,78\}$ 是脑区编号，$V_r$ 是该脑区的体素集合，$b_{t,v}$ 为体素信号，$x_{t,r}$ 为 ROI 均值，$T$ 为扫描时间点数。TR 为 2.1 秒。此式表示 ROI 提取，不意味着重新滤波已滤波的体素图像。

#### 第二步　计算 GFP 并选择峰值帧

对每个 ROI 在有效连续段内去趋势、在扫描内按时间标准化为 $y_{t,r}$，计算一帧的空间标准差，仅选取严格高于前后相邻有效帧的局部峰用于训练。

$$
\begin{aligned}
\bar y_t&=\frac{1}{78}\sum_{r=1}^{78}y_{t,r},\\
g_t&=\sqrt{\frac{1}{78}\sum_{r=1}^{78}(y_{t,r}-\bar y_t)^2},\\
t\in\mathcal T_{\mathrm{peak}}
&\iff g_t>g_{t-1}\ \text{且}\ g_t>g_{t+1}.
\end{aligned}
$$

**符号：** $\bar y_t$ 是该帧的 ROI 空间均值，$g_t$ 为全局场功率（GFP），$\mathcal T_{\mathrm{peak}}$ 为峰值时间点集合。前后两帧必须属于同一连续有效段。

#### 第三步　从峰值帧训练四张空间模板

对每个峰值脑图进行空间去均值与 L2 归一化，以空间相关系数平方和 GFP 峰权重衡量模板拟合，并将同一患者的 ON/OFF 放在同一留出折。

$$
\begin{aligned}
\widetilde{\boldsymbol y}_t
&=\frac{\boldsymbol y_t-\bar y_t\boldsymbol 1}
{\|\boldsymbol y_t-\bar y_t\boldsymbol 1\|_2},\\
c_{m,k}&=\operatorname{corr}
(\widetilde{\boldsymbol y}_m,\boldsymbol M_k),\\
Q&=\frac{\displaystyle\sum_{m=1}^{M}a_m\max_{1\le k\le4}c_{m,k}^{\,2}}
{\displaystyle\sum_{m=1}^{M}a_m}.
\end{aligned}
$$

**符号：** $\boldsymbol M_k\in\mathbb R^{78}$ 为第 $k$ 张空间模板，$m$ 为峰值帧编号，$M$ 为训练峰值总数，$c_{m,k}$ 为 Pearson 空间相关，$a_m$ 为训练权重。每位受试者的总训练权重为 1，同一患者的 ON/OFF 各占 0.5，再分配给峰值帧。$Q$ 是加权拟合分数，相关平方使模板整体正负号不改变得分。

#### 第四步　使用动态规划逐帧解码

对留出扫描的每个连续有效块，联合最小化逐帧模板拟合误差与状态切换惩罚，得到该块的最优标签序列。

$$
\begin{aligned}
\boldsymbol z_B^{\,*}
&=\underset{\boldsymbol z_B\in\{1,2,3,4\}^{|B|}}{\arg\min}L_B(\boldsymbol z_B),\\
L_B(\boldsymbol z_B)
&=\sum_{t\in B}w_t(1-c_{t,z_t}^{\,2})
+\lambda\!\!\sum_{\substack{t\in B\\t-1\in B}}
\mathbf1(z_t\ne z_{t-1}),\\
w_t&=\frac{g_t^2}
{\displaystyle\frac{1}{F}\sum_{u\in\mathcal T_{\mathrm{valid}}}g_u^2},
\qquad\lambda=0.04.
\end{aligned}
$$

**符号：** $B$ 是连续有效时间块，$z_t\in\{1,2,3,4\}$ 是候选状态标签，$c_{t,z_t}$ 为该帧与所选模板的空间相关，$w_t$ 为本扫描 GFP 平方归一化权重，$F$ 是有效帧数。指示函数 $\mathbf1(\cdot)$ 在相邻标签不同时为 1；不同有效块之间不累计切换次数。

#### 第五步　五折模板统一 M1–M4 编号

将各折的四张模板与第 0 折的参考模板做一一匹配，以绝对空间相关总和最大的映射统一状态编号。

$$
\begin{aligned}
h_{k,j}&=\operatorname{corr}
(\boldsymbol M_k^{(\mathrm{fold})},\boldsymbol M_j^{(0)}),\\
\pi^*&=\underset{\pi\in\mathfrak S_4}{\arg\max}
\sum_{k=1}^{4}|h_{k,\pi(k)}|,\\
s_t&=\pi^*(z_t).
\end{aligned}
$$

**符号：** $\mathfrak S_4$ 为四个状态的一一排列集合，$\pi^*(k)$ 为本折状态 $k$ 对应的参考编号，$s_t$ 为统一后的状态标签。本研究复用已冻结的匹配及质量门槛，不重新训练或重新匹配。

#### 第六步　从标签序列提取时间动力学

把每个状态的相邻有效帧合并为连续段，缺帧和状态改变均构成分段边界，据此计算平均持续时间、占用率、出现率与转移概率。

$$
\begin{aligned}
D_k&=\frac{F_k\,\mathrm{TR}}{R_k}
&&\text{(平均持续时间，秒)},\\
C_k&=\frac{F_k}{F}
&&\text{(占用率)},\\
O_k&=\frac{R_k}{F\,\mathrm{TR}}
&&\text{(出现率，段/秒)},\\
C_k&=D_k\,O_k
&&\text{(同一窗口下的恒等式)},\\
P_{ij}&=\frac{N_{ij}}{\sum_{j'=1}^{4}N_{ij'}}
&&\text{(包含自循环的转移概率)}.
\end{aligned}
$$

**符号：** $F_k$ 为状态 $k$ 的有效帧数，$R_k$ 为其连续段数，$F=\sum_k F_k$ 为全部有效帧数，$N_{ij}$ 是同一连续有效块内从状态 $i$ 到状态 $j$ 的相邻标签对数。无可计算分母时对应指标记为未定义。若出现率显示为“段/分钟”，需使用 $60O_k$。

### 1.3 计算口径与表格读法

**差值怎么看。** 同一患者的影像差值按 ON 减 OFF 计算，负数表示 ON 时该指标较小；运动改善按 OFF 减 ON 计算，正数表示评分下降。原始 $P$ 为单项检验结果，$q$ 为同一预设检验家族中的 BH-FDR 校正值。BH4、BH20、BH36、BH80 的检验家族不同，不应混用。

$
q_{(i)}=\min\left\{1,\ \min_{j\ge i}\frac{m}{j}p_{(j)}\right\},
\qquad p_{(1)}\le\cdots\le p_{(m)}.
$

**符号：** $m$ 为预先规定的检验总数，$i$ 为升序排列位置。报告 $q<0.05$ 时，表示该项通过对应家族的 BH-FDR 校正。

**复核 A3 时用到的细节。** 每次扫描保留原有的 210 帧时间轴，仅分析有效帧。 [输入与滤波核查](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/2d66fb12b5883aa3a81f30c5cf9bd749d6ffaaad/V3_BOLD_Microstate_Method_Optimization/reports/input_and_filter_audit.md) · [冻结 A3 方法](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/2d66fb12b5883aa3a81f30c5cf9bd749d6ffaaad/V4_Microstate_Statistical_Significance/reports/Statistical_Methods.md) · [标签核验](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/58bb1ad27964150cfa5765018967f4604804222f/BOLD_Microstate_Behavior_ON_OFF/round4/transition/results/Transition_Run_Manifest.json)

- F1 和 N0 用于处理信号。每个连续有效段先去线性趋势和均值，各脑区再在扫描内做时间标准化。比较脑图形状时，每帧减去 78 区的平均值，再缩放到单位长度。
- G1 用于学习模板。每位受试者的总训练权重为 1，患者的 ON 和 OFF 各占 0.5，每次扫描再把自身权重均分给峰值帧。
- S1 用动态规划逐段求出第四步的最小代价序列，缺帧两侧分别标记。

---

## 二、结论一｜帕金森患者 OFF 状态下 M4 持续时间显著延长

### 方法与公式

先算每个人每种状态的平均持续时间，再比较 25 名 OFF 患者与 15 名健康对照。表中报告组均值之差，分布符合预定条件时用 Welch t 检验，其余情况用 Mann–Whitney U 检验。

$$
\Delta\bar D_k^{\,\mathrm{OFF-HC}}
=\bar D_{k,\mathrm{OFF}}-\bar D_{k,\mathrm{HC}}
$$

k`$ 是状态编号，两项 # STN-DBS 帕金森病 BOLD 微状态动力学研究阶段性报告

本研究用静息态 fMRI 比较同一批帕金森病患者在脑深部刺激开启（ON）和关闭（OFF）时的脑活动。**ON 时，M2 和 M4 每次连续出现的时间平均缩短了 2.23 秒和 3.07 秒。** 患者的运动总分也平均下降了 20.68 分，但微状态变化幅度与个人运动改善幅度的关联均未通过预设的多重比较校正。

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

HC 指健康对照。本队列有 15 名 HC 提供影像参照，WEiDA 原论文报告了 16 名。项目中的 HC 评分零值是描述性约定，原始运动评估记录待核实。脑—行为关联使用患者的 ON/OFF 配对历史评分。 [临床访视审计](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/58bb1ad27964150cfa5765018967f4604804222f/BOLD_Microstate_Behavior_ON_OFF/round4/audit/Clinical_Timing_Audit_Report.md) · [WEiDA 原论文](https://doi.org/10.1038/s41531-026-01354-3)

### 1.2 微状态怎么计算

**方法流程：** 将 BOLD 信号转换为 78 个脑区的时间序列，计算 GFP 峰值，使用五折折外训练生成四张空间模板，逐帧解码并统一状态编号，最后提取时间动力学指标。

M1–M4 是四种 78 维**空间模式**；每次扫描对每帧分配一个状态标签，标签随时间的变化才是微状态序列。空间模板整体反号不影响极性不敏感的匹配结果。

#### 第一步　提取 78 个 ROI 的 BOLD 时间序列

对预处理后的 BOLD 影像按 AAL78 图谱提取各 ROI 的体素均值，之后沿用冻结流程中的 0.01–0.08 Hz 信号口径、去趋势和标准化。

$$
x_{t,r}=\frac{1}{|V_r|}\sum_{v\in V_r}b_{t,v},
\qquad X=(x_{t,r})\in\mathbb{R}^{T\times78}
$$

**符号：** $t$ 是帧号，$r\in\{1,\ldots,78\}$ 是脑区编号，$V_r$ 是该脑区的体素集合，$b_{t,v}$ 为体素信号，$x_{t,r}$ 为 ROI 均值，$T$ 为扫描时间点数。TR 为 2.1 秒。此式表示 ROI 提取，不意味着重新滤波已滤波的体素图像。

#### 第二步　计算 GFP 并选择峰值帧

对每个 ROI 在有效连续段内去趋势、在扫描内按时间标准化为 $y_{t,r}$，计算一帧的空间标准差，仅选取严格高于前后相邻有效帧的局部峰用于训练。

$$
\begin{aligned}
\bar y_t&=\frac{1}{78}\sum_{r=1}^{78}y_{t,r},\\
g_t&=\sqrt{\frac{1}{78}\sum_{r=1}^{78}(y_{t,r}-\bar y_t)^2},\\
t\in\mathcal T_{\mathrm{peak}}
&\iff g_t>g_{t-1}\ \text{且}\ g_t>g_{t+1}.
\end{aligned}
$$

**符号：** $\bar y_t$ 是该帧的 ROI 空间均值，$g_t$ 为全局场功率（GFP），$\mathcal T_{\mathrm{peak}}$ 为峰值时间点集合。前后两帧必须属于同一连续有效段。

#### 第三步　从峰值帧训练四张空间模板

对每个峰值脑图进行空间去均值与 L2 归一化，以空间相关系数平方和 GFP 峰权重衡量模板拟合，并将同一患者的 ON/OFF 放在同一留出折。

$$
\begin{aligned}
\widetilde{\boldsymbol y}_t
&=\frac{\boldsymbol y_t-\bar y_t\boldsymbol 1}
{\|\boldsymbol y_t-\bar y_t\boldsymbol 1\|_2},\\
c_{m,k}&=\operatorname{corr}
(\widetilde{\boldsymbol y}_m,\boldsymbol M_k),\\
Q&=\frac{\displaystyle\sum_{m=1}^{M}a_m\max_{1\le k\le4}c_{m,k}^{\,2}}
{\displaystyle\sum_{m=1}^{M}a_m}.
\end{aligned}
$$

**符号：** $\boldsymbol M_k\in\mathbb R^{78}$ 为第 $k$ 张空间模板，$m$ 为峰值帧编号，$M$ 为训练峰值总数，$c_{m,k}$ 为 Pearson 空间相关，$a_m$ 为训练权重。每位受试者的总训练权重为 1，同一患者的 ON/OFF 各占 0.5，再分配给峰值帧。$Q$ 是加权拟合分数，相关平方使模板整体正负号不改变得分。

#### 第四步　使用动态规划逐帧解码

对留出扫描的每个连续有效块，联合最小化逐帧模板拟合误差与状态切换惩罚，得到该块的最优标签序列。

$$
\begin{aligned}
\boldsymbol z_B^{\,*}
&=\underset{\boldsymbol z_B\in\{1,2,3,4\}^{|B|}}{\arg\min}L_B(\boldsymbol z_B),\\
L_B(\boldsymbol z_B)
&=\sum_{t\in B}w_t(1-c_{t,z_t}^{\,2})
+\lambda\!\!\sum_{\substack{t\in B\\t-1\in B}}
\mathbf1(z_t\ne z_{t-1}),\\
w_t&=\frac{g_t^2}
{\displaystyle\frac{1}{F}\sum_{u\in\mathcal T_{\mathrm{valid}}}g_u^2},
\qquad\lambda=0.04.
\end{aligned}
$$

**符号：** $B$ 是连续有效时间块，$z_t\in\{1,2,3,4\}$ 是候选状态标签，$c_{t,z_t}$ 为该帧与所选模板的空间相关，$w_t$ 为本扫描 GFP 平方归一化权重，$F$ 是有效帧数。指示函数 $\mathbf1(\cdot)$ 在相邻标签不同时为 1；不同有效块之间不累计切换次数。

#### 第五步　五折模板统一 M1–M4 编号

将各折的四张模板与第 0 折的参考模板做一一匹配，以绝对空间相关总和最大的映射统一状态编号。

$$
\begin{aligned}
h_{k,j}&=\operatorname{corr}
(\boldsymbol M_k^{(\mathrm{fold})},\boldsymbol M_j^{(0)}),\\
\pi^*&=\underset{\pi\in\mathfrak S_4}{\arg\max}
\sum_{k=1}^{4}|h_{k,\pi(k)}|,\\
s_t&=\pi^*(z_t).
\end{aligned}
$$

**符号：** $\mathfrak S_4$ 为四个状态的一一排列集合，$\pi^*(k)$ 为本折状态 $k$ 对应的参考编号，$s_t$ 为统一后的状态标签。本研究复用已冻结的匹配及质量门槛，不重新训练或重新匹配。

#### 第六步　从标签序列提取时间动力学

把每个状态的相邻有效帧合并为连续段，缺帧和状态改变均构成分段边界，据此计算平均持续时间、占用率、出现率与转移概率。

$$
\begin{aligned}
D_k&=\frac{F_k\,\mathrm{TR}}{R_k}
&&\text{(平均持续时间，秒)},\\
C_k&=\frac{F_k}{F}
&&\text{(占用率)},\\
O_k&=\frac{R_k}{F\,\mathrm{TR}}
&&\text{(出现率，段/秒)},\\
C_k&=D_k\,O_k
&&\text{(同一窗口下的恒等式)},\\
P_{ij}&=\frac{N_{ij}}{\sum_{j'=1}^{4}N_{ij'}}
&&\text{(包含自循环的转移概率)}.
\end{aligned}
$$

**符号：** $F_k$ 为状态 $k$ 的有效帧数，$R_k$ 为其连续段数，$F=\sum_k F_k$ 为全部有效帧数，$N_{ij}$ 是同一连续有效块内从状态 $i$ 到状态 $j$ 的相邻标签对数。无可计算分母时对应指标记为未定义。若出现率显示为“段/分钟”，需使用 $60O_k$。

### 1.3 计算口径与表格读法

**差值怎么看。** 同一患者的影像差值按 ON 减 OFF 计算，负数表示 ON 时该指标较小；运动改善按 OFF 减 ON 计算，正数表示评分下降。原始 $P$ 为单项检验结果，$q$ 为同一预设检验家族中的 BH-FDR 校正值。BH4、BH20、BH36、BH80 的检验家族不同，不应混用。

$
q_{(i)}=\min\left\{1,\ \min_{j\ge i}\frac{m}{j}p_{(j)}\right\},
\qquad p_{(1)}\le\cdots\le p_{(m)}.
$

**符号：** $m$ 为预先规定的检验总数，$i$ 为升序排列位置。报告 $q<0.05$ 时，表示该项通过对应家族的 BH-FDR 校正。

**复核 A3 时用到的细节。** 每次扫描保留原有的 210 帧时间轴，仅分析有效帧。 [输入与滤波核查](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/2d66fb12b5883aa3a81f30c5cf9bd749d6ffaaad/V3_BOLD_Microstate_Method_Optimization/reports/input_and_filter_audit.md) · [冻结 A3 方法](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/2d66fb12b5883aa3a81f30c5cf9bd749d6ffaaad/V4_Microstate_Statistical_Significance/reports/Statistical_Methods.md) · [标签核验](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/58bb1ad27964150cfa5765018967f4604804222f/BOLD_Microstate_Behavior_ON_OFF/round4/transition/results/Transition_Run_Manifest.json)

- F1 和 N0 用于处理信号。每个连续有效段先去线性趋势和均值，各脑区再在扫描内做时间标准化。比较脑图形状时，每帧减去 78 区的平均值，再缩放到单位长度。
- G1 用于学习模板。每位受试者的总训练权重为 1，患者的 ON 和 OFF 各占 0.5，每次扫描再把自身权重均分给峰值帧。
- S1 用动态规划逐段求出第四步的最小代价序列，缺帧两侧分别标记。

---

## 二、结论一｜帕金森患者 OFF 状态下 M4 持续时间显著延长

### 方法与公式

先算每个人每种状态的平均持续时间，再比较 25 名 OFF 患者与 15 名健康对照。表中报告组均值之差，分布符合预定条件时用 Welch t 检验，其余情况用 Mann–Whitney U 检验。

$$
\Delta\bar D_k^{\,\mathrm{OFF-HC}}
=\bar D_{k,\mathrm{OFF}}-\bar D_{k,\mathrm{HC}}
$$

\bar D`$ 分别是 OFF 患者与 HC 的组内平均持续时间；差值单位为秒，正值表示 OFF 组持续时间更长。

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

### 解释

M4 在患者 OFF 条件下表现出更长的连续驻留，说明该空间状态的时间组织与健康对照不同。

这属于疾病相关的微状态时间特征，不代表 M4 必然是帕金森病特异性状态，也不能直接将其解释为运动抑制或某个功能网络的异常激活。

**与 WEiDA 的对应**

两种分析均发现了 OFF 患者与 HC 之间的脑状态动态异常，但 WEiDA 主要报告特定状态占比的异常，本研究的主要阳性指标是 M4 持续时间。

---

## 三、结论二｜ON 条件下 M2、M4 持续时间显著缩短

### 方法与公式

分别计算每名患者四种状态的 ON/OFF 持续时间差，再根据各态配对差值的分布使用双侧配对 t 检验或 Wilcoxon 符号秩检验，对四态一起做 BH 校正。

$$
\begin{aligned}
\Delta D_{p,k}&=D_{p,k}^{\mathrm{ON}}-D_{p,k}^{\mathrm{OFF}},\\
\overline{\Delta D}_k&=\frac{1}{n}\sum_{p=1}^{n}\Delta D_{p,k},
\qquad n=25.
\end{aligned}
$$

**符号**　$`p`$ 表示患者，$`k`$ 表示状态，两项 $`D`$ 是同一患者在 ON 和 OFF 时该状态的平均持续时间。$`\Delta D_{pk}`$ 是配对变化，负值表示 ON 时缩短。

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

### 解释

ON 条件与 M2、M4 的连续驻留特征变化有关。它说明特定 BOLD 空间模式的连续停留时间发生改变，脑功能改善与灵活性需要相应的测量证据。

**与 WEiDA 的对应**

两种方法均观察到 ON/OFF 条件下的脑状态时间动力学变化。但 WEiDA 未报告持续时间的显著正常化，因此本研究的 M2、M4 结果属于互补发现，而不是对该项指标的直接复现。

---

## 四、结论三｜ON 条件下 M4 持续时间向 HC 参照靠近

### 方法与公式

15 名健康对照的 M4 平均持续时间为 7.67 秒。对每名患者，分别算 ON 和 OFF 的 M4 持续时间与此均值相差多少秒，两个距离都取绝对值。

$$
\begin{aligned}
d_p^{\mathrm{OFF}}&=\left|D_{p,4}^{\mathrm{OFF}}-\bar D_{4,\mathrm{HC}}\right|,\\
d_p^{\mathrm{ON}}&=\left|D_{p,4}^{\mathrm{ON}}-\bar D_{4,\mathrm{HC}}\right|,\\
\Delta d_p&=d_p^{\mathrm{OFF}}-d_p^{\mathrm{ON}}.
\end{aligned}
$$

**符号**　$`D_{p4}`$ 是患者 $`p`$ 的 M4 平均持续时间，上标表示刺激条件，$`\bar{D}_{4,\mathrm{HC}}`$ 是健康对照的 M4 均值。每对竖线取距离的绝对值，$`\Delta d_p`$ 为正表示 ON 时更接近健康参照。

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

### 解释

M4 的疾病相关持续时间差异在 ON 条件下有所减小。

该方向与 WEiDA 部分动态指标向健康参照靠近的现象相似。此处估计量是单个持续时间指标与 HC 均值的绝对距离，统计等效性尚未判定。 [Round 2 健康参照报告](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/58bb1ad27964150cfa5765018967f4604804222f/BOLD_Microstate_Behavior_ON_OFF/round2/reports/ON_OFF_Round2_Report.md)

---

## 五、结论四｜ON/OFF 条件下整体微状态转换组织显著改变

### 方法与公式

在同一连续有效时间段内，对每一帧都记录紧接着的下一帧去了哪个状态，段末无下一帧时停止计数。四种起点各有四种去向，形成一张 4 行 4 列的表。以 M4 到 M1 为例，下一帧仍是 M4 的情况也计入分母。

$$
P_{ij}=\frac{N_{ij}}{\sum_{k=1}^{4}N_{ik}}
$$

**符号**　$`i`$ 是当前状态，$`j`$ 是下一帧的状态，$`N_{ij}`$ 数同一有效段内这样的相邻帧对。分母让 $`k`$ 遍历四个可能去向，包含仍停在 $`i`$ 的次数。$`P_{ij}`$ 是从 $`i`$ 出发下一帧到 $`j`$ 的概率。

对每名患者计算 12 条非对角路径的 ON−OFF 概率差，对**整条 12 维向量**做配对符号翻转，并在每次置换后重新计算固定迹收缩的 Wald 统计量。

$
\begin{aligned}
\boldsymbol\delta_p
&=\left(P_{p,ij}^{\mathrm{ON}}-P_{p,ij}^{\mathrm{OFF}}\right)_{i\ne j}
\in\mathbb R^{12},\\
\bar{\boldsymbol\delta}
&=\frac{1}{n}\sum_{p=1}^{n}\boldsymbol\delta_p,\\
\widehat\Sigma_{\alpha}
&=(1-\alpha)\widehat\Sigma+
\alpha\frac{\operatorname{tr}(\widehat\Sigma)}{12}I_{12},
\qquad\alpha=0.10,\\
W_{\mathrm{obs}}
&=n\,\bar{\boldsymbol\delta}^{\,\mathsf T}
\widehat\Sigma_{\alpha}^{-1}\bar{\boldsymbol\delta},
\qquad n=25,\\
p_{\mathrm{perm}}
&=\frac{1+\sum_{b=1}^{B}\mathbf1(W_b\ge W_{\mathrm{obs}})}{B+1},
\qquad B=10\,000.
\end{aligned}
$

**符号：** $\widehat\Sigma$ 为配对差向量的样本协方差矩阵，$I_{12}$ 为单位矩阵，$W_b$ 是第 $b$ 次**整人同号翻转**后重新估计协方差得到的平方 Wald 统计量。使用其右尾置换分布检验整体双侧变化。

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

### 解释

置换检验支持联合向量在 ON/OFF 条件间发生变化。各路径的方向、幅度和校正证据见 Round 4 路径报告。

**与 WEiDA 的对应**

两项研究均观察到神经调控条件相关的脑状态转换重组。WEiDA 主要定位了特定路径，本研究则获得了多维整体转移组织变化的统计证据。

---

## 六、结论五｜M4 的维持、进入和退出表现出方向性重组

### 方法与公式

当前帧是 M4 时，可以问两个不同的问题。第一个是下一帧有多大概率仍是 M4，第二个是已经离开 M4 时有多大概率去了 M1。两者的分母不同。

$$
P_{44}=\frac{N_{44}}{N_{41}+N_{42}+N_{43}+N_{44}}
$$

**符号**　$`N_{4j}`$ 是当前帧为 M4、下一帧为状态 $`j`$ 的次数。$`P_{44}`$ 是下一帧仍为 M4 的概率，离开 M4 的概率为 $`1-P_{44}`$。

$$
P_{41}^{\mathrm{exit}}=\frac{N_{41}}{N_{41}+N_{42}+N_{43}}
$$

**符号**　上标 $\mathrm{exit}$ 表示已经离开 M4，$P_{41}^{\mathrm{exit}}$ 是这些离开事件中下一帧为 M1 的比例。

$
P_{i4}=\frac{N_{i4}}{\sum_{j=1}^{4}N_{ij}},
\quad i\in\{1,2,3\},
\qquad P_{\mathrm{leave},4}=1-P_{44}.
$

进入 M4 的三条路径各自以 M1、M2、M3 的全部有效来源邻对为分母；离开概率与 M4 自循环概率严格互补。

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

### 解释

M4 自循环下降与连续驻留缩短来自同一标签序列。自循环与总离开概率在数学上互补。退出后最常见的组均值去向从 OFF 的 M2 变为 ON 的 M1。完整行分母和退出条件分母各有一个 36 项路径家族，两家族均无 BH 或 Holm 通过项。进入和退出方向保留为候选线索。 [M4 动力学与配对效应](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/58bb1ad27964150cfa5765018967f4604804222f/BOLD_Microstate_Behavior_ON_OFF/round5/reports/Round5_M4_Mechanistic_Report.md)

---

## 七、结论六｜M4 占用率降低主要由连续驻留时间缩短构成

### 方法与公式

占用率是该状态帧数占全部有效帧的比例，出现率是该状态的连续段数除以总有效时间。把时间都换算成秒，就能区分某种状态是每次停留变短，还是出现次数变少。

$$
C_k=\frac{F_k}{F}=D_k O_k,
\qquad O_k=\frac{R_k}{F\,\mathrm{TR}}\quad(\text{段/秒})
$$

R_k`$ 是连续段数；# STN-DBS 帕金森病 BOLD 微状态动力学研究阶段性报告

本研究用静息态 fMRI 比较同一批帕金森病患者在脑深部刺激开启（ON）和关闭（OFF）时的脑活动。**ON 时，M2 和 M4 每次连续出现的时间平均缩短了 2.23 秒和 3.07 秒。** 患者的运动总分也平均下降了 20.68 分，但微状态变化幅度与个人运动改善幅度的关联均未通过预设的多重比较校正。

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

HC 指健康对照。本队列有 15 名 HC 提供影像参照，WEiDA 原论文报告了 16 名。项目中的 HC 评分零值是描述性约定，原始运动评估记录待核实。脑—行为关联使用患者的 ON/OFF 配对历史评分。 [临床访视审计](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/58bb1ad27964150cfa5765018967f4604804222f/BOLD_Microstate_Behavior_ON_OFF/round4/audit/Clinical_Timing_Audit_Report.md) · [WEiDA 原论文](https://doi.org/10.1038/s41531-026-01354-3)

### 1.2 微状态怎么计算

**方法流程：** 将 BOLD 信号转换为 78 个脑区的时间序列，计算 GFP 峰值，使用五折折外训练生成四张空间模板，逐帧解码并统一状态编号，最后提取时间动力学指标。

M1–M4 是四种 78 维**空间模式**；每次扫描对每帧分配一个状态标签，标签随时间的变化才是微状态序列。空间模板整体反号不影响极性不敏感的匹配结果。

#### 第一步　提取 78 个 ROI 的 BOLD 时间序列

对预处理后的 BOLD 影像按 AAL78 图谱提取各 ROI 的体素均值，之后沿用冻结流程中的 0.01–0.08 Hz 信号口径、去趋势和标准化。

$$
x_{t,r}=\frac{1}{|V_r|}\sum_{v\in V_r}b_{t,v},
\qquad X=(x_{t,r})\in\mathbb{R}^{T\times78}
$$

**符号：** $t$ 是帧号，$r\in\{1,\ldots,78\}$ 是脑区编号，$V_r$ 是该脑区的体素集合，$b_{t,v}$ 为体素信号，$x_{t,r}$ 为 ROI 均值，$T$ 为扫描时间点数。TR 为 2.1 秒。此式表示 ROI 提取，不意味着重新滤波已滤波的体素图像。

#### 第二步　计算 GFP 并选择峰值帧

对每个 ROI 在有效连续段内去趋势、在扫描内按时间标准化为 $y_{t,r}$，计算一帧的空间标准差，仅选取严格高于前后相邻有效帧的局部峰用于训练。

$$
\begin{aligned}
\bar y_t&=\frac{1}{78}\sum_{r=1}^{78}y_{t,r},\\
g_t&=\sqrt{\frac{1}{78}\sum_{r=1}^{78}(y_{t,r}-\bar y_t)^2},\\
t\in\mathcal T_{\mathrm{peak}}
&\iff g_t>g_{t-1}\ \text{且}\ g_t>g_{t+1}.
\end{aligned}
$$

**符号：** $\bar y_t$ 是该帧的 ROI 空间均值，$g_t$ 为全局场功率（GFP），$\mathcal T_{\mathrm{peak}}$ 为峰值时间点集合。前后两帧必须属于同一连续有效段。

#### 第三步　从峰值帧训练四张空间模板

对每个峰值脑图进行空间去均值与 L2 归一化，以空间相关系数平方和 GFP 峰权重衡量模板拟合，并将同一患者的 ON/OFF 放在同一留出折。

$$
\begin{aligned}
\widetilde{\boldsymbol y}_t
&=\frac{\boldsymbol y_t-\bar y_t\boldsymbol 1}
{\|\boldsymbol y_t-\bar y_t\boldsymbol 1\|_2},\\
c_{m,k}&=\operatorname{corr}
(\widetilde{\boldsymbol y}_m,\boldsymbol M_k),\\
Q&=\frac{\displaystyle\sum_{m=1}^{M}a_m\max_{1\le k\le4}c_{m,k}^{\,2}}
{\displaystyle\sum_{m=1}^{M}a_m}.
\end{aligned}
$$

**符号：** $\boldsymbol M_k\in\mathbb R^{78}$ 为第 $k$ 张空间模板，$m$ 为峰值帧编号，$M$ 为训练峰值总数，$c_{m,k}$ 为 Pearson 空间相关，$a_m$ 为训练权重。每位受试者的总训练权重为 1，同一患者的 ON/OFF 各占 0.5，再分配给峰值帧。$Q$ 是加权拟合分数，相关平方使模板整体正负号不改变得分。

#### 第四步　使用动态规划逐帧解码

对留出扫描的每个连续有效块，联合最小化逐帧模板拟合误差与状态切换惩罚，得到该块的最优标签序列。

$$
\begin{aligned}
\boldsymbol z_B^{\,*}
&=\underset{\boldsymbol z_B\in\{1,2,3,4\}^{|B|}}{\arg\min}L_B(\boldsymbol z_B),\\
L_B(\boldsymbol z_B)
&=\sum_{t\in B}w_t(1-c_{t,z_t}^{\,2})
+\lambda\!\!\sum_{\substack{t\in B\\t-1\in B}}
\mathbf1(z_t\ne z_{t-1}),\\
w_t&=\frac{g_t^2}
{\displaystyle\frac{1}{F}\sum_{u\in\mathcal T_{\mathrm{valid}}}g_u^2},
\qquad\lambda=0.04.
\end{aligned}
$$

**符号：** $B$ 是连续有效时间块，$z_t\in\{1,2,3,4\}$ 是候选状态标签，$c_{t,z_t}$ 为该帧与所选模板的空间相关，$w_t$ 为本扫描 GFP 平方归一化权重，$F$ 是有效帧数。指示函数 $\mathbf1(\cdot)$ 在相邻标签不同时为 1；不同有效块之间不累计切换次数。

#### 第五步　五折模板统一 M1–M4 编号

将各折的四张模板与第 0 折的参考模板做一一匹配，以绝对空间相关总和最大的映射统一状态编号。

$$
\begin{aligned}
h_{k,j}&=\operatorname{corr}
(\boldsymbol M_k^{(\mathrm{fold})},\boldsymbol M_j^{(0)}),\\
\pi^*&=\underset{\pi\in\mathfrak S_4}{\arg\max}
\sum_{k=1}^{4}|h_{k,\pi(k)}|,\\
s_t&=\pi^*(z_t).
\end{aligned}
$$

**符号：** $\mathfrak S_4$ 为四个状态的一一排列集合，$\pi^*(k)$ 为本折状态 $k$ 对应的参考编号，$s_t$ 为统一后的状态标签。本研究复用已冻结的匹配及质量门槛，不重新训练或重新匹配。

#### 第六步　从标签序列提取时间动力学

把每个状态的相邻有效帧合并为连续段，缺帧和状态改变均构成分段边界，据此计算平均持续时间、占用率、出现率与转移概率。

$$
\begin{aligned}
D_k&=\frac{F_k\,\mathrm{TR}}{R_k}
&&\text{(平均持续时间，秒)},\\
C_k&=\frac{F_k}{F}
&&\text{(占用率)},\\
O_k&=\frac{R_k}{F\,\mathrm{TR}}
&&\text{(出现率，段/秒)},\\
C_k&=D_k\,O_k
&&\text{(同一窗口下的恒等式)},\\
P_{ij}&=\frac{N_{ij}}{\sum_{j'=1}^{4}N_{ij'}}
&&\text{(包含自循环的转移概率)}.
\end{aligned}
$$

**符号：** $F_k$ 为状态 $k$ 的有效帧数，$R_k$ 为其连续段数，$F=\sum_k F_k$ 为全部有效帧数，$N_{ij}$ 是同一连续有效块内从状态 $i$ 到状态 $j$ 的相邻标签对数。无可计算分母时对应指标记为未定义。若出现率显示为“段/分钟”，需使用 $60O_k$。

### 1.3 计算口径与表格读法

**差值怎么看。** 同一患者的影像差值按 ON 减 OFF 计算，负数表示 ON 时该指标较小；运动改善按 OFF 减 ON 计算，正数表示评分下降。原始 $P$ 为单项检验结果，$q$ 为同一预设检验家族中的 BH-FDR 校正值。BH4、BH20、BH36、BH80 的检验家族不同，不应混用。

$
q_{(i)}=\min\left\{1,\ \min_{j\ge i}\frac{m}{j}p_{(j)}\right\},
\qquad p_{(1)}\le\cdots\le p_{(m)}.
$

**符号：** $m$ 为预先规定的检验总数，$i$ 为升序排列位置。报告 $q<0.05$ 时，表示该项通过对应家族的 BH-FDR 校正。

**复核 A3 时用到的细节。** 每次扫描保留原有的 210 帧时间轴，仅分析有效帧。 [输入与滤波核查](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/2d66fb12b5883aa3a81f30c5cf9bd749d6ffaaad/V3_BOLD_Microstate_Method_Optimization/reports/input_and_filter_audit.md) · [冻结 A3 方法](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/2d66fb12b5883aa3a81f30c5cf9bd749d6ffaaad/V4_Microstate_Statistical_Significance/reports/Statistical_Methods.md) · [标签核验](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/58bb1ad27964150cfa5765018967f4604804222f/BOLD_Microstate_Behavior_ON_OFF/round4/transition/results/Transition_Run_Manifest.json)

- F1 和 N0 用于处理信号。每个连续有效段先去线性趋势和均值，各脑区再在扫描内做时间标准化。比较脑图形状时，每帧减去 78 区的平均值，再缩放到单位长度。
- G1 用于学习模板。每位受试者的总训练权重为 1，患者的 ON 和 OFF 各占 0.5，每次扫描再把自身权重均分给峰值帧。
- S1 用动态规划逐段求出第四步的最小代价序列，缺帧两侧分别标记。

---

## 二、结论一｜帕金森患者 OFF 状态下 M4 持续时间显著延长

### 方法与公式

先算每个人每种状态的平均持续时间，再比较 25 名 OFF 患者与 15 名健康对照。表中报告组均值之差，分布符合预定条件时用 Welch t 检验，其余情况用 Mann–Whitney U 检验。

$$
\Delta\bar D_k^{\,\mathrm{OFF-HC}}
=\bar D_{k,\mathrm{OFF}}-\bar D_{k,\mathrm{HC}}
$$

**符号**　# STN-DBS 帕金森病 BOLD 微状态动力学研究阶段性报告

本研究用静息态 fMRI 比较同一批帕金森病患者在脑深部刺激开启（ON）和关闭（OFF）时的脑活动。**ON 时，M2 和 M4 每次连续出现的时间平均缩短了 2.23 秒和 3.07 秒。** 患者的运动总分也平均下降了 20.68 分，但微状态变化幅度与个人运动改善幅度的关联均未通过预设的多重比较校正。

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

HC 指健康对照。本队列有 15 名 HC 提供影像参照，WEiDA 原论文报告了 16 名。项目中的 HC 评分零值是描述性约定，原始运动评估记录待核实。脑—行为关联使用患者的 ON/OFF 配对历史评分。 [临床访视审计](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/58bb1ad27964150cfa5765018967f4604804222f/BOLD_Microstate_Behavior_ON_OFF/round4/audit/Clinical_Timing_Audit_Report.md) · [WEiDA 原论文](https://doi.org/10.1038/s41531-026-01354-3)

### 1.2 微状态怎么计算

**方法流程：** 将 BOLD 信号转换为 78 个脑区的时间序列，计算 GFP 峰值，使用五折折外训练生成四张空间模板，逐帧解码并统一状态编号，最后提取时间动力学指标。

M1–M4 是四种 78 维**空间模式**；每次扫描对每帧分配一个状态标签，标签随时间的变化才是微状态序列。空间模板整体反号不影响极性不敏感的匹配结果。

#### 第一步　提取 78 个 ROI 的 BOLD 时间序列

对预处理后的 BOLD 影像按 AAL78 图谱提取各 ROI 的体素均值，之后沿用冻结流程中的 0.01–0.08 Hz 信号口径、去趋势和标准化。

$$
x_{t,r}=\frac{1}{|V_r|}\sum_{v\in V_r}b_{t,v},
\qquad X=(x_{t,r})\in\mathbb{R}^{T\times78}
$$

**符号：** $t$ 是帧号，$r\in\{1,\ldots,78\}$ 是脑区编号，$V_r$ 是该脑区的体素集合，$b_{t,v}$ 为体素信号，$x_{t,r}$ 为 ROI 均值，$T$ 为扫描时间点数。TR 为 2.1 秒。此式表示 ROI 提取，不意味着重新滤波已滤波的体素图像。

#### 第二步　计算 GFP 并选择峰值帧

对每个 ROI 在有效连续段内去趋势、在扫描内按时间标准化为 $y_{t,r}$，计算一帧的空间标准差，仅选取严格高于前后相邻有效帧的局部峰用于训练。

$$
\begin{aligned}
\bar y_t&=\frac{1}{78}\sum_{r=1}^{78}y_{t,r},\\
g_t&=\sqrt{\frac{1}{78}\sum_{r=1}^{78}(y_{t,r}-\bar y_t)^2},\\
t\in\mathcal T_{\mathrm{peak}}
&\iff g_t>g_{t-1}\ \text{且}\ g_t>g_{t+1}.
\end{aligned}
$$

**符号：** $\bar y_t$ 是该帧的 ROI 空间均值，$g_t$ 为全局场功率（GFP），$\mathcal T_{\mathrm{peak}}$ 为峰值时间点集合。前后两帧必须属于同一连续有效段。

#### 第三步　从峰值帧训练四张空间模板

对每个峰值脑图进行空间去均值与 L2 归一化，以空间相关系数平方和 GFP 峰权重衡量模板拟合，并将同一患者的 ON/OFF 放在同一留出折。

$$
\begin{aligned}
\widetilde{\boldsymbol y}_t
&=\frac{\boldsymbol y_t-\bar y_t\boldsymbol 1}
{\|\boldsymbol y_t-\bar y_t\boldsymbol 1\|_2},\\
c_{m,k}&=\operatorname{corr}
(\widetilde{\boldsymbol y}_m,\boldsymbol M_k),\\
Q&=\frac{\displaystyle\sum_{m=1}^{M}a_m\max_{1\le k\le4}c_{m,k}^{\,2}}
{\displaystyle\sum_{m=1}^{M}a_m}.
\end{aligned}
$$

**符号：** $\boldsymbol M_k\in\mathbb R^{78}$ 为第 $k$ 张空间模板，$m$ 为峰值帧编号，$M$ 为训练峰值总数，$c_{m,k}$ 为 Pearson 空间相关，$a_m$ 为训练权重。每位受试者的总训练权重为 1，同一患者的 ON/OFF 各占 0.5，再分配给峰值帧。$Q$ 是加权拟合分数，相关平方使模板整体正负号不改变得分。

#### 第四步　使用动态规划逐帧解码

对留出扫描的每个连续有效块，联合最小化逐帧模板拟合误差与状态切换惩罚，得到该块的最优标签序列。

$$
\begin{aligned}
\boldsymbol z_B^{\,*}
&=\underset{\boldsymbol z_B\in\{1,2,3,4\}^{|B|}}{\arg\min}L_B(\boldsymbol z_B),\\
L_B(\boldsymbol z_B)
&=\sum_{t\in B}w_t(1-c_{t,z_t}^{\,2})
+\lambda\!\!\sum_{\substack{t\in B\\t-1\in B}}
\mathbf1(z_t\ne z_{t-1}),\\
w_t&=\frac{g_t^2}
{\displaystyle\frac{1}{F}\sum_{u\in\mathcal T_{\mathrm{valid}}}g_u^2},
\qquad\lambda=0.04.
\end{aligned}
$$

**符号：** $B$ 是连续有效时间块，$z_t\in\{1,2,3,4\}$ 是候选状态标签，$c_{t,z_t}$ 为该帧与所选模板的空间相关，$w_t$ 为本扫描 GFP 平方归一化权重，$F$ 是有效帧数。指示函数 $\mathbf1(\cdot)$ 在相邻标签不同时为 1；不同有效块之间不累计切换次数。

#### 第五步　五折模板统一 M1–M4 编号

将各折的四张模板与第 0 折的参考模板做一一匹配，以绝对空间相关总和最大的映射统一状态编号。

$$
\begin{aligned}
h_{k,j}&=\operatorname{corr}
(\boldsymbol M_k^{(\mathrm{fold})},\boldsymbol M_j^{(0)}),\\
\pi^*&=\underset{\pi\in\mathfrak S_4}{\arg\max}
\sum_{k=1}^{4}|h_{k,\pi(k)}|,\\
s_t&=\pi^*(z_t).
\end{aligned}
$$

**符号：** $\mathfrak S_4$ 为四个状态的一一排列集合，$\pi^*(k)$ 为本折状态 $k$ 对应的参考编号，$s_t$ 为统一后的状态标签。本研究复用已冻结的匹配及质量门槛，不重新训练或重新匹配。

#### 第六步　从标签序列提取时间动力学

把每个状态的相邻有效帧合并为连续段，缺帧和状态改变均构成分段边界，据此计算平均持续时间、占用率、出现率与转移概率。

$$
\begin{aligned}
D_k&=\frac{F_k\,\mathrm{TR}}{R_k}
&&\text{(平均持续时间，秒)},\\
C_k&=\frac{F_k}{F}
&&\text{(占用率)},\\
O_k&=\frac{R_k}{F\,\mathrm{TR}}
&&\text{(出现率，段/秒)},\\
C_k&=D_k\,O_k
&&\text{(同一窗口下的恒等式)},\\
P_{ij}&=\frac{N_{ij}}{\sum_{j'=1}^{4}N_{ij'}}
&&\text{(包含自循环的转移概率)}.
\end{aligned}
$$

**符号：** $F_k$ 为状态 $k$ 的有效帧数，$R_k$ 为其连续段数，$F=\sum_k F_k$ 为全部有效帧数，$N_{ij}$ 是同一连续有效块内从状态 $i$ 到状态 $j$ 的相邻标签对数。无可计算分母时对应指标记为未定义。若出现率显示为“段/分钟”，需使用 $60O_k$。

### 1.3 计算口径与表格读法

**差值怎么看。** 同一患者的影像差值按 ON 减 OFF 计算，负数表示 ON 时该指标较小；运动改善按 OFF 减 ON 计算，正数表示评分下降。原始 $P$ 为单项检验结果，$q$ 为同一预设检验家族中的 BH-FDR 校正值。BH4、BH20、BH36、BH80 的检验家族不同，不应混用。

$
q_{(i)}=\min\left\{1,\ \min_{j\ge i}\frac{m}{j}p_{(j)}\right\},
\qquad p_{(1)}\le\cdots\le p_{(m)}.
$

**符号：** $m$ 为预先规定的检验总数，$i$ 为升序排列位置。报告 $q<0.05$ 时，表示该项通过对应家族的 BH-FDR 校正。

**复核 A3 时用到的细节。** 每次扫描保留原有的 210 帧时间轴，仅分析有效帧。 [输入与滤波核查](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/2d66fb12b5883aa3a81f30c5cf9bd749d6ffaaad/V3_BOLD_Microstate_Method_Optimization/reports/input_and_filter_audit.md) · [冻结 A3 方法](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/2d66fb12b5883aa3a81f30c5cf9bd749d6ffaaad/V4_Microstate_Statistical_Significance/reports/Statistical_Methods.md) · [标签核验](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/58bb1ad27964150cfa5765018967f4604804222f/BOLD_Microstate_Behavior_ON_OFF/round4/transition/results/Transition_Run_Manifest.json)

- F1 和 N0 用于处理信号。每个连续有效段先去线性趋势和均值，各脑区再在扫描内做时间标准化。比较脑图形状时，每帧减去 78 区的平均值，再缩放到单位长度。
- G1 用于学习模板。每位受试者的总训练权重为 1，患者的 ON 和 OFF 各占 0.5，每次扫描再把自身权重均分给峰值帧。
- S1 用动态规划逐段求出第四步的最小代价序列，缺帧两侧分别标记。

---

## 二、结论一｜帕金森患者 OFF 状态下 M4 持续时间显著延长

### 方法与公式

先算每个人每种状态的平均持续时间，再比较 25 名 OFF 患者与 15 名健康对照。表中报告组均值之差，分布符合预定条件时用 Welch t 检验，其余情况用 Mann–Whitney U 检验。

$$
\Delta\bar D_k^{\,\mathrm{OFF-HC}}
=\bar D_{k,\mathrm{OFF}}-\bar D_{k,\mathrm{HC}}
$$

k`$ 是状态编号，两项 # STN-DBS 帕金森病 BOLD 微状态动力学研究阶段性报告

本研究用静息态 fMRI 比较同一批帕金森病患者在脑深部刺激开启（ON）和关闭（OFF）时的脑活动。**ON 时，M2 和 M4 每次连续出现的时间平均缩短了 2.23 秒和 3.07 秒。** 患者的运动总分也平均下降了 20.68 分，但微状态变化幅度与个人运动改善幅度的关联均未通过预设的多重比较校正。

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

HC 指健康对照。本队列有 15 名 HC 提供影像参照，WEiDA 原论文报告了 16 名。项目中的 HC 评分零值是描述性约定，原始运动评估记录待核实。脑—行为关联使用患者的 ON/OFF 配对历史评分。 [临床访视审计](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/58bb1ad27964150cfa5765018967f4604804222f/BOLD_Microstate_Behavior_ON_OFF/round4/audit/Clinical_Timing_Audit_Report.md) · [WEiDA 原论文](https://doi.org/10.1038/s41531-026-01354-3)

### 1.2 微状态怎么计算

**方法流程：** 将 BOLD 信号转换为 78 个脑区的时间序列，计算 GFP 峰值，使用五折折外训练生成四张空间模板，逐帧解码并统一状态编号，最后提取时间动力学指标。

M1–M4 是四种 78 维**空间模式**；每次扫描对每帧分配一个状态标签，标签随时间的变化才是微状态序列。空间模板整体反号不影响极性不敏感的匹配结果。

#### 第一步　提取 78 个 ROI 的 BOLD 时间序列

对预处理后的 BOLD 影像按 AAL78 图谱提取各 ROI 的体素均值，之后沿用冻结流程中的 0.01–0.08 Hz 信号口径、去趋势和标准化。

$$
x_{t,r}=\frac{1}{|V_r|}\sum_{v\in V_r}b_{t,v},
\qquad X=(x_{t,r})\in\mathbb{R}^{T\times78}
$$

**符号：** $t$ 是帧号，$r\in\{1,\ldots,78\}$ 是脑区编号，$V_r$ 是该脑区的体素集合，$b_{t,v}$ 为体素信号，$x_{t,r}$ 为 ROI 均值，$T$ 为扫描时间点数。TR 为 2.1 秒。此式表示 ROI 提取，不意味着重新滤波已滤波的体素图像。

#### 第二步　计算 GFP 并选择峰值帧

对每个 ROI 在有效连续段内去趋势、在扫描内按时间标准化为 $y_{t,r}$，计算一帧的空间标准差，仅选取严格高于前后相邻有效帧的局部峰用于训练。

$$
\begin{aligned}
\bar y_t&=\frac{1}{78}\sum_{r=1}^{78}y_{t,r},\\
g_t&=\sqrt{\frac{1}{78}\sum_{r=1}^{78}(y_{t,r}-\bar y_t)^2},\\
t\in\mathcal T_{\mathrm{peak}}
&\iff g_t>g_{t-1}\ \text{且}\ g_t>g_{t+1}.
\end{aligned}
$$

**符号：** $\bar y_t$ 是该帧的 ROI 空间均值，$g_t$ 为全局场功率（GFP），$\mathcal T_{\mathrm{peak}}$ 为峰值时间点集合。前后两帧必须属于同一连续有效段。

#### 第三步　从峰值帧训练四张空间模板

对每个峰值脑图进行空间去均值与 L2 归一化，以空间相关系数平方和 GFP 峰权重衡量模板拟合，并将同一患者的 ON/OFF 放在同一留出折。

$$
\begin{aligned}
\widetilde{\boldsymbol y}_t
&=\frac{\boldsymbol y_t-\bar y_t\boldsymbol 1}
{\|\boldsymbol y_t-\bar y_t\boldsymbol 1\|_2},\\
c_{m,k}&=\operatorname{corr}
(\widetilde{\boldsymbol y}_m,\boldsymbol M_k),\\
Q&=\frac{\displaystyle\sum_{m=1}^{M}a_m\max_{1\le k\le4}c_{m,k}^{\,2}}
{\displaystyle\sum_{m=1}^{M}a_m}.
\end{aligned}
$$

**符号：** $\boldsymbol M_k\in\mathbb R^{78}$ 为第 $k$ 张空间模板，$m$ 为峰值帧编号，$M$ 为训练峰值总数，$c_{m,k}$ 为 Pearson 空间相关，$a_m$ 为训练权重。每位受试者的总训练权重为 1，同一患者的 ON/OFF 各占 0.5，再分配给峰值帧。$Q$ 是加权拟合分数，相关平方使模板整体正负号不改变得分。

#### 第四步　使用动态规划逐帧解码

对留出扫描的每个连续有效块，联合最小化逐帧模板拟合误差与状态切换惩罚，得到该块的最优标签序列。

$$
\begin{aligned}
\boldsymbol z_B^{\,*}
&=\underset{\boldsymbol z_B\in\{1,2,3,4\}^{|B|}}{\arg\min}L_B(\boldsymbol z_B),\\
L_B(\boldsymbol z_B)
&=\sum_{t\in B}w_t(1-c_{t,z_t}^{\,2})
+\lambda\!\!\sum_{\substack{t\in B\\t-1\in B}}
\mathbf1(z_t\ne z_{t-1}),\\
w_t&=\frac{g_t^2}
{\displaystyle\frac{1}{F}\sum_{u\in\mathcal T_{\mathrm{valid}}}g_u^2},
\qquad\lambda=0.04.
\end{aligned}
$$

**符号：** $B$ 是连续有效时间块，$z_t\in\{1,2,3,4\}$ 是候选状态标签，$c_{t,z_t}$ 为该帧与所选模板的空间相关，$w_t$ 为本扫描 GFP 平方归一化权重，$F$ 是有效帧数。指示函数 $\mathbf1(\cdot)$ 在相邻标签不同时为 1；不同有效块之间不累计切换次数。

#### 第五步　五折模板统一 M1–M4 编号

将各折的四张模板与第 0 折的参考模板做一一匹配，以绝对空间相关总和最大的映射统一状态编号。

$$
\begin{aligned}
h_{k,j}&=\operatorname{corr}
(\boldsymbol M_k^{(\mathrm{fold})},\boldsymbol M_j^{(0)}),\\
\pi^*&=\underset{\pi\in\mathfrak S_4}{\arg\max}
\sum_{k=1}^{4}|h_{k,\pi(k)}|,\\
s_t&=\pi^*(z_t).
\end{aligned}
$$

**符号：** $\mathfrak S_4$ 为四个状态的一一排列集合，$\pi^*(k)$ 为本折状态 $k$ 对应的参考编号，$s_t$ 为统一后的状态标签。本研究复用已冻结的匹配及质量门槛，不重新训练或重新匹配。

#### 第六步　从标签序列提取时间动力学

把每个状态的相邻有效帧合并为连续段，缺帧和状态改变均构成分段边界，据此计算平均持续时间、占用率、出现率与转移概率。

$$
\begin{aligned}
D_k&=\frac{F_k\,\mathrm{TR}}{R_k}
&&\text{(平均持续时间，秒)},\\
C_k&=\frac{F_k}{F}
&&\text{(占用率)},\\
O_k&=\frac{R_k}{F\,\mathrm{TR}}
&&\text{(出现率，段/秒)},\\
C_k&=D_k\,O_k
&&\text{(同一窗口下的恒等式)},\\
P_{ij}&=\frac{N_{ij}}{\sum_{j'=1}^{4}N_{ij'}}
&&\text{(包含自循环的转移概率)}.
\end{aligned}
$$

**符号：** $F_k$ 为状态 $k$ 的有效帧数，$R_k$ 为其连续段数，$F=\sum_k F_k$ 为全部有效帧数，$N_{ij}$ 是同一连续有效块内从状态 $i$ 到状态 $j$ 的相邻标签对数。无可计算分母时对应指标记为未定义。若出现率显示为“段/分钟”，需使用 $60O_k$。

### 1.3 计算口径与表格读法

**差值怎么看。** 同一患者的影像差值按 ON 减 OFF 计算，负数表示 ON 时该指标较小；运动改善按 OFF 减 ON 计算，正数表示评分下降。原始 $P$ 为单项检验结果，$q$ 为同一预设检验家族中的 BH-FDR 校正值。BH4、BH20、BH36、BH80 的检验家族不同，不应混用。

$
q_{(i)}=\min\left\{1,\ \min_{j\ge i}\frac{m}{j}p_{(j)}\right\},
\qquad p_{(1)}\le\cdots\le p_{(m)}.
$

**符号：** $m$ 为预先规定的检验总数，$i$ 为升序排列位置。报告 $q<0.05$ 时，表示该项通过对应家族的 BH-FDR 校正。

**复核 A3 时用到的细节。** 每次扫描保留原有的 210 帧时间轴，仅分析有效帧。 [输入与滤波核查](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/2d66fb12b5883aa3a81f30c5cf9bd749d6ffaaad/V3_BOLD_Microstate_Method_Optimization/reports/input_and_filter_audit.md) · [冻结 A3 方法](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/2d66fb12b5883aa3a81f30c5cf9bd749d6ffaaad/V4_Microstate_Statistical_Significance/reports/Statistical_Methods.md) · [标签核验](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/58bb1ad27964150cfa5765018967f4604804222f/BOLD_Microstate_Behavior_ON_OFF/round4/transition/results/Transition_Run_Manifest.json)

- F1 和 N0 用于处理信号。每个连续有效段先去线性趋势和均值，各脑区再在扫描内做时间标准化。比较脑图形状时，每帧减去 78 区的平均值，再缩放到单位长度。
- G1 用于学习模板。每位受试者的总训练权重为 1，患者的 ON 和 OFF 各占 0.5，每次扫描再把自身权重均分给峰值帧。
- S1 用动态规划逐段求出第四步的最小代价序列，缺帧两侧分别标记。

---

## 二、结论一｜帕金森患者 OFF 状态下 M4 持续时间显著延长

### 方法与公式

先算每个人每种状态的平均持续时间，再比较 25 名 OFF 患者与 15 名健康对照。表中报告组均值之差，分布符合预定条件时用 Welch t 检验，其余情况用 Mann–Whitney U 检验。

$$
\Delta\bar D_k^{\,\mathrm{OFF-HC}}
=\bar D_{k,\mathrm{OFF}}-\bar D_{k,\mathrm{HC}}
$$

\bar D`$ 分别是 OFF 患者与 HC 的组内平均持续时间；差值单位为秒，正值表示 OFF 组持续时间更长。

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

### 解释

M4 在患者 OFF 条件下表现出更长的连续驻留，说明该空间状态的时间组织与健康对照不同。

这属于疾病相关的微状态时间特征，不代表 M4 必然是帕金森病特异性状态，也不能直接将其解释为运动抑制或某个功能网络的异常激活。

**与 WEiDA 的对应**

两种分析均发现了 OFF 患者与 HC 之间的脑状态动态异常，但 WEiDA 主要报告特定状态占比的异常，本研究的主要阳性指标是 M4 持续时间。

---

## 三、结论二｜ON 条件下 M2、M4 持续时间显著缩短

### 方法与公式

分别计算每名患者四种状态的 ON/OFF 持续时间差，再根据各态配对差值的分布使用双侧配对 t 检验或 Wilcoxon 符号秩检验，对四态一起做 BH 校正。

$$
\begin{aligned}
\Delta D_{p,k}&=D_{p,k}^{\mathrm{ON}}-D_{p,k}^{\mathrm{OFF}},\\
\overline{\Delta D}_k&=\frac{1}{n}\sum_{p=1}^{n}\Delta D_{p,k},
\qquad n=25.
\end{aligned}
$$

**符号**　$`p`$ 表示患者，$`k`$ 表示状态，两项 $`D`$ 是同一患者在 ON 和 OFF 时该状态的平均持续时间。$`\Delta D_{pk}`$ 是配对变化，负值表示 ON 时缩短。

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

### 解释

ON 条件与 M2、M4 的连续驻留特征变化有关。它说明特定 BOLD 空间模式的连续停留时间发生改变，脑功能改善与灵活性需要相应的测量证据。

**与 WEiDA 的对应**

两种方法均观察到 ON/OFF 条件下的脑状态时间动力学变化。但 WEiDA 未报告持续时间的显著正常化，因此本研究的 M2、M4 结果属于互补发现，而不是对该项指标的直接复现。

---

## 四、结论三｜ON 条件下 M4 持续时间向 HC 参照靠近

### 方法与公式

15 名健康对照的 M4 平均持续时间为 7.67 秒。对每名患者，分别算 ON 和 OFF 的 M4 持续时间与此均值相差多少秒，两个距离都取绝对值。

$$
\begin{aligned}
d_p^{\mathrm{OFF}}&=\left|D_{p,4}^{\mathrm{OFF}}-\bar D_{4,\mathrm{HC}}\right|,\\
d_p^{\mathrm{ON}}&=\left|D_{p,4}^{\mathrm{ON}}-\bar D_{4,\mathrm{HC}}\right|,\\
\Delta d_p&=d_p^{\mathrm{OFF}}-d_p^{\mathrm{ON}}.
\end{aligned}
$$

**符号**　$`D_{p4}`$ 是患者 $`p`$ 的 M4 平均持续时间，上标表示刺激条件，$`\bar{D}_{4,\mathrm{HC}}`$ 是健康对照的 M4 均值。每对竖线取距离的绝对值，$`\Delta d_p`$ 为正表示 ON 时更接近健康参照。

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

### 解释

M4 的疾病相关持续时间差异在 ON 条件下有所减小。

该方向与 WEiDA 部分动态指标向健康参照靠近的现象相似。此处估计量是单个持续时间指标与 HC 均值的绝对距离，统计等效性尚未判定。 [Round 2 健康参照报告](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/58bb1ad27964150cfa5765018967f4604804222f/BOLD_Microstate_Behavior_ON_OFF/round2/reports/ON_OFF_Round2_Report.md)

---

## 五、结论四｜ON/OFF 条件下整体微状态转换组织显著改变

### 方法与公式

在同一连续有效时间段内，对每一帧都记录紧接着的下一帧去了哪个状态，段末无下一帧时停止计数。四种起点各有四种去向，形成一张 4 行 4 列的表。以 M4 到 M1 为例，下一帧仍是 M4 的情况也计入分母。

$$
P_{ij}=\frac{N_{ij}}{\sum_{k=1}^{4}N_{ik}}
$$

**符号**　$`i`$ 是当前状态，$`j`$ 是下一帧的状态，$`N_{ij}`$ 数同一有效段内这样的相邻帧对。分母让 $`k`$ 遍历四个可能去向，包含仍停在 $`i`$ 的次数。$`P_{ij}`$ 是从 $`i`$ 出发下一帧到 $`j`$ 的概率。

对每名患者计算 12 条非对角路径的 ON−OFF 概率差，对**整条 12 维向量**做配对符号翻转，并在每次置换后重新计算固定迹收缩的 Wald 统计量。

$
\begin{aligned}
\boldsymbol\delta_p
&=\left(P_{p,ij}^{\mathrm{ON}}-P_{p,ij}^{\mathrm{OFF}}\right)_{i\ne j}
\in\mathbb R^{12},\\
\bar{\boldsymbol\delta}
&=\frac{1}{n}\sum_{p=1}^{n}\boldsymbol\delta_p,\\
\widehat\Sigma_{\alpha}
&=(1-\alpha)\widehat\Sigma+
\alpha\frac{\operatorname{tr}(\widehat\Sigma)}{12}I_{12},
\qquad\alpha=0.10,\\
W_{\mathrm{obs}}
&=n\,\bar{\boldsymbol\delta}^{\,\mathsf T}
\widehat\Sigma_{\alpha}^{-1}\bar{\boldsymbol\delta},
\qquad n=25,\\
p_{\mathrm{perm}}
&=\frac{1+\sum_{b=1}^{B}\mathbf1(W_b\ge W_{\mathrm{obs}})}{B+1},
\qquad B=10\,000.
\end{aligned}
$

**符号：** $\widehat\Sigma$ 为配对差向量的样本协方差矩阵，$I_{12}$ 为单位矩阵，$W_b$ 是第 $b$ 次**整人同号翻转**后重新估计协方差得到的平方 Wald 统计量。使用其右尾置换分布检验整体双侧变化。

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

### 解释

置换检验支持联合向量在 ON/OFF 条件间发生变化。各路径的方向、幅度和校正证据见 Round 4 路径报告。

**与 WEiDA 的对应**

两项研究均观察到神经调控条件相关的脑状态转换重组。WEiDA 主要定位了特定路径，本研究则获得了多维整体转移组织变化的统计证据。

---

## 六、结论五｜M4 的维持、进入和退出表现出方向性重组

### 方法与公式

当前帧是 M4 时，可以问两个不同的问题。第一个是下一帧有多大概率仍是 M4，第二个是已经离开 M4 时有多大概率去了 M1。两者的分母不同。

$$
P_{44}=\frac{N_{44}}{N_{41}+N_{42}+N_{43}+N_{44}}
$$

**符号**　$`N_{4j}`$ 是当前帧为 M4、下一帧为状态 $`j`$ 的次数。$`P_{44}`$ 是下一帧仍为 M4 的概率，离开 M4 的概率为 $`1-P_{44}`$。

$$
P_{41}^{\mathrm{exit}}=\frac{N_{41}}{N_{41}+N_{42}+N_{43}}
$$

**符号**　上标 $\mathrm{exit}$ 表示已经离开 M4，$P_{41}^{\mathrm{exit}}$ 是这些离开事件中下一帧为 M1 的比例。

$
P_{i4}=\frac{N_{i4}}{\sum_{j=1}^{4}N_{ij}},
\quad i\in\{1,2,3\},
\qquad P_{\mathrm{leave},4}=1-P_{44}.
$

进入 M4 的三条路径各自以 M1、M2、M3 的全部有效来源邻对为分母；离开概率与 M4 自循环概率严格互补。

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

### 解释

M4 自循环下降与连续驻留缩短来自同一标签序列。自循环与总离开概率在数学上互补。退出后最常见的组均值去向从 OFF 的 M2 变为 ON 的 M1。完整行分母和退出条件分母各有一个 36 项路径家族，两家族均无 BH 或 Holm 通过项。进入和退出方向保留为候选线索。 [M4 动力学与配对效应](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/58bb1ad27964150cfa5765018967f4604804222f/BOLD_Microstate_Behavior_ON_OFF/round5/reports/Round5_M4_Mechanistic_Report.md)

---

## 七、结论六｜M4 占用率降低主要由连续驻留时间缩短构成

### 方法与公式

占用率是该状态帧数占全部有效帧的比例，出现率是该状态的连续段数除以总有效时间。把时间都换算成秒，就能区分某种状态是每次停留变短，还是出现次数变少。

$$
C_k=\frac{F_k}{F}=D_k O_k,
\qquad O_k=\frac{R_k}{F\,\mathrm{TR}}\quad(\text{段/秒})
$$

D_k`$ 的单位为秒/段，# STN-DBS 帕金森病 BOLD 微状态动力学研究阶段性报告

本研究用静息态 fMRI 比较同一批帕金森病患者在脑深部刺激开启（ON）和关闭（OFF）时的脑活动。**ON 时，M2 和 M4 每次连续出现的时间平均缩短了 2.23 秒和 3.07 秒。** 患者的运动总分也平均下降了 20.68 分，但微状态变化幅度与个人运动改善幅度的关联均未通过预设的多重比较校正。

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

HC 指健康对照。本队列有 15 名 HC 提供影像参照，WEiDA 原论文报告了 16 名。项目中的 HC 评分零值是描述性约定，原始运动评估记录待核实。脑—行为关联使用患者的 ON/OFF 配对历史评分。 [临床访视审计](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/58bb1ad27964150cfa5765018967f4604804222f/BOLD_Microstate_Behavior_ON_OFF/round4/audit/Clinical_Timing_Audit_Report.md) · [WEiDA 原论文](https://doi.org/10.1038/s41531-026-01354-3)

### 1.2 微状态怎么计算

**方法流程：** 将 BOLD 信号转换为 78 个脑区的时间序列，计算 GFP 峰值，使用五折折外训练生成四张空间模板，逐帧解码并统一状态编号，最后提取时间动力学指标。

M1–M4 是四种 78 维**空间模式**；每次扫描对每帧分配一个状态标签，标签随时间的变化才是微状态序列。空间模板整体反号不影响极性不敏感的匹配结果。

#### 第一步　提取 78 个 ROI 的 BOLD 时间序列

对预处理后的 BOLD 影像按 AAL78 图谱提取各 ROI 的体素均值，之后沿用冻结流程中的 0.01–0.08 Hz 信号口径、去趋势和标准化。

$$
x_{t,r}=\frac{1}{|V_r|}\sum_{v\in V_r}b_{t,v},
\qquad X=(x_{t,r})\in\mathbb{R}^{T\times78}
$$

**符号：** $t$ 是帧号，$r\in\{1,\ldots,78\}$ 是脑区编号，$V_r$ 是该脑区的体素集合，$b_{t,v}$ 为体素信号，$x_{t,r}$ 为 ROI 均值，$T$ 为扫描时间点数。TR 为 2.1 秒。此式表示 ROI 提取，不意味着重新滤波已滤波的体素图像。

#### 第二步　计算 GFP 并选择峰值帧

对每个 ROI 在有效连续段内去趋势、在扫描内按时间标准化为 $y_{t,r}$，计算一帧的空间标准差，仅选取严格高于前后相邻有效帧的局部峰用于训练。

$$
\begin{aligned}
\bar y_t&=\frac{1}{78}\sum_{r=1}^{78}y_{t,r},\\
g_t&=\sqrt{\frac{1}{78}\sum_{r=1}^{78}(y_{t,r}-\bar y_t)^2},\\
t\in\mathcal T_{\mathrm{peak}}
&\iff g_t>g_{t-1}\ \text{且}\ g_t>g_{t+1}.
\end{aligned}
$$

**符号：** $\bar y_t$ 是该帧的 ROI 空间均值，$g_t$ 为全局场功率（GFP），$\mathcal T_{\mathrm{peak}}$ 为峰值时间点集合。前后两帧必须属于同一连续有效段。

#### 第三步　从峰值帧训练四张空间模板

对每个峰值脑图进行空间去均值与 L2 归一化，以空间相关系数平方和 GFP 峰权重衡量模板拟合，并将同一患者的 ON/OFF 放在同一留出折。

$$
\begin{aligned}
\widetilde{\boldsymbol y}_t
&=\frac{\boldsymbol y_t-\bar y_t\boldsymbol 1}
{\|\boldsymbol y_t-\bar y_t\boldsymbol 1\|_2},\\
c_{m,k}&=\operatorname{corr}
(\widetilde{\boldsymbol y}_m,\boldsymbol M_k),\\
Q&=\frac{\displaystyle\sum_{m=1}^{M}a_m\max_{1\le k\le4}c_{m,k}^{\,2}}
{\displaystyle\sum_{m=1}^{M}a_m}.
\end{aligned}
$$

**符号：** $\boldsymbol M_k\in\mathbb R^{78}$ 为第 $k$ 张空间模板，$m$ 为峰值帧编号，$M$ 为训练峰值总数，$c_{m,k}$ 为 Pearson 空间相关，$a_m$ 为训练权重。每位受试者的总训练权重为 1，同一患者的 ON/OFF 各占 0.5，再分配给峰值帧。$Q$ 是加权拟合分数，相关平方使模板整体正负号不改变得分。

#### 第四步　使用动态规划逐帧解码

对留出扫描的每个连续有效块，联合最小化逐帧模板拟合误差与状态切换惩罚，得到该块的最优标签序列。

$$
\begin{aligned}
\boldsymbol z_B^{\,*}
&=\underset{\boldsymbol z_B\in\{1,2,3,4\}^{|B|}}{\arg\min}L_B(\boldsymbol z_B),\\
L_B(\boldsymbol z_B)
&=\sum_{t\in B}w_t(1-c_{t,z_t}^{\,2})
+\lambda\!\!\sum_{\substack{t\in B\\t-1\in B}}
\mathbf1(z_t\ne z_{t-1}),\\
w_t&=\frac{g_t^2}
{\displaystyle\frac{1}{F}\sum_{u\in\mathcal T_{\mathrm{valid}}}g_u^2},
\qquad\lambda=0.04.
\end{aligned}
$$

**符号：** $B$ 是连续有效时间块，$z_t\in\{1,2,3,4\}$ 是候选状态标签，$c_{t,z_t}$ 为该帧与所选模板的空间相关，$w_t$ 为本扫描 GFP 平方归一化权重，$F$ 是有效帧数。指示函数 $\mathbf1(\cdot)$ 在相邻标签不同时为 1；不同有效块之间不累计切换次数。

#### 第五步　五折模板统一 M1–M4 编号

将各折的四张模板与第 0 折的参考模板做一一匹配，以绝对空间相关总和最大的映射统一状态编号。

$$
\begin{aligned}
h_{k,j}&=\operatorname{corr}
(\boldsymbol M_k^{(\mathrm{fold})},\boldsymbol M_j^{(0)}),\\
\pi^*&=\underset{\pi\in\mathfrak S_4}{\arg\max}
\sum_{k=1}^{4}|h_{k,\pi(k)}|,\\
s_t&=\pi^*(z_t).
\end{aligned}
$$

**符号：** $\mathfrak S_4$ 为四个状态的一一排列集合，$\pi^*(k)$ 为本折状态 $k$ 对应的参考编号，$s_t$ 为统一后的状态标签。本研究复用已冻结的匹配及质量门槛，不重新训练或重新匹配。

#### 第六步　从标签序列提取时间动力学

把每个状态的相邻有效帧合并为连续段，缺帧和状态改变均构成分段边界，据此计算平均持续时间、占用率、出现率与转移概率。

$$
\begin{aligned}
D_k&=\frac{F_k\,\mathrm{TR}}{R_k}
&&\text{(平均持续时间，秒)},\\
C_k&=\frac{F_k}{F}
&&\text{(占用率)},\\
O_k&=\frac{R_k}{F\,\mathrm{TR}}
&&\text{(出现率，段/秒)},\\
C_k&=D_k\,O_k
&&\text{(同一窗口下的恒等式)},\\
P_{ij}&=\frac{N_{ij}}{\sum_{j'=1}^{4}N_{ij'}}
&&\text{(包含自循环的转移概率)}.
\end{aligned}
$$

**符号：** $F_k$ 为状态 $k$ 的有效帧数，$R_k$ 为其连续段数，$F=\sum_k F_k$ 为全部有效帧数，$N_{ij}$ 是同一连续有效块内从状态 $i$ 到状态 $j$ 的相邻标签对数。无可计算分母时对应指标记为未定义。若出现率显示为“段/分钟”，需使用 $60O_k$。

### 1.3 计算口径与表格读法

**差值怎么看。** 同一患者的影像差值按 ON 减 OFF 计算，负数表示 ON 时该指标较小；运动改善按 OFF 减 ON 计算，正数表示评分下降。原始 $P$ 为单项检验结果，$q$ 为同一预设检验家族中的 BH-FDR 校正值。BH4、BH20、BH36、BH80 的检验家族不同，不应混用。

$
q_{(i)}=\min\left\{1,\ \min_{j\ge i}\frac{m}{j}p_{(j)}\right\},
\qquad p_{(1)}\le\cdots\le p_{(m)}.
$

**符号：** $m$ 为预先规定的检验总数，$i$ 为升序排列位置。报告 $q<0.05$ 时，表示该项通过对应家族的 BH-FDR 校正。

**复核 A3 时用到的细节。** 每次扫描保留原有的 210 帧时间轴，仅分析有效帧。 [输入与滤波核查](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/2d66fb12b5883aa3a81f30c5cf9bd749d6ffaaad/V3_BOLD_Microstate_Method_Optimization/reports/input_and_filter_audit.md) · [冻结 A3 方法](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/2d66fb12b5883aa3a81f30c5cf9bd749d6ffaaad/V4_Microstate_Statistical_Significance/reports/Statistical_Methods.md) · [标签核验](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/58bb1ad27964150cfa5765018967f4604804222f/BOLD_Microstate_Behavior_ON_OFF/round4/transition/results/Transition_Run_Manifest.json)

- F1 和 N0 用于处理信号。每个连续有效段先去线性趋势和均值，各脑区再在扫描内做时间标准化。比较脑图形状时，每帧减去 78 区的平均值，再缩放到单位长度。
- G1 用于学习模板。每位受试者的总训练权重为 1，患者的 ON 和 OFF 各占 0.5，每次扫描再把自身权重均分给峰值帧。
- S1 用动态规划逐段求出第四步的最小代价序列，缺帧两侧分别标记。

---

## 二、结论一｜帕金森患者 OFF 状态下 M4 持续时间显著延长

### 方法与公式

先算每个人每种状态的平均持续时间，再比较 25 名 OFF 患者与 15 名健康对照。表中报告组均值之差，分布符合预定条件时用 Welch t 检验，其余情况用 Mann–Whitney U 检验。

$$
\Delta\bar D_k^{\,\mathrm{OFF-HC}}
=\bar D_{k,\mathrm{OFF}}-\bar D_{k,\mathrm{HC}}
$$

**符号**　# STN-DBS 帕金森病 BOLD 微状态动力学研究阶段性报告

本研究用静息态 fMRI 比较同一批帕金森病患者在脑深部刺激开启（ON）和关闭（OFF）时的脑活动。**ON 时，M2 和 M4 每次连续出现的时间平均缩短了 2.23 秒和 3.07 秒。** 患者的运动总分也平均下降了 20.68 分，但微状态变化幅度与个人运动改善幅度的关联均未通过预设的多重比较校正。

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

HC 指健康对照。本队列有 15 名 HC 提供影像参照，WEiDA 原论文报告了 16 名。项目中的 HC 评分零值是描述性约定，原始运动评估记录待核实。脑—行为关联使用患者的 ON/OFF 配对历史评分。 [临床访视审计](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/58bb1ad27964150cfa5765018967f4604804222f/BOLD_Microstate_Behavior_ON_OFF/round4/audit/Clinical_Timing_Audit_Report.md) · [WEiDA 原论文](https://doi.org/10.1038/s41531-026-01354-3)

### 1.2 微状态怎么计算

**方法流程：** 将 BOLD 信号转换为 78 个脑区的时间序列，计算 GFP 峰值，使用五折折外训练生成四张空间模板，逐帧解码并统一状态编号，最后提取时间动力学指标。

M1–M4 是四种 78 维**空间模式**；每次扫描对每帧分配一个状态标签，标签随时间的变化才是微状态序列。空间模板整体反号不影响极性不敏感的匹配结果。

#### 第一步　提取 78 个 ROI 的 BOLD 时间序列

对预处理后的 BOLD 影像按 AAL78 图谱提取各 ROI 的体素均值，之后沿用冻结流程中的 0.01–0.08 Hz 信号口径、去趋势和标准化。

$$
x_{t,r}=\frac{1}{|V_r|}\sum_{v\in V_r}b_{t,v},
\qquad X=(x_{t,r})\in\mathbb{R}^{T\times78}
$$

**符号：** $t$ 是帧号，$r\in\{1,\ldots,78\}$ 是脑区编号，$V_r$ 是该脑区的体素集合，$b_{t,v}$ 为体素信号，$x_{t,r}$ 为 ROI 均值，$T$ 为扫描时间点数。TR 为 2.1 秒。此式表示 ROI 提取，不意味着重新滤波已滤波的体素图像。

#### 第二步　计算 GFP 并选择峰值帧

对每个 ROI 在有效连续段内去趋势、在扫描内按时间标准化为 $y_{t,r}$，计算一帧的空间标准差，仅选取严格高于前后相邻有效帧的局部峰用于训练。

$$
\begin{aligned}
\bar y_t&=\frac{1}{78}\sum_{r=1}^{78}y_{t,r},\\
g_t&=\sqrt{\frac{1}{78}\sum_{r=1}^{78}(y_{t,r}-\bar y_t)^2},\\
t\in\mathcal T_{\mathrm{peak}}
&\iff g_t>g_{t-1}\ \text{且}\ g_t>g_{t+1}.
\end{aligned}
$$

**符号：** $\bar y_t$ 是该帧的 ROI 空间均值，$g_t$ 为全局场功率（GFP），$\mathcal T_{\mathrm{peak}}$ 为峰值时间点集合。前后两帧必须属于同一连续有效段。

#### 第三步　从峰值帧训练四张空间模板

对每个峰值脑图进行空间去均值与 L2 归一化，以空间相关系数平方和 GFP 峰权重衡量模板拟合，并将同一患者的 ON/OFF 放在同一留出折。

$$
\begin{aligned}
\widetilde{\boldsymbol y}_t
&=\frac{\boldsymbol y_t-\bar y_t\boldsymbol 1}
{\|\boldsymbol y_t-\bar y_t\boldsymbol 1\|_2},\\
c_{m,k}&=\operatorname{corr}
(\widetilde{\boldsymbol y}_m,\boldsymbol M_k),\\
Q&=\frac{\displaystyle\sum_{m=1}^{M}a_m\max_{1\le k\le4}c_{m,k}^{\,2}}
{\displaystyle\sum_{m=1}^{M}a_m}.
\end{aligned}
$$

**符号：** $\boldsymbol M_k\in\mathbb R^{78}$ 为第 $k$ 张空间模板，$m$ 为峰值帧编号，$M$ 为训练峰值总数，$c_{m,k}$ 为 Pearson 空间相关，$a_m$ 为训练权重。每位受试者的总训练权重为 1，同一患者的 ON/OFF 各占 0.5，再分配给峰值帧。$Q$ 是加权拟合分数，相关平方使模板整体正负号不改变得分。

#### 第四步　使用动态规划逐帧解码

对留出扫描的每个连续有效块，联合最小化逐帧模板拟合误差与状态切换惩罚，得到该块的最优标签序列。

$$
\begin{aligned}
\boldsymbol z_B^{\,*}
&=\underset{\boldsymbol z_B\in\{1,2,3,4\}^{|B|}}{\arg\min}L_B(\boldsymbol z_B),\\
L_B(\boldsymbol z_B)
&=\sum_{t\in B}w_t(1-c_{t,z_t}^{\,2})
+\lambda\!\!\sum_{\substack{t\in B\\t-1\in B}}
\mathbf1(z_t\ne z_{t-1}),\\
w_t&=\frac{g_t^2}
{\displaystyle\frac{1}{F}\sum_{u\in\mathcal T_{\mathrm{valid}}}g_u^2},
\qquad\lambda=0.04.
\end{aligned}
$$

**符号：** $B$ 是连续有效时间块，$z_t\in\{1,2,3,4\}$ 是候选状态标签，$c_{t,z_t}$ 为该帧与所选模板的空间相关，$w_t$ 为本扫描 GFP 平方归一化权重，$F$ 是有效帧数。指示函数 $\mathbf1(\cdot)$ 在相邻标签不同时为 1；不同有效块之间不累计切换次数。

#### 第五步　五折模板统一 M1–M4 编号

将各折的四张模板与第 0 折的参考模板做一一匹配，以绝对空间相关总和最大的映射统一状态编号。

$$
\begin{aligned}
h_{k,j}&=\operatorname{corr}
(\boldsymbol M_k^{(\mathrm{fold})},\boldsymbol M_j^{(0)}),\\
\pi^*&=\underset{\pi\in\mathfrak S_4}{\arg\max}
\sum_{k=1}^{4}|h_{k,\pi(k)}|,\\
s_t&=\pi^*(z_t).
\end{aligned}
$$

**符号：** $\mathfrak S_4$ 为四个状态的一一排列集合，$\pi^*(k)$ 为本折状态 $k$ 对应的参考编号，$s_t$ 为统一后的状态标签。本研究复用已冻结的匹配及质量门槛，不重新训练或重新匹配。

#### 第六步　从标签序列提取时间动力学

把每个状态的相邻有效帧合并为连续段，缺帧和状态改变均构成分段边界，据此计算平均持续时间、占用率、出现率与转移概率。

$$
\begin{aligned}
D_k&=\frac{F_k\,\mathrm{TR}}{R_k}
&&\text{(平均持续时间，秒)},\\
C_k&=\frac{F_k}{F}
&&\text{(占用率)},\\
O_k&=\frac{R_k}{F\,\mathrm{TR}}
&&\text{(出现率，段/秒)},\\
C_k&=D_k\,O_k
&&\text{(同一窗口下的恒等式)},\\
P_{ij}&=\frac{N_{ij}}{\sum_{j'=1}^{4}N_{ij'}}
&&\text{(包含自循环的转移概率)}.
\end{aligned}
$$

**符号：** $F_k$ 为状态 $k$ 的有效帧数，$R_k$ 为其连续段数，$F=\sum_k F_k$ 为全部有效帧数，$N_{ij}$ 是同一连续有效块内从状态 $i$ 到状态 $j$ 的相邻标签对数。无可计算分母时对应指标记为未定义。若出现率显示为“段/分钟”，需使用 $60O_k$。

### 1.3 计算口径与表格读法

**差值怎么看。** 同一患者的影像差值按 ON 减 OFF 计算，负数表示 ON 时该指标较小；运动改善按 OFF 减 ON 计算，正数表示评分下降。原始 $P$ 为单项检验结果，$q$ 为同一预设检验家族中的 BH-FDR 校正值。BH4、BH20、BH36、BH80 的检验家族不同，不应混用。

$
q_{(i)}=\min\left\{1,\ \min_{j\ge i}\frac{m}{j}p_{(j)}\right\},
\qquad p_{(1)}\le\cdots\le p_{(m)}.
$

**符号：** $m$ 为预先规定的检验总数，$i$ 为升序排列位置。报告 $q<0.05$ 时，表示该项通过对应家族的 BH-FDR 校正。

**复核 A3 时用到的细节。** 每次扫描保留原有的 210 帧时间轴，仅分析有效帧。 [输入与滤波核查](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/2d66fb12b5883aa3a81f30c5cf9bd749d6ffaaad/V3_BOLD_Microstate_Method_Optimization/reports/input_and_filter_audit.md) · [冻结 A3 方法](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/2d66fb12b5883aa3a81f30c5cf9bd749d6ffaaad/V4_Microstate_Statistical_Significance/reports/Statistical_Methods.md) · [标签核验](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/58bb1ad27964150cfa5765018967f4604804222f/BOLD_Microstate_Behavior_ON_OFF/round4/transition/results/Transition_Run_Manifest.json)

- F1 和 N0 用于处理信号。每个连续有效段先去线性趋势和均值，各脑区再在扫描内做时间标准化。比较脑图形状时，每帧减去 78 区的平均值，再缩放到单位长度。
- G1 用于学习模板。每位受试者的总训练权重为 1，患者的 ON 和 OFF 各占 0.5，每次扫描再把自身权重均分给峰值帧。
- S1 用动态规划逐段求出第四步的最小代价序列，缺帧两侧分别标记。

---

## 二、结论一｜帕金森患者 OFF 状态下 M4 持续时间显著延长

### 方法与公式

先算每个人每种状态的平均持续时间，再比较 25 名 OFF 患者与 15 名健康对照。表中报告组均值之差，分布符合预定条件时用 Welch t 检验，其余情况用 Mann–Whitney U 检验。

$$
\Delta\bar D_k^{\,\mathrm{OFF-HC}}
=\bar D_{k,\mathrm{OFF}}-\bar D_{k,\mathrm{HC}}
$$

k`$ 是状态编号，两项 # STN-DBS 帕金森病 BOLD 微状态动力学研究阶段性报告

本研究用静息态 fMRI 比较同一批帕金森病患者在脑深部刺激开启（ON）和关闭（OFF）时的脑活动。**ON 时，M2 和 M4 每次连续出现的时间平均缩短了 2.23 秒和 3.07 秒。** 患者的运动总分也平均下降了 20.68 分，但微状态变化幅度与个人运动改善幅度的关联均未通过预设的多重比较校正。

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

HC 指健康对照。本队列有 15 名 HC 提供影像参照，WEiDA 原论文报告了 16 名。项目中的 HC 评分零值是描述性约定，原始运动评估记录待核实。脑—行为关联使用患者的 ON/OFF 配对历史评分。 [临床访视审计](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/58bb1ad27964150cfa5765018967f4604804222f/BOLD_Microstate_Behavior_ON_OFF/round4/audit/Clinical_Timing_Audit_Report.md) · [WEiDA 原论文](https://doi.org/10.1038/s41531-026-01354-3)

### 1.2 微状态怎么计算

**方法流程：** 将 BOLD 信号转换为 78 个脑区的时间序列，计算 GFP 峰值，使用五折折外训练生成四张空间模板，逐帧解码并统一状态编号，最后提取时间动力学指标。

M1–M4 是四种 78 维**空间模式**；每次扫描对每帧分配一个状态标签，标签随时间的变化才是微状态序列。空间模板整体反号不影响极性不敏感的匹配结果。

#### 第一步　提取 78 个 ROI 的 BOLD 时间序列

对预处理后的 BOLD 影像按 AAL78 图谱提取各 ROI 的体素均值，之后沿用冻结流程中的 0.01–0.08 Hz 信号口径、去趋势和标准化。

$$
x_{t,r}=\frac{1}{|V_r|}\sum_{v\in V_r}b_{t,v},
\qquad X=(x_{t,r})\in\mathbb{R}^{T\times78}
$$

**符号：** $t$ 是帧号，$r\in\{1,\ldots,78\}$ 是脑区编号，$V_r$ 是该脑区的体素集合，$b_{t,v}$ 为体素信号，$x_{t,r}$ 为 ROI 均值，$T$ 为扫描时间点数。TR 为 2.1 秒。此式表示 ROI 提取，不意味着重新滤波已滤波的体素图像。

#### 第二步　计算 GFP 并选择峰值帧

对每个 ROI 在有效连续段内去趋势、在扫描内按时间标准化为 $y_{t,r}$，计算一帧的空间标准差，仅选取严格高于前后相邻有效帧的局部峰用于训练。

$$
\begin{aligned}
\bar y_t&=\frac{1}{78}\sum_{r=1}^{78}y_{t,r},\\
g_t&=\sqrt{\frac{1}{78}\sum_{r=1}^{78}(y_{t,r}-\bar y_t)^2},\\
t\in\mathcal T_{\mathrm{peak}}
&\iff g_t>g_{t-1}\ \text{且}\ g_t>g_{t+1}.
\end{aligned}
$$

**符号：** $\bar y_t$ 是该帧的 ROI 空间均值，$g_t$ 为全局场功率（GFP），$\mathcal T_{\mathrm{peak}}$ 为峰值时间点集合。前后两帧必须属于同一连续有效段。

#### 第三步　从峰值帧训练四张空间模板

对每个峰值脑图进行空间去均值与 L2 归一化，以空间相关系数平方和 GFP 峰权重衡量模板拟合，并将同一患者的 ON/OFF 放在同一留出折。

$$
\begin{aligned}
\widetilde{\boldsymbol y}_t
&=\frac{\boldsymbol y_t-\bar y_t\boldsymbol 1}
{\|\boldsymbol y_t-\bar y_t\boldsymbol 1\|_2},\\
c_{m,k}&=\operatorname{corr}
(\widetilde{\boldsymbol y}_m,\boldsymbol M_k),\\
Q&=\frac{\displaystyle\sum_{m=1}^{M}a_m\max_{1\le k\le4}c_{m,k}^{\,2}}
{\displaystyle\sum_{m=1}^{M}a_m}.
\end{aligned}
$$

**符号：** $\boldsymbol M_k\in\mathbb R^{78}$ 为第 $k$ 张空间模板，$m$ 为峰值帧编号，$M$ 为训练峰值总数，$c_{m,k}$ 为 Pearson 空间相关，$a_m$ 为训练权重。每位受试者的总训练权重为 1，同一患者的 ON/OFF 各占 0.5，再分配给峰值帧。$Q$ 是加权拟合分数，相关平方使模板整体正负号不改变得分。

#### 第四步　使用动态规划逐帧解码

对留出扫描的每个连续有效块，联合最小化逐帧模板拟合误差与状态切换惩罚，得到该块的最优标签序列。

$$
\begin{aligned}
\boldsymbol z_B^{\,*}
&=\underset{\boldsymbol z_B\in\{1,2,3,4\}^{|B|}}{\arg\min}L_B(\boldsymbol z_B),\\
L_B(\boldsymbol z_B)
&=\sum_{t\in B}w_t(1-c_{t,z_t}^{\,2})
+\lambda\!\!\sum_{\substack{t\in B\\t-1\in B}}
\mathbf1(z_t\ne z_{t-1}),\\
w_t&=\frac{g_t^2}
{\displaystyle\frac{1}{F}\sum_{u\in\mathcal T_{\mathrm{valid}}}g_u^2},
\qquad\lambda=0.04.
\end{aligned}
$$

**符号：** $B$ 是连续有效时间块，$z_t\in\{1,2,3,4\}$ 是候选状态标签，$c_{t,z_t}$ 为该帧与所选模板的空间相关，$w_t$ 为本扫描 GFP 平方归一化权重，$F$ 是有效帧数。指示函数 $\mathbf1(\cdot)$ 在相邻标签不同时为 1；不同有效块之间不累计切换次数。

#### 第五步　五折模板统一 M1–M4 编号

将各折的四张模板与第 0 折的参考模板做一一匹配，以绝对空间相关总和最大的映射统一状态编号。

$$
\begin{aligned}
h_{k,j}&=\operatorname{corr}
(\boldsymbol M_k^{(\mathrm{fold})},\boldsymbol M_j^{(0)}),\\
\pi^*&=\underset{\pi\in\mathfrak S_4}{\arg\max}
\sum_{k=1}^{4}|h_{k,\pi(k)}|,\\
s_t&=\pi^*(z_t).
\end{aligned}
$$

**符号：** $\mathfrak S_4$ 为四个状态的一一排列集合，$\pi^*(k)$ 为本折状态 $k$ 对应的参考编号，$s_t$ 为统一后的状态标签。本研究复用已冻结的匹配及质量门槛，不重新训练或重新匹配。

#### 第六步　从标签序列提取时间动力学

把每个状态的相邻有效帧合并为连续段，缺帧和状态改变均构成分段边界，据此计算平均持续时间、占用率、出现率与转移概率。

$$
\begin{aligned}
D_k&=\frac{F_k\,\mathrm{TR}}{R_k}
&&\text{(平均持续时间，秒)},\\
C_k&=\frac{F_k}{F}
&&\text{(占用率)},\\
O_k&=\frac{R_k}{F\,\mathrm{TR}}
&&\text{(出现率，段/秒)},\\
C_k&=D_k\,O_k
&&\text{(同一窗口下的恒等式)},\\
P_{ij}&=\frac{N_{ij}}{\sum_{j'=1}^{4}N_{ij'}}
&&\text{(包含自循环的转移概率)}.
\end{aligned}
$$

**符号：** $F_k$ 为状态 $k$ 的有效帧数，$R_k$ 为其连续段数，$F=\sum_k F_k$ 为全部有效帧数，$N_{ij}$ 是同一连续有效块内从状态 $i$ 到状态 $j$ 的相邻标签对数。无可计算分母时对应指标记为未定义。若出现率显示为“段/分钟”，需使用 $60O_k$。

### 1.3 计算口径与表格读法

**差值怎么看。** 同一患者的影像差值按 ON 减 OFF 计算，负数表示 ON 时该指标较小；运动改善按 OFF 减 ON 计算，正数表示评分下降。原始 $P$ 为单项检验结果，$q$ 为同一预设检验家族中的 BH-FDR 校正值。BH4、BH20、BH36、BH80 的检验家族不同，不应混用。

$
q_{(i)}=\min\left\{1,\ \min_{j\ge i}\frac{m}{j}p_{(j)}\right\},
\qquad p_{(1)}\le\cdots\le p_{(m)}.
$

**符号：** $m$ 为预先规定的检验总数，$i$ 为升序排列位置。报告 $q<0.05$ 时，表示该项通过对应家族的 BH-FDR 校正。

**复核 A3 时用到的细节。** 每次扫描保留原有的 210 帧时间轴，仅分析有效帧。 [输入与滤波核查](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/2d66fb12b5883aa3a81f30c5cf9bd749d6ffaaad/V3_BOLD_Microstate_Method_Optimization/reports/input_and_filter_audit.md) · [冻结 A3 方法](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/2d66fb12b5883aa3a81f30c5cf9bd749d6ffaaad/V4_Microstate_Statistical_Significance/reports/Statistical_Methods.md) · [标签核验](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/58bb1ad27964150cfa5765018967f4604804222f/BOLD_Microstate_Behavior_ON_OFF/round4/transition/results/Transition_Run_Manifest.json)

- F1 和 N0 用于处理信号。每个连续有效段先去线性趋势和均值，各脑区再在扫描内做时间标准化。比较脑图形状时，每帧减去 78 区的平均值，再缩放到单位长度。
- G1 用于学习模板。每位受试者的总训练权重为 1，患者的 ON 和 OFF 各占 0.5，每次扫描再把自身权重均分给峰值帧。
- S1 用动态规划逐段求出第四步的最小代价序列，缺帧两侧分别标记。

---

## 二、结论一｜帕金森患者 OFF 状态下 M4 持续时间显著延长

### 方法与公式

先算每个人每种状态的平均持续时间，再比较 25 名 OFF 患者与 15 名健康对照。表中报告组均值之差，分布符合预定条件时用 Welch t 检验，其余情况用 Mann–Whitney U 检验。

$$
\Delta\bar D_k^{\,\mathrm{OFF-HC}}
=\bar D_{k,\mathrm{OFF}}-\bar D_{k,\mathrm{HC}}
$$

\bar D`$ 分别是 OFF 患者与 HC 的组内平均持续时间；差值单位为秒，正值表示 OFF 组持续时间更长。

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

### 解释

M4 在患者 OFF 条件下表现出更长的连续驻留，说明该空间状态的时间组织与健康对照不同。

这属于疾病相关的微状态时间特征，不代表 M4 必然是帕金森病特异性状态，也不能直接将其解释为运动抑制或某个功能网络的异常激活。

**与 WEiDA 的对应**

两种分析均发现了 OFF 患者与 HC 之间的脑状态动态异常，但 WEiDA 主要报告特定状态占比的异常，本研究的主要阳性指标是 M4 持续时间。

---

## 三、结论二｜ON 条件下 M2、M4 持续时间显著缩短

### 方法与公式

分别计算每名患者四种状态的 ON/OFF 持续时间差，再根据各态配对差值的分布使用双侧配对 t 检验或 Wilcoxon 符号秩检验，对四态一起做 BH 校正。

$$
\begin{aligned}
\Delta D_{p,k}&=D_{p,k}^{\mathrm{ON}}-D_{p,k}^{\mathrm{OFF}},\\
\overline{\Delta D}_k&=\frac{1}{n}\sum_{p=1}^{n}\Delta D_{p,k},
\qquad n=25.
\end{aligned}
$$

**符号**　$`p`$ 表示患者，$`k`$ 表示状态，两项 $`D`$ 是同一患者在 ON 和 OFF 时该状态的平均持续时间。$`\Delta D_{pk}`$ 是配对变化，负值表示 ON 时缩短。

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

### 解释

ON 条件与 M2、M4 的连续驻留特征变化有关。它说明特定 BOLD 空间模式的连续停留时间发生改变，脑功能改善与灵活性需要相应的测量证据。

**与 WEiDA 的对应**

两种方法均观察到 ON/OFF 条件下的脑状态时间动力学变化。但 WEiDA 未报告持续时间的显著正常化，因此本研究的 M2、M4 结果属于互补发现，而不是对该项指标的直接复现。

---

## 四、结论三｜ON 条件下 M4 持续时间向 HC 参照靠近

### 方法与公式

15 名健康对照的 M4 平均持续时间为 7.67 秒。对每名患者，分别算 ON 和 OFF 的 M4 持续时间与此均值相差多少秒，两个距离都取绝对值。

$$
\begin{aligned}
d_p^{\mathrm{OFF}}&=\left|D_{p,4}^{\mathrm{OFF}}-\bar D_{4,\mathrm{HC}}\right|,\\
d_p^{\mathrm{ON}}&=\left|D_{p,4}^{\mathrm{ON}}-\bar D_{4,\mathrm{HC}}\right|,\\
\Delta d_p&=d_p^{\mathrm{OFF}}-d_p^{\mathrm{ON}}.
\end{aligned}
$$

**符号**　$`D_{p4}`$ 是患者 $`p`$ 的 M4 平均持续时间，上标表示刺激条件，$`\bar{D}_{4,\mathrm{HC}}`$ 是健康对照的 M4 均值。每对竖线取距离的绝对值，$`\Delta d_p`$ 为正表示 ON 时更接近健康参照。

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

### 解释

M4 的疾病相关持续时间差异在 ON 条件下有所减小。

该方向与 WEiDA 部分动态指标向健康参照靠近的现象相似。此处估计量是单个持续时间指标与 HC 均值的绝对距离，统计等效性尚未判定。 [Round 2 健康参照报告](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/58bb1ad27964150cfa5765018967f4604804222f/BOLD_Microstate_Behavior_ON_OFF/round2/reports/ON_OFF_Round2_Report.md)

---

## 五、结论四｜ON/OFF 条件下整体微状态转换组织显著改变

### 方法与公式

在同一连续有效时间段内，对每一帧都记录紧接着的下一帧去了哪个状态，段末无下一帧时停止计数。四种起点各有四种去向，形成一张 4 行 4 列的表。以 M4 到 M1 为例，下一帧仍是 M4 的情况也计入分母。

$$
P_{ij}=\frac{N_{ij}}{\sum_{k=1}^{4}N_{ik}}
$$

**符号**　$`i`$ 是当前状态，$`j`$ 是下一帧的状态，$`N_{ij}`$ 数同一有效段内这样的相邻帧对。分母让 $`k`$ 遍历四个可能去向，包含仍停在 $`i`$ 的次数。$`P_{ij}`$ 是从 $`i`$ 出发下一帧到 $`j`$ 的概率。

对每名患者计算 12 条非对角路径的 ON−OFF 概率差，对**整条 12 维向量**做配对符号翻转，并在每次置换后重新计算固定迹收缩的 Wald 统计量。

$
\begin{aligned}
\boldsymbol\delta_p
&=\left(P_{p,ij}^{\mathrm{ON}}-P_{p,ij}^{\mathrm{OFF}}\right)_{i\ne j}
\in\mathbb R^{12},\\
\bar{\boldsymbol\delta}
&=\frac{1}{n}\sum_{p=1}^{n}\boldsymbol\delta_p,\\
\widehat\Sigma_{\alpha}
&=(1-\alpha)\widehat\Sigma+
\alpha\frac{\operatorname{tr}(\widehat\Sigma)}{12}I_{12},
\qquad\alpha=0.10,\\
W_{\mathrm{obs}}
&=n\,\bar{\boldsymbol\delta}^{\,\mathsf T}
\widehat\Sigma_{\alpha}^{-1}\bar{\boldsymbol\delta},
\qquad n=25,\\
p_{\mathrm{perm}}
&=\frac{1+\sum_{b=1}^{B}\mathbf1(W_b\ge W_{\mathrm{obs}})}{B+1},
\qquad B=10\,000.
\end{aligned}
$

**符号：** $\widehat\Sigma$ 为配对差向量的样本协方差矩阵，$I_{12}$ 为单位矩阵，$W_b$ 是第 $b$ 次**整人同号翻转**后重新估计协方差得到的平方 Wald 统计量。使用其右尾置换分布检验整体双侧变化。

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

### 解释

置换检验支持联合向量在 ON/OFF 条件间发生变化。各路径的方向、幅度和校正证据见 Round 4 路径报告。

**与 WEiDA 的对应**

两项研究均观察到神经调控条件相关的脑状态转换重组。WEiDA 主要定位了特定路径，本研究则获得了多维整体转移组织变化的统计证据。

---

## 六、结论五｜M4 的维持、进入和退出表现出方向性重组

### 方法与公式

当前帧是 M4 时，可以问两个不同的问题。第一个是下一帧有多大概率仍是 M4，第二个是已经离开 M4 时有多大概率去了 M1。两者的分母不同。

$$
P_{44}=\frac{N_{44}}{N_{41}+N_{42}+N_{43}+N_{44}}
$$

**符号**　$`N_{4j}`$ 是当前帧为 M4、下一帧为状态 $`j`$ 的次数。$`P_{44}`$ 是下一帧仍为 M4 的概率，离开 M4 的概率为 $`1-P_{44}`$。

$$
P_{41}^{\mathrm{exit}}=\frac{N_{41}}{N_{41}+N_{42}+N_{43}}
$$

**符号**　上标 $\mathrm{exit}$ 表示已经离开 M4，$P_{41}^{\mathrm{exit}}$ 是这些离开事件中下一帧为 M1 的比例。

$
P_{i4}=\frac{N_{i4}}{\sum_{j=1}^{4}N_{ij}},
\quad i\in\{1,2,3\},
\qquad P_{\mathrm{leave},4}=1-P_{44}.
$

进入 M4 的三条路径各自以 M1、M2、M3 的全部有效来源邻对为分母；离开概率与 M4 自循环概率严格互补。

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

### 解释

M4 自循环下降与连续驻留缩短来自同一标签序列。自循环与总离开概率在数学上互补。退出后最常见的组均值去向从 OFF 的 M2 变为 ON 的 M1。完整行分母和退出条件分母各有一个 36 项路径家族，两家族均无 BH 或 Holm 通过项。进入和退出方向保留为候选线索。 [M4 动力学与配对效应](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/58bb1ad27964150cfa5765018967f4604804222f/BOLD_Microstate_Behavior_ON_OFF/round5/reports/Round5_M4_Mechanistic_Report.md)

---

## 七、结论六｜M4 占用率降低主要由连续驻留时间缩短构成

### 方法与公式

占用率是该状态帧数占全部有效帧的比例，出现率是该状态的连续段数除以总有效时间。把时间都换算成秒，就能区分某种状态是每次停留变短，还是出现次数变少。

$$
C_k=\frac{F_k}{F}=D_k O_k,
\qquad O_k=\frac{R_k}{F\,\mathrm{TR}}\quad(\text{段/秒})
$$

O_k`$ 为段/秒，# STN-DBS 帕金森病 BOLD 微状态动力学研究阶段性报告

本研究用静息态 fMRI 比较同一批帕金森病患者在脑深部刺激开启（ON）和关闭（OFF）时的脑活动。**ON 时，M2 和 M4 每次连续出现的时间平均缩短了 2.23 秒和 3.07 秒。** 患者的运动总分也平均下降了 20.68 分，但微状态变化幅度与个人运动改善幅度的关联均未通过预设的多重比较校正。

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

HC 指健康对照。本队列有 15 名 HC 提供影像参照，WEiDA 原论文报告了 16 名。项目中的 HC 评分零值是描述性约定，原始运动评估记录待核实。脑—行为关联使用患者的 ON/OFF 配对历史评分。 [临床访视审计](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/58bb1ad27964150cfa5765018967f4604804222f/BOLD_Microstate_Behavior_ON_OFF/round4/audit/Clinical_Timing_Audit_Report.md) · [WEiDA 原论文](https://doi.org/10.1038/s41531-026-01354-3)

### 1.2 微状态怎么计算

**方法流程：** 将 BOLD 信号转换为 78 个脑区的时间序列，计算 GFP 峰值，使用五折折外训练生成四张空间模板，逐帧解码并统一状态编号，最后提取时间动力学指标。

M1–M4 是四种 78 维**空间模式**；每次扫描对每帧分配一个状态标签，标签随时间的变化才是微状态序列。空间模板整体反号不影响极性不敏感的匹配结果。

#### 第一步　提取 78 个 ROI 的 BOLD 时间序列

对预处理后的 BOLD 影像按 AAL78 图谱提取各 ROI 的体素均值，之后沿用冻结流程中的 0.01–0.08 Hz 信号口径、去趋势和标准化。

$$
x_{t,r}=\frac{1}{|V_r|}\sum_{v\in V_r}b_{t,v},
\qquad X=(x_{t,r})\in\mathbb{R}^{T\times78}
$$

**符号：** $t$ 是帧号，$r\in\{1,\ldots,78\}$ 是脑区编号，$V_r$ 是该脑区的体素集合，$b_{t,v}$ 为体素信号，$x_{t,r}$ 为 ROI 均值，$T$ 为扫描时间点数。TR 为 2.1 秒。此式表示 ROI 提取，不意味着重新滤波已滤波的体素图像。

#### 第二步　计算 GFP 并选择峰值帧

对每个 ROI 在有效连续段内去趋势、在扫描内按时间标准化为 $y_{t,r}$，计算一帧的空间标准差，仅选取严格高于前后相邻有效帧的局部峰用于训练。

$$
\begin{aligned}
\bar y_t&=\frac{1}{78}\sum_{r=1}^{78}y_{t,r},\\
g_t&=\sqrt{\frac{1}{78}\sum_{r=1}^{78}(y_{t,r}-\bar y_t)^2},\\
t\in\mathcal T_{\mathrm{peak}}
&\iff g_t>g_{t-1}\ \text{且}\ g_t>g_{t+1}.
\end{aligned}
$$

**符号：** $\bar y_t$ 是该帧的 ROI 空间均值，$g_t$ 为全局场功率（GFP），$\mathcal T_{\mathrm{peak}}$ 为峰值时间点集合。前后两帧必须属于同一连续有效段。

#### 第三步　从峰值帧训练四张空间模板

对每个峰值脑图进行空间去均值与 L2 归一化，以空间相关系数平方和 GFP 峰权重衡量模板拟合，并将同一患者的 ON/OFF 放在同一留出折。

$$
\begin{aligned}
\widetilde{\boldsymbol y}_t
&=\frac{\boldsymbol y_t-\bar y_t\boldsymbol 1}
{\|\boldsymbol y_t-\bar y_t\boldsymbol 1\|_2},\\
c_{m,k}&=\operatorname{corr}
(\widetilde{\boldsymbol y}_m,\boldsymbol M_k),\\
Q&=\frac{\displaystyle\sum_{m=1}^{M}a_m\max_{1\le k\le4}c_{m,k}^{\,2}}
{\displaystyle\sum_{m=1}^{M}a_m}.
\end{aligned}
$$

**符号：** $\boldsymbol M_k\in\mathbb R^{78}$ 为第 $k$ 张空间模板，$m$ 为峰值帧编号，$M$ 为训练峰值总数，$c_{m,k}$ 为 Pearson 空间相关，$a_m$ 为训练权重。每位受试者的总训练权重为 1，同一患者的 ON/OFF 各占 0.5，再分配给峰值帧。$Q$ 是加权拟合分数，相关平方使模板整体正负号不改变得分。

#### 第四步　使用动态规划逐帧解码

对留出扫描的每个连续有效块，联合最小化逐帧模板拟合误差与状态切换惩罚，得到该块的最优标签序列。

$$
\begin{aligned}
\boldsymbol z_B^{\,*}
&=\underset{\boldsymbol z_B\in\{1,2,3,4\}^{|B|}}{\arg\min}L_B(\boldsymbol z_B),\\
L_B(\boldsymbol z_B)
&=\sum_{t\in B}w_t(1-c_{t,z_t}^{\,2})
+\lambda\!\!\sum_{\substack{t\in B\\t-1\in B}}
\mathbf1(z_t\ne z_{t-1}),\\
w_t&=\frac{g_t^2}
{\displaystyle\frac{1}{F}\sum_{u\in\mathcal T_{\mathrm{valid}}}g_u^2},
\qquad\lambda=0.04.
\end{aligned}
$$

**符号：** $B$ 是连续有效时间块，$z_t\in\{1,2,3,4\}$ 是候选状态标签，$c_{t,z_t}$ 为该帧与所选模板的空间相关，$w_t$ 为本扫描 GFP 平方归一化权重，$F$ 是有效帧数。指示函数 $\mathbf1(\cdot)$ 在相邻标签不同时为 1；不同有效块之间不累计切换次数。

#### 第五步　五折模板统一 M1–M4 编号

将各折的四张模板与第 0 折的参考模板做一一匹配，以绝对空间相关总和最大的映射统一状态编号。

$$
\begin{aligned}
h_{k,j}&=\operatorname{corr}
(\boldsymbol M_k^{(\mathrm{fold})},\boldsymbol M_j^{(0)}),\\
\pi^*&=\underset{\pi\in\mathfrak S_4}{\arg\max}
\sum_{k=1}^{4}|h_{k,\pi(k)}|,\\
s_t&=\pi^*(z_t).
\end{aligned}
$$

**符号：** $\mathfrak S_4$ 为四个状态的一一排列集合，$\pi^*(k)$ 为本折状态 $k$ 对应的参考编号，$s_t$ 为统一后的状态标签。本研究复用已冻结的匹配及质量门槛，不重新训练或重新匹配。

#### 第六步　从标签序列提取时间动力学

把每个状态的相邻有效帧合并为连续段，缺帧和状态改变均构成分段边界，据此计算平均持续时间、占用率、出现率与转移概率。

$$
\begin{aligned}
D_k&=\frac{F_k\,\mathrm{TR}}{R_k}
&&\text{(平均持续时间，秒)},\\
C_k&=\frac{F_k}{F}
&&\text{(占用率)},\\
O_k&=\frac{R_k}{F\,\mathrm{TR}}
&&\text{(出现率，段/秒)},\\
C_k&=D_k\,O_k
&&\text{(同一窗口下的恒等式)},\\
P_{ij}&=\frac{N_{ij}}{\sum_{j'=1}^{4}N_{ij'}}
&&\text{(包含自循环的转移概率)}.
\end{aligned}
$$

**符号：** $F_k$ 为状态 $k$ 的有效帧数，$R_k$ 为其连续段数，$F=\sum_k F_k$ 为全部有效帧数，$N_{ij}$ 是同一连续有效块内从状态 $i$ 到状态 $j$ 的相邻标签对数。无可计算分母时对应指标记为未定义。若出现率显示为“段/分钟”，需使用 $60O_k$。

### 1.3 计算口径与表格读法

**差值怎么看。** 同一患者的影像差值按 ON 减 OFF 计算，负数表示 ON 时该指标较小；运动改善按 OFF 减 ON 计算，正数表示评分下降。原始 $P$ 为单项检验结果，$q$ 为同一预设检验家族中的 BH-FDR 校正值。BH4、BH20、BH36、BH80 的检验家族不同，不应混用。

$
q_{(i)}=\min\left\{1,\ \min_{j\ge i}\frac{m}{j}p_{(j)}\right\},
\qquad p_{(1)}\le\cdots\le p_{(m)}.
$

**符号：** $m$ 为预先规定的检验总数，$i$ 为升序排列位置。报告 $q<0.05$ 时，表示该项通过对应家族的 BH-FDR 校正。

**复核 A3 时用到的细节。** 每次扫描保留原有的 210 帧时间轴，仅分析有效帧。 [输入与滤波核查](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/2d66fb12b5883aa3a81f30c5cf9bd749d6ffaaad/V3_BOLD_Microstate_Method_Optimization/reports/input_and_filter_audit.md) · [冻结 A3 方法](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/2d66fb12b5883aa3a81f30c5cf9bd749d6ffaaad/V4_Microstate_Statistical_Significance/reports/Statistical_Methods.md) · [标签核验](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/58bb1ad27964150cfa5765018967f4604804222f/BOLD_Microstate_Behavior_ON_OFF/round4/transition/results/Transition_Run_Manifest.json)

- F1 和 N0 用于处理信号。每个连续有效段先去线性趋势和均值，各脑区再在扫描内做时间标准化。比较脑图形状时，每帧减去 78 区的平均值，再缩放到单位长度。
- G1 用于学习模板。每位受试者的总训练权重为 1，患者的 ON 和 OFF 各占 0.5，每次扫描再把自身权重均分给峰值帧。
- S1 用动态规划逐段求出第四步的最小代价序列，缺帧两侧分别标记。

---

## 二、结论一｜帕金森患者 OFF 状态下 M4 持续时间显著延长

### 方法与公式

先算每个人每种状态的平均持续时间，再比较 25 名 OFF 患者与 15 名健康对照。表中报告组均值之差，分布符合预定条件时用 Welch t 检验，其余情况用 Mann–Whitney U 检验。

$$
\Delta\bar D_k^{\,\mathrm{OFF-HC}}
=\bar D_{k,\mathrm{OFF}}-\bar D_{k,\mathrm{HC}}
$$

**符号**　# STN-DBS 帕金森病 BOLD 微状态动力学研究阶段性报告

本研究用静息态 fMRI 比较同一批帕金森病患者在脑深部刺激开启（ON）和关闭（OFF）时的脑活动。**ON 时，M2 和 M4 每次连续出现的时间平均缩短了 2.23 秒和 3.07 秒。** 患者的运动总分也平均下降了 20.68 分，但微状态变化幅度与个人运动改善幅度的关联均未通过预设的多重比较校正。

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

HC 指健康对照。本队列有 15 名 HC 提供影像参照，WEiDA 原论文报告了 16 名。项目中的 HC 评分零值是描述性约定，原始运动评估记录待核实。脑—行为关联使用患者的 ON/OFF 配对历史评分。 [临床访视审计](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/58bb1ad27964150cfa5765018967f4604804222f/BOLD_Microstate_Behavior_ON_OFF/round4/audit/Clinical_Timing_Audit_Report.md) · [WEiDA 原论文](https://doi.org/10.1038/s41531-026-01354-3)

### 1.2 微状态怎么计算

**方法流程：** 将 BOLD 信号转换为 78 个脑区的时间序列，计算 GFP 峰值，使用五折折外训练生成四张空间模板，逐帧解码并统一状态编号，最后提取时间动力学指标。

M1–M4 是四种 78 维**空间模式**；每次扫描对每帧分配一个状态标签，标签随时间的变化才是微状态序列。空间模板整体反号不影响极性不敏感的匹配结果。

#### 第一步　提取 78 个 ROI 的 BOLD 时间序列

对预处理后的 BOLD 影像按 AAL78 图谱提取各 ROI 的体素均值，之后沿用冻结流程中的 0.01–0.08 Hz 信号口径、去趋势和标准化。

$$
x_{t,r}=\frac{1}{|V_r|}\sum_{v\in V_r}b_{t,v},
\qquad X=(x_{t,r})\in\mathbb{R}^{T\times78}
$$

**符号：** $t$ 是帧号，$r\in\{1,\ldots,78\}$ 是脑区编号，$V_r$ 是该脑区的体素集合，$b_{t,v}$ 为体素信号，$x_{t,r}$ 为 ROI 均值，$T$ 为扫描时间点数。TR 为 2.1 秒。此式表示 ROI 提取，不意味着重新滤波已滤波的体素图像。

#### 第二步　计算 GFP 并选择峰值帧

对每个 ROI 在有效连续段内去趋势、在扫描内按时间标准化为 $y_{t,r}$，计算一帧的空间标准差，仅选取严格高于前后相邻有效帧的局部峰用于训练。

$$
\begin{aligned}
\bar y_t&=\frac{1}{78}\sum_{r=1}^{78}y_{t,r},\\
g_t&=\sqrt{\frac{1}{78}\sum_{r=1}^{78}(y_{t,r}-\bar y_t)^2},\\
t\in\mathcal T_{\mathrm{peak}}
&\iff g_t>g_{t-1}\ \text{且}\ g_t>g_{t+1}.
\end{aligned}
$$

**符号：** $\bar y_t$ 是该帧的 ROI 空间均值，$g_t$ 为全局场功率（GFP），$\mathcal T_{\mathrm{peak}}$ 为峰值时间点集合。前后两帧必须属于同一连续有效段。

#### 第三步　从峰值帧训练四张空间模板

对每个峰值脑图进行空间去均值与 L2 归一化，以空间相关系数平方和 GFP 峰权重衡量模板拟合，并将同一患者的 ON/OFF 放在同一留出折。

$$
\begin{aligned}
\widetilde{\boldsymbol y}_t
&=\frac{\boldsymbol y_t-\bar y_t\boldsymbol 1}
{\|\boldsymbol y_t-\bar y_t\boldsymbol 1\|_2},\\
c_{m,k}&=\operatorname{corr}
(\widetilde{\boldsymbol y}_m,\boldsymbol M_k),\\
Q&=\frac{\displaystyle\sum_{m=1}^{M}a_m\max_{1\le k\le4}c_{m,k}^{\,2}}
{\displaystyle\sum_{m=1}^{M}a_m}.
\end{aligned}
$$

**符号：** $\boldsymbol M_k\in\mathbb R^{78}$ 为第 $k$ 张空间模板，$m$ 为峰值帧编号，$M$ 为训练峰值总数，$c_{m,k}$ 为 Pearson 空间相关，$a_m$ 为训练权重。每位受试者的总训练权重为 1，同一患者的 ON/OFF 各占 0.5，再分配给峰值帧。$Q$ 是加权拟合分数，相关平方使模板整体正负号不改变得分。

#### 第四步　使用动态规划逐帧解码

对留出扫描的每个连续有效块，联合最小化逐帧模板拟合误差与状态切换惩罚，得到该块的最优标签序列。

$$
\begin{aligned}
\boldsymbol z_B^{\,*}
&=\underset{\boldsymbol z_B\in\{1,2,3,4\}^{|B|}}{\arg\min}L_B(\boldsymbol z_B),\\
L_B(\boldsymbol z_B)
&=\sum_{t\in B}w_t(1-c_{t,z_t}^{\,2})
+\lambda\!\!\sum_{\substack{t\in B\\t-1\in B}}
\mathbf1(z_t\ne z_{t-1}),\\
w_t&=\frac{g_t^2}
{\displaystyle\frac{1}{F}\sum_{u\in\mathcal T_{\mathrm{valid}}}g_u^2},
\qquad\lambda=0.04.
\end{aligned}
$$

**符号：** $B$ 是连续有效时间块，$z_t\in\{1,2,3,4\}$ 是候选状态标签，$c_{t,z_t}$ 为该帧与所选模板的空间相关，$w_t$ 为本扫描 GFP 平方归一化权重，$F$ 是有效帧数。指示函数 $\mathbf1(\cdot)$ 在相邻标签不同时为 1；不同有效块之间不累计切换次数。

#### 第五步　五折模板统一 M1–M4 编号

将各折的四张模板与第 0 折的参考模板做一一匹配，以绝对空间相关总和最大的映射统一状态编号。

$$
\begin{aligned}
h_{k,j}&=\operatorname{corr}
(\boldsymbol M_k^{(\mathrm{fold})},\boldsymbol M_j^{(0)}),\\
\pi^*&=\underset{\pi\in\mathfrak S_4}{\arg\max}
\sum_{k=1}^{4}|h_{k,\pi(k)}|,\\
s_t&=\pi^*(z_t).
\end{aligned}
$$

**符号：** $\mathfrak S_4$ 为四个状态的一一排列集合，$\pi^*(k)$ 为本折状态 $k$ 对应的参考编号，$s_t$ 为统一后的状态标签。本研究复用已冻结的匹配及质量门槛，不重新训练或重新匹配。

#### 第六步　从标签序列提取时间动力学

把每个状态的相邻有效帧合并为连续段，缺帧和状态改变均构成分段边界，据此计算平均持续时间、占用率、出现率与转移概率。

$$
\begin{aligned}
D_k&=\frac{F_k\,\mathrm{TR}}{R_k}
&&\text{(平均持续时间，秒)},\\
C_k&=\frac{F_k}{F}
&&\text{(占用率)},\\
O_k&=\frac{R_k}{F\,\mathrm{TR}}
&&\text{(出现率，段/秒)},\\
C_k&=D_k\,O_k
&&\text{(同一窗口下的恒等式)},\\
P_{ij}&=\frac{N_{ij}}{\sum_{j'=1}^{4}N_{ij'}}
&&\text{(包含自循环的转移概率)}.
\end{aligned}
$$

**符号：** $F_k$ 为状态 $k$ 的有效帧数，$R_k$ 为其连续段数，$F=\sum_k F_k$ 为全部有效帧数，$N_{ij}$ 是同一连续有效块内从状态 $i$ 到状态 $j$ 的相邻标签对数。无可计算分母时对应指标记为未定义。若出现率显示为“段/分钟”，需使用 $60O_k$。

### 1.3 计算口径与表格读法

**差值怎么看。** 同一患者的影像差值按 ON 减 OFF 计算，负数表示 ON 时该指标较小；运动改善按 OFF 减 ON 计算，正数表示评分下降。原始 $P$ 为单项检验结果，$q$ 为同一预设检验家族中的 BH-FDR 校正值。BH4、BH20、BH36、BH80 的检验家族不同，不应混用。

$
q_{(i)}=\min\left\{1,\ \min_{j\ge i}\frac{m}{j}p_{(j)}\right\},
\qquad p_{(1)}\le\cdots\le p_{(m)}.
$

**符号：** $m$ 为预先规定的检验总数，$i$ 为升序排列位置。报告 $q<0.05$ 时，表示该项通过对应家族的 BH-FDR 校正。

**复核 A3 时用到的细节。** 每次扫描保留原有的 210 帧时间轴，仅分析有效帧。 [输入与滤波核查](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/2d66fb12b5883aa3a81f30c5cf9bd749d6ffaaad/V3_BOLD_Microstate_Method_Optimization/reports/input_and_filter_audit.md) · [冻结 A3 方法](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/2d66fb12b5883aa3a81f30c5cf9bd749d6ffaaad/V4_Microstate_Statistical_Significance/reports/Statistical_Methods.md) · [标签核验](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/58bb1ad27964150cfa5765018967f4604804222f/BOLD_Microstate_Behavior_ON_OFF/round4/transition/results/Transition_Run_Manifest.json)

- F1 和 N0 用于处理信号。每个连续有效段先去线性趋势和均值，各脑区再在扫描内做时间标准化。比较脑图形状时，每帧减去 78 区的平均值，再缩放到单位长度。
- G1 用于学习模板。每位受试者的总训练权重为 1，患者的 ON 和 OFF 各占 0.5，每次扫描再把自身权重均分给峰值帧。
- S1 用动态规划逐段求出第四步的最小代价序列，缺帧两侧分别标记。

---

## 二、结论一｜帕金森患者 OFF 状态下 M4 持续时间显著延长

### 方法与公式

先算每个人每种状态的平均持续时间，再比较 25 名 OFF 患者与 15 名健康对照。表中报告组均值之差，分布符合预定条件时用 Welch t 检验，其余情况用 Mann–Whitney U 检验。

$$
\Delta\bar D_k^{\,\mathrm{OFF-HC}}
=\bar D_{k,\mathrm{OFF}}-\bar D_{k,\mathrm{HC}}
$$

k`$ 是状态编号，两项 # STN-DBS 帕金森病 BOLD 微状态动力学研究阶段性报告

本研究用静息态 fMRI 比较同一批帕金森病患者在脑深部刺激开启（ON）和关闭（OFF）时的脑活动。**ON 时，M2 和 M4 每次连续出现的时间平均缩短了 2.23 秒和 3.07 秒。** 患者的运动总分也平均下降了 20.68 分，但微状态变化幅度与个人运动改善幅度的关联均未通过预设的多重比较校正。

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

HC 指健康对照。本队列有 15 名 HC 提供影像参照，WEiDA 原论文报告了 16 名。项目中的 HC 评分零值是描述性约定，原始运动评估记录待核实。脑—行为关联使用患者的 ON/OFF 配对历史评分。 [临床访视审计](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/58bb1ad27964150cfa5765018967f4604804222f/BOLD_Microstate_Behavior_ON_OFF/round4/audit/Clinical_Timing_Audit_Report.md) · [WEiDA 原论文](https://doi.org/10.1038/s41531-026-01354-3)

### 1.2 微状态怎么计算

**方法流程：** 将 BOLD 信号转换为 78 个脑区的时间序列，计算 GFP 峰值，使用五折折外训练生成四张空间模板，逐帧解码并统一状态编号，最后提取时间动力学指标。

M1–M4 是四种 78 维**空间模式**；每次扫描对每帧分配一个状态标签，标签随时间的变化才是微状态序列。空间模板整体反号不影响极性不敏感的匹配结果。

#### 第一步　提取 78 个 ROI 的 BOLD 时间序列

对预处理后的 BOLD 影像按 AAL78 图谱提取各 ROI 的体素均值，之后沿用冻结流程中的 0.01–0.08 Hz 信号口径、去趋势和标准化。

$$
x_{t,r}=\frac{1}{|V_r|}\sum_{v\in V_r}b_{t,v},
\qquad X=(x_{t,r})\in\mathbb{R}^{T\times78}
$$

**符号：** $t$ 是帧号，$r\in\{1,\ldots,78\}$ 是脑区编号，$V_r$ 是该脑区的体素集合，$b_{t,v}$ 为体素信号，$x_{t,r}$ 为 ROI 均值，$T$ 为扫描时间点数。TR 为 2.1 秒。此式表示 ROI 提取，不意味着重新滤波已滤波的体素图像。

#### 第二步　计算 GFP 并选择峰值帧

对每个 ROI 在有效连续段内去趋势、在扫描内按时间标准化为 $y_{t,r}$，计算一帧的空间标准差，仅选取严格高于前后相邻有效帧的局部峰用于训练。

$$
\begin{aligned}
\bar y_t&=\frac{1}{78}\sum_{r=1}^{78}y_{t,r},\\
g_t&=\sqrt{\frac{1}{78}\sum_{r=1}^{78}(y_{t,r}-\bar y_t)^2},\\
t\in\mathcal T_{\mathrm{peak}}
&\iff g_t>g_{t-1}\ \text{且}\ g_t>g_{t+1}.
\end{aligned}
$$

**符号：** $\bar y_t$ 是该帧的 ROI 空间均值，$g_t$ 为全局场功率（GFP），$\mathcal T_{\mathrm{peak}}$ 为峰值时间点集合。前后两帧必须属于同一连续有效段。

#### 第三步　从峰值帧训练四张空间模板

对每个峰值脑图进行空间去均值与 L2 归一化，以空间相关系数平方和 GFP 峰权重衡量模板拟合，并将同一患者的 ON/OFF 放在同一留出折。

$$
\begin{aligned}
\widetilde{\boldsymbol y}_t
&=\frac{\boldsymbol y_t-\bar y_t\boldsymbol 1}
{\|\boldsymbol y_t-\bar y_t\boldsymbol 1\|_2},\\
c_{m,k}&=\operatorname{corr}
(\widetilde{\boldsymbol y}_m,\boldsymbol M_k),\\
Q&=\frac{\displaystyle\sum_{m=1}^{M}a_m\max_{1\le k\le4}c_{m,k}^{\,2}}
{\displaystyle\sum_{m=1}^{M}a_m}.
\end{aligned}
$$

**符号：** $\boldsymbol M_k\in\mathbb R^{78}$ 为第 $k$ 张空间模板，$m$ 为峰值帧编号，$M$ 为训练峰值总数，$c_{m,k}$ 为 Pearson 空间相关，$a_m$ 为训练权重。每位受试者的总训练权重为 1，同一患者的 ON/OFF 各占 0.5，再分配给峰值帧。$Q$ 是加权拟合分数，相关平方使模板整体正负号不改变得分。

#### 第四步　使用动态规划逐帧解码

对留出扫描的每个连续有效块，联合最小化逐帧模板拟合误差与状态切换惩罚，得到该块的最优标签序列。

$$
\begin{aligned}
\boldsymbol z_B^{\,*}
&=\underset{\boldsymbol z_B\in\{1,2,3,4\}^{|B|}}{\arg\min}L_B(\boldsymbol z_B),\\
L_B(\boldsymbol z_B)
&=\sum_{t\in B}w_t(1-c_{t,z_t}^{\,2})
+\lambda\!\!\sum_{\substack{t\in B\\t-1\in B}}
\mathbf1(z_t\ne z_{t-1}),\\
w_t&=\frac{g_t^2}
{\displaystyle\frac{1}{F}\sum_{u\in\mathcal T_{\mathrm{valid}}}g_u^2},
\qquad\lambda=0.04.
\end{aligned}
$$

**符号：** $B$ 是连续有效时间块，$z_t\in\{1,2,3,4\}$ 是候选状态标签，$c_{t,z_t}$ 为该帧与所选模板的空间相关，$w_t$ 为本扫描 GFP 平方归一化权重，$F$ 是有效帧数。指示函数 $\mathbf1(\cdot)$ 在相邻标签不同时为 1；不同有效块之间不累计切换次数。

#### 第五步　五折模板统一 M1–M4 编号

将各折的四张模板与第 0 折的参考模板做一一匹配，以绝对空间相关总和最大的映射统一状态编号。

$$
\begin{aligned}
h_{k,j}&=\operatorname{corr}
(\boldsymbol M_k^{(\mathrm{fold})},\boldsymbol M_j^{(0)}),\\
\pi^*&=\underset{\pi\in\mathfrak S_4}{\arg\max}
\sum_{k=1}^{4}|h_{k,\pi(k)}|,\\
s_t&=\pi^*(z_t).
\end{aligned}
$$

**符号：** $\mathfrak S_4$ 为四个状态的一一排列集合，$\pi^*(k)$ 为本折状态 $k$ 对应的参考编号，$s_t$ 为统一后的状态标签。本研究复用已冻结的匹配及质量门槛，不重新训练或重新匹配。

#### 第六步　从标签序列提取时间动力学

把每个状态的相邻有效帧合并为连续段，缺帧和状态改变均构成分段边界，据此计算平均持续时间、占用率、出现率与转移概率。

$$
\begin{aligned}
D_k&=\frac{F_k\,\mathrm{TR}}{R_k}
&&\text{(平均持续时间，秒)},\\
C_k&=\frac{F_k}{F}
&&\text{(占用率)},\\
O_k&=\frac{R_k}{F\,\mathrm{TR}}
&&\text{(出现率，段/秒)},\\
C_k&=D_k\,O_k
&&\text{(同一窗口下的恒等式)},\\
P_{ij}&=\frac{N_{ij}}{\sum_{j'=1}^{4}N_{ij'}}
&&\text{(包含自循环的转移概率)}.
\end{aligned}
$$

**符号：** $F_k$ 为状态 $k$ 的有效帧数，$R_k$ 为其连续段数，$F=\sum_k F_k$ 为全部有效帧数，$N_{ij}$ 是同一连续有效块内从状态 $i$ 到状态 $j$ 的相邻标签对数。无可计算分母时对应指标记为未定义。若出现率显示为“段/分钟”，需使用 $60O_k$。

### 1.3 计算口径与表格读法

**差值怎么看。** 同一患者的影像差值按 ON 减 OFF 计算，负数表示 ON 时该指标较小；运动改善按 OFF 减 ON 计算，正数表示评分下降。原始 $P$ 为单项检验结果，$q$ 为同一预设检验家族中的 BH-FDR 校正值。BH4、BH20、BH36、BH80 的检验家族不同，不应混用。

$
q_{(i)}=\min\left\{1,\ \min_{j\ge i}\frac{m}{j}p_{(j)}\right\},
\qquad p_{(1)}\le\cdots\le p_{(m)}.
$

**符号：** $m$ 为预先规定的检验总数，$i$ 为升序排列位置。报告 $q<0.05$ 时，表示该项通过对应家族的 BH-FDR 校正。

**复核 A3 时用到的细节。** 每次扫描保留原有的 210 帧时间轴，仅分析有效帧。 [输入与滤波核查](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/2d66fb12b5883aa3a81f30c5cf9bd749d6ffaaad/V3_BOLD_Microstate_Method_Optimization/reports/input_and_filter_audit.md) · [冻结 A3 方法](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/2d66fb12b5883aa3a81f30c5cf9bd749d6ffaaad/V4_Microstate_Statistical_Significance/reports/Statistical_Methods.md) · [标签核验](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/58bb1ad27964150cfa5765018967f4604804222f/BOLD_Microstate_Behavior_ON_OFF/round4/transition/results/Transition_Run_Manifest.json)

- F1 和 N0 用于处理信号。每个连续有效段先去线性趋势和均值，各脑区再在扫描内做时间标准化。比较脑图形状时，每帧减去 78 区的平均值，再缩放到单位长度。
- G1 用于学习模板。每位受试者的总训练权重为 1，患者的 ON 和 OFF 各占 0.5，每次扫描再把自身权重均分给峰值帧。
- S1 用动态规划逐段求出第四步的最小代价序列，缺帧两侧分别标记。

---

## 二、结论一｜帕金森患者 OFF 状态下 M4 持续时间显著延长

### 方法与公式

先算每个人每种状态的平均持续时间，再比较 25 名 OFF 患者与 15 名健康对照。表中报告组均值之差，分布符合预定条件时用 Welch t 检验，其余情况用 Mann–Whitney U 检验。

$$
\Delta\bar D_k^{\,\mathrm{OFF-HC}}
=\bar D_{k,\mathrm{OFF}}-\bar D_{k,\mathrm{HC}}
$$

\bar D`$ 分别是 OFF 患者与 HC 的组内平均持续时间；差值单位为秒，正值表示 OFF 组持续时间更长。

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

### 解释

M4 在患者 OFF 条件下表现出更长的连续驻留，说明该空间状态的时间组织与健康对照不同。

这属于疾病相关的微状态时间特征，不代表 M4 必然是帕金森病特异性状态，也不能直接将其解释为运动抑制或某个功能网络的异常激活。

**与 WEiDA 的对应**

两种分析均发现了 OFF 患者与 HC 之间的脑状态动态异常，但 WEiDA 主要报告特定状态占比的异常，本研究的主要阳性指标是 M4 持续时间。

---

## 三、结论二｜ON 条件下 M2、M4 持续时间显著缩短

### 方法与公式

分别计算每名患者四种状态的 ON/OFF 持续时间差，再根据各态配对差值的分布使用双侧配对 t 检验或 Wilcoxon 符号秩检验，对四态一起做 BH 校正。

$$
\begin{aligned}
\Delta D_{p,k}&=D_{p,k}^{\mathrm{ON}}-D_{p,k}^{\mathrm{OFF}},\\
\overline{\Delta D}_k&=\frac{1}{n}\sum_{p=1}^{n}\Delta D_{p,k},
\qquad n=25.
\end{aligned}
$$

**符号**　$`p`$ 表示患者，$`k`$ 表示状态，两项 $`D`$ 是同一患者在 ON 和 OFF 时该状态的平均持续时间。$`\Delta D_{pk}`$ 是配对变化，负值表示 ON 时缩短。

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

### 解释

ON 条件与 M2、M4 的连续驻留特征变化有关。它说明特定 BOLD 空间模式的连续停留时间发生改变，脑功能改善与灵活性需要相应的测量证据。

**与 WEiDA 的对应**

两种方法均观察到 ON/OFF 条件下的脑状态时间动力学变化。但 WEiDA 未报告持续时间的显著正常化，因此本研究的 M2、M4 结果属于互补发现，而不是对该项指标的直接复现。

---

## 四、结论三｜ON 条件下 M4 持续时间向 HC 参照靠近

### 方法与公式

15 名健康对照的 M4 平均持续时间为 7.67 秒。对每名患者，分别算 ON 和 OFF 的 M4 持续时间与此均值相差多少秒，两个距离都取绝对值。

$$
\begin{aligned}
d_p^{\mathrm{OFF}}&=\left|D_{p,4}^{\mathrm{OFF}}-\bar D_{4,\mathrm{HC}}\right|,\\
d_p^{\mathrm{ON}}&=\left|D_{p,4}^{\mathrm{ON}}-\bar D_{4,\mathrm{HC}}\right|,\\
\Delta d_p&=d_p^{\mathrm{OFF}}-d_p^{\mathrm{ON}}.
\end{aligned}
$$

**符号**　$`D_{p4}`$ 是患者 $`p`$ 的 M4 平均持续时间，上标表示刺激条件，$`\bar{D}_{4,\mathrm{HC}}`$ 是健康对照的 M4 均值。每对竖线取距离的绝对值，$`\Delta d_p`$ 为正表示 ON 时更接近健康参照。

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

### 解释

M4 的疾病相关持续时间差异在 ON 条件下有所减小。

该方向与 WEiDA 部分动态指标向健康参照靠近的现象相似。此处估计量是单个持续时间指标与 HC 均值的绝对距离，统计等效性尚未判定。 [Round 2 健康参照报告](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/58bb1ad27964150cfa5765018967f4604804222f/BOLD_Microstate_Behavior_ON_OFF/round2/reports/ON_OFF_Round2_Report.md)

---

## 五、结论四｜ON/OFF 条件下整体微状态转换组织显著改变

### 方法与公式

在同一连续有效时间段内，对每一帧都记录紧接着的下一帧去了哪个状态，段末无下一帧时停止计数。四种起点各有四种去向，形成一张 4 行 4 列的表。以 M4 到 M1 为例，下一帧仍是 M4 的情况也计入分母。

$$
P_{ij}=\frac{N_{ij}}{\sum_{k=1}^{4}N_{ik}}
$$

**符号**　$`i`$ 是当前状态，$`j`$ 是下一帧的状态，$`N_{ij}`$ 数同一有效段内这样的相邻帧对。分母让 $`k`$ 遍历四个可能去向，包含仍停在 $`i`$ 的次数。$`P_{ij}`$ 是从 $`i`$ 出发下一帧到 $`j`$ 的概率。

对每名患者计算 12 条非对角路径的 ON−OFF 概率差，对**整条 12 维向量**做配对符号翻转，并在每次置换后重新计算固定迹收缩的 Wald 统计量。

$
\begin{aligned}
\boldsymbol\delta_p
&=\left(P_{p,ij}^{\mathrm{ON}}-P_{p,ij}^{\mathrm{OFF}}\right)_{i\ne j}
\in\mathbb R^{12},\\
\bar{\boldsymbol\delta}
&=\frac{1}{n}\sum_{p=1}^{n}\boldsymbol\delta_p,\\
\widehat\Sigma_{\alpha}
&=(1-\alpha)\widehat\Sigma+
\alpha\frac{\operatorname{tr}(\widehat\Sigma)}{12}I_{12},
\qquad\alpha=0.10,\\
W_{\mathrm{obs}}
&=n\,\bar{\boldsymbol\delta}^{\,\mathsf T}
\widehat\Sigma_{\alpha}^{-1}\bar{\boldsymbol\delta},
\qquad n=25,\\
p_{\mathrm{perm}}
&=\frac{1+\sum_{b=1}^{B}\mathbf1(W_b\ge W_{\mathrm{obs}})}{B+1},
\qquad B=10\,000.
\end{aligned}
$

**符号：** $\widehat\Sigma$ 为配对差向量的样本协方差矩阵，$I_{12}$ 为单位矩阵，$W_b$ 是第 $b$ 次**整人同号翻转**后重新估计协方差得到的平方 Wald 统计量。使用其右尾置换分布检验整体双侧变化。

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

### 解释

置换检验支持联合向量在 ON/OFF 条件间发生变化。各路径的方向、幅度和校正证据见 Round 4 路径报告。

**与 WEiDA 的对应**

两项研究均观察到神经调控条件相关的脑状态转换重组。WEiDA 主要定位了特定路径，本研究则获得了多维整体转移组织变化的统计证据。

---

## 六、结论五｜M4 的维持、进入和退出表现出方向性重组

### 方法与公式

当前帧是 M4 时，可以问两个不同的问题。第一个是下一帧有多大概率仍是 M4，第二个是已经离开 M4 时有多大概率去了 M1。两者的分母不同。

$$
P_{44}=\frac{N_{44}}{N_{41}+N_{42}+N_{43}+N_{44}}
$$

**符号**　$`N_{4j}`$ 是当前帧为 M4、下一帧为状态 $`j`$ 的次数。$`P_{44}`$ 是下一帧仍为 M4 的概率，离开 M4 的概率为 $`1-P_{44}`$。

$$
P_{41}^{\mathrm{exit}}=\frac{N_{41}}{N_{41}+N_{42}+N_{43}}
$$

**符号**　上标 $\mathrm{exit}$ 表示已经离开 M4，$P_{41}^{\mathrm{exit}}$ 是这些离开事件中下一帧为 M1 的比例。

$
P_{i4}=\frac{N_{i4}}{\sum_{j=1}^{4}N_{ij}},
\quad i\in\{1,2,3\},
\qquad P_{\mathrm{leave},4}=1-P_{44}.
$

进入 M4 的三条路径各自以 M1、M2、M3 的全部有效来源邻对为分母；离开概率与 M4 自循环概率严格互补。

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

### 解释

M4 自循环下降与连续驻留缩短来自同一标签序列。自循环与总离开概率在数学上互补。退出后最常见的组均值去向从 OFF 的 M2 变为 ON 的 M1。完整行分母和退出条件分母各有一个 36 项路径家族，两家族均无 BH 或 Holm 通过项。进入和退出方向保留为候选线索。 [M4 动力学与配对效应](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/58bb1ad27964150cfa5765018967f4604804222f/BOLD_Microstate_Behavior_ON_OFF/round5/reports/Round5_M4_Mechanistic_Report.md)

---

## 七、结论六｜M4 占用率降低主要由连续驻留时间缩短构成

### 方法与公式

占用率是该状态帧数占全部有效帧的比例，出现率是该状态的连续段数除以总有效时间。把时间都换算成秒，就能区分某种状态是每次停留变短，还是出现次数变少。

$$
C_k=\frac{F_k}{F}=D_k O_k,
\qquad O_k=\frac{R_k}{F\,\mathrm{TR}}\quad(\text{段/秒})
$$

C_k`$ 为无量纲占用比例。表中按段/分钟展示出现率时，代入上式前应除以 60。

对每个人，先算 ON 与 OFF 两个条件的平均出现率和平均持续时间，再把占用率变化拆成两部分。下表的贡献是逐人计算后再取平均，换算为百分点。

$$
\begin{aligned}
\Delta C_k&=\bar O_k\,\Delta D_k+\bar D_k\,\Delta O_k,\\
\bar O_k&=\frac{O_k^{\mathrm{ON}}+O_k^{\mathrm{OFF}}}{2},
&\bar D_k&=\frac{D_k^{\mathrm{ON}}+D_k^{\mathrm{OFF}}}{2},\\
\Delta D_k&=D_k^{\mathrm{ON}}-D_k^{\mathrm{OFF}},
&\Delta O_k&=O_k^{\mathrm{ON}}-O_k^{\mathrm{OFF}}.
\end{aligned}
$$

**符号**　所有差值均表示同一患者 ON 减 OFF，# STN-DBS 帕金森病 BOLD 微状态动力学研究阶段性报告

本研究用静息态 fMRI 比较同一批帕金森病患者在脑深部刺激开启（ON）和关闭（OFF）时的脑活动。**ON 时，M2 和 M4 每次连续出现的时间平均缩短了 2.23 秒和 3.07 秒。** 患者的运动总分也平均下降了 20.68 分，但微状态变化幅度与个人运动改善幅度的关联均未通过预设的多重比较校正。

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

HC 指健康对照。本队列有 15 名 HC 提供影像参照，WEiDA 原论文报告了 16 名。项目中的 HC 评分零值是描述性约定，原始运动评估记录待核实。脑—行为关联使用患者的 ON/OFF 配对历史评分。 [临床访视审计](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/58bb1ad27964150cfa5765018967f4604804222f/BOLD_Microstate_Behavior_ON_OFF/round4/audit/Clinical_Timing_Audit_Report.md) · [WEiDA 原论文](https://doi.org/10.1038/s41531-026-01354-3)

### 1.2 微状态怎么计算

**方法流程：** 将 BOLD 信号转换为 78 个脑区的时间序列，计算 GFP 峰值，使用五折折外训练生成四张空间模板，逐帧解码并统一状态编号，最后提取时间动力学指标。

M1–M4 是四种 78 维**空间模式**；每次扫描对每帧分配一个状态标签，标签随时间的变化才是微状态序列。空间模板整体反号不影响极性不敏感的匹配结果。

#### 第一步　提取 78 个 ROI 的 BOLD 时间序列

对预处理后的 BOLD 影像按 AAL78 图谱提取各 ROI 的体素均值，之后沿用冻结流程中的 0.01–0.08 Hz 信号口径、去趋势和标准化。

$$
x_{t,r}=\frac{1}{|V_r|}\sum_{v\in V_r}b_{t,v},
\qquad X=(x_{t,r})\in\mathbb{R}^{T\times78}
$$

**符号：** $t$ 是帧号，$r\in\{1,\ldots,78\}$ 是脑区编号，$V_r$ 是该脑区的体素集合，$b_{t,v}$ 为体素信号，$x_{t,r}$ 为 ROI 均值，$T$ 为扫描时间点数。TR 为 2.1 秒。此式表示 ROI 提取，不意味着重新滤波已滤波的体素图像。

#### 第二步　计算 GFP 并选择峰值帧

对每个 ROI 在有效连续段内去趋势、在扫描内按时间标准化为 $y_{t,r}$，计算一帧的空间标准差，仅选取严格高于前后相邻有效帧的局部峰用于训练。

$$
\begin{aligned}
\bar y_t&=\frac{1}{78}\sum_{r=1}^{78}y_{t,r},\\
g_t&=\sqrt{\frac{1}{78}\sum_{r=1}^{78}(y_{t,r}-\bar y_t)^2},\\
t\in\mathcal T_{\mathrm{peak}}
&\iff g_t>g_{t-1}\ \text{且}\ g_t>g_{t+1}.
\end{aligned}
$$

**符号：** $\bar y_t$ 是该帧的 ROI 空间均值，$g_t$ 为全局场功率（GFP），$\mathcal T_{\mathrm{peak}}$ 为峰值时间点集合。前后两帧必须属于同一连续有效段。

#### 第三步　从峰值帧训练四张空间模板

对每个峰值脑图进行空间去均值与 L2 归一化，以空间相关系数平方和 GFP 峰权重衡量模板拟合，并将同一患者的 ON/OFF 放在同一留出折。

$$
\begin{aligned}
\widetilde{\boldsymbol y}_t
&=\frac{\boldsymbol y_t-\bar y_t\boldsymbol 1}
{\|\boldsymbol y_t-\bar y_t\boldsymbol 1\|_2},\\
c_{m,k}&=\operatorname{corr}
(\widetilde{\boldsymbol y}_m,\boldsymbol M_k),\\
Q&=\frac{\displaystyle\sum_{m=1}^{M}a_m\max_{1\le k\le4}c_{m,k}^{\,2}}
{\displaystyle\sum_{m=1}^{M}a_m}.
\end{aligned}
$$

**符号：** $\boldsymbol M_k\in\mathbb R^{78}$ 为第 $k$ 张空间模板，$m$ 为峰值帧编号，$M$ 为训练峰值总数，$c_{m,k}$ 为 Pearson 空间相关，$a_m$ 为训练权重。每位受试者的总训练权重为 1，同一患者的 ON/OFF 各占 0.5，再分配给峰值帧。$Q$ 是加权拟合分数，相关平方使模板整体正负号不改变得分。

#### 第四步　使用动态规划逐帧解码

对留出扫描的每个连续有效块，联合最小化逐帧模板拟合误差与状态切换惩罚，得到该块的最优标签序列。

$$
\begin{aligned}
\boldsymbol z_B^{\,*}
&=\underset{\boldsymbol z_B\in\{1,2,3,4\}^{|B|}}{\arg\min}L_B(\boldsymbol z_B),\\
L_B(\boldsymbol z_B)
&=\sum_{t\in B}w_t(1-c_{t,z_t}^{\,2})
+\lambda\!\!\sum_{\substack{t\in B\\t-1\in B}}
\mathbf1(z_t\ne z_{t-1}),\\
w_t&=\frac{g_t^2}
{\displaystyle\frac{1}{F}\sum_{u\in\mathcal T_{\mathrm{valid}}}g_u^2},
\qquad\lambda=0.04.
\end{aligned}
$$

**符号：** $B$ 是连续有效时间块，$z_t\in\{1,2,3,4\}$ 是候选状态标签，$c_{t,z_t}$ 为该帧与所选模板的空间相关，$w_t$ 为本扫描 GFP 平方归一化权重，$F$ 是有效帧数。指示函数 $\mathbf1(\cdot)$ 在相邻标签不同时为 1；不同有效块之间不累计切换次数。

#### 第五步　五折模板统一 M1–M4 编号

将各折的四张模板与第 0 折的参考模板做一一匹配，以绝对空间相关总和最大的映射统一状态编号。

$$
\begin{aligned}
h_{k,j}&=\operatorname{corr}
(\boldsymbol M_k^{(\mathrm{fold})},\boldsymbol M_j^{(0)}),\\
\pi^*&=\underset{\pi\in\mathfrak S_4}{\arg\max}
\sum_{k=1}^{4}|h_{k,\pi(k)}|,\\
s_t&=\pi^*(z_t).
\end{aligned}
$$

**符号：** $\mathfrak S_4$ 为四个状态的一一排列集合，$\pi^*(k)$ 为本折状态 $k$ 对应的参考编号，$s_t$ 为统一后的状态标签。本研究复用已冻结的匹配及质量门槛，不重新训练或重新匹配。

#### 第六步　从标签序列提取时间动力学

把每个状态的相邻有效帧合并为连续段，缺帧和状态改变均构成分段边界，据此计算平均持续时间、占用率、出现率与转移概率。

$$
\begin{aligned}
D_k&=\frac{F_k\,\mathrm{TR}}{R_k}
&&\text{(平均持续时间，秒)},\\
C_k&=\frac{F_k}{F}
&&\text{(占用率)},\\
O_k&=\frac{R_k}{F\,\mathrm{TR}}
&&\text{(出现率，段/秒)},\\
C_k&=D_k\,O_k
&&\text{(同一窗口下的恒等式)},\\
P_{ij}&=\frac{N_{ij}}{\sum_{j'=1}^{4}N_{ij'}}
&&\text{(包含自循环的转移概率)}.
\end{aligned}
$$

**符号：** $F_k$ 为状态 $k$ 的有效帧数，$R_k$ 为其连续段数，$F=\sum_k F_k$ 为全部有效帧数，$N_{ij}$ 是同一连续有效块内从状态 $i$ 到状态 $j$ 的相邻标签对数。无可计算分母时对应指标记为未定义。若出现率显示为“段/分钟”，需使用 $60O_k$。

### 1.3 计算口径与表格读法

**差值怎么看。** 同一患者的影像差值按 ON 减 OFF 计算，负数表示 ON 时该指标较小；运动改善按 OFF 减 ON 计算，正数表示评分下降。原始 $P$ 为单项检验结果，$q$ 为同一预设检验家族中的 BH-FDR 校正值。BH4、BH20、BH36、BH80 的检验家族不同，不应混用。

$
q_{(i)}=\min\left\{1,\ \min_{j\ge i}\frac{m}{j}p_{(j)}\right\},
\qquad p_{(1)}\le\cdots\le p_{(m)}.
$

**符号：** $m$ 为预先规定的检验总数，$i$ 为升序排列位置。报告 $q<0.05$ 时，表示该项通过对应家族的 BH-FDR 校正。

**复核 A3 时用到的细节。** 每次扫描保留原有的 210 帧时间轴，仅分析有效帧。 [输入与滤波核查](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/2d66fb12b5883aa3a81f30c5cf9bd749d6ffaaad/V3_BOLD_Microstate_Method_Optimization/reports/input_and_filter_audit.md) · [冻结 A3 方法](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/2d66fb12b5883aa3a81f30c5cf9bd749d6ffaaad/V4_Microstate_Statistical_Significance/reports/Statistical_Methods.md) · [标签核验](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/58bb1ad27964150cfa5765018967f4604804222f/BOLD_Microstate_Behavior_ON_OFF/round4/transition/results/Transition_Run_Manifest.json)

- F1 和 N0 用于处理信号。每个连续有效段先去线性趋势和均值，各脑区再在扫描内做时间标准化。比较脑图形状时，每帧减去 78 区的平均值，再缩放到单位长度。
- G1 用于学习模板。每位受试者的总训练权重为 1，患者的 ON 和 OFF 各占 0.5，每次扫描再把自身权重均分给峰值帧。
- S1 用动态规划逐段求出第四步的最小代价序列，缺帧两侧分别标记。

---

## 二、结论一｜帕金森患者 OFF 状态下 M4 持续时间显著延长

### 方法与公式

先算每个人每种状态的平均持续时间，再比较 25 名 OFF 患者与 15 名健康对照。表中报告组均值之差，分布符合预定条件时用 Welch t 检验，其余情况用 Mann–Whitney U 检验。

$$
\Delta\bar D_k^{\,\mathrm{OFF-HC}}
=\bar D_{k,\mathrm{OFF}}-\bar D_{k,\mathrm{HC}}
$$

**符号**　# STN-DBS 帕金森病 BOLD 微状态动力学研究阶段性报告

本研究用静息态 fMRI 比较同一批帕金森病患者在脑深部刺激开启（ON）和关闭（OFF）时的脑活动。**ON 时，M2 和 M4 每次连续出现的时间平均缩短了 2.23 秒和 3.07 秒。** 患者的运动总分也平均下降了 20.68 分，但微状态变化幅度与个人运动改善幅度的关联均未通过预设的多重比较校正。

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

HC 指健康对照。本队列有 15 名 HC 提供影像参照，WEiDA 原论文报告了 16 名。项目中的 HC 评分零值是描述性约定，原始运动评估记录待核实。脑—行为关联使用患者的 ON/OFF 配对历史评分。 [临床访视审计](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/58bb1ad27964150cfa5765018967f4604804222f/BOLD_Microstate_Behavior_ON_OFF/round4/audit/Clinical_Timing_Audit_Report.md) · [WEiDA 原论文](https://doi.org/10.1038/s41531-026-01354-3)

### 1.2 微状态怎么计算

**方法流程：** 将 BOLD 信号转换为 78 个脑区的时间序列，计算 GFP 峰值，使用五折折外训练生成四张空间模板，逐帧解码并统一状态编号，最后提取时间动力学指标。

M1–M4 是四种 78 维**空间模式**；每次扫描对每帧分配一个状态标签，标签随时间的变化才是微状态序列。空间模板整体反号不影响极性不敏感的匹配结果。

#### 第一步　提取 78 个 ROI 的 BOLD 时间序列

对预处理后的 BOLD 影像按 AAL78 图谱提取各 ROI 的体素均值，之后沿用冻结流程中的 0.01–0.08 Hz 信号口径、去趋势和标准化。

$$
x_{t,r}=\frac{1}{|V_r|}\sum_{v\in V_r}b_{t,v},
\qquad X=(x_{t,r})\in\mathbb{R}^{T\times78}
$$

**符号：** $t$ 是帧号，$r\in\{1,\ldots,78\}$ 是脑区编号，$V_r$ 是该脑区的体素集合，$b_{t,v}$ 为体素信号，$x_{t,r}$ 为 ROI 均值，$T$ 为扫描时间点数。TR 为 2.1 秒。此式表示 ROI 提取，不意味着重新滤波已滤波的体素图像。

#### 第二步　计算 GFP 并选择峰值帧

对每个 ROI 在有效连续段内去趋势、在扫描内按时间标准化为 $y_{t,r}$，计算一帧的空间标准差，仅选取严格高于前后相邻有效帧的局部峰用于训练。

$$
\begin{aligned}
\bar y_t&=\frac{1}{78}\sum_{r=1}^{78}y_{t,r},\\
g_t&=\sqrt{\frac{1}{78}\sum_{r=1}^{78}(y_{t,r}-\bar y_t)^2},\\
t\in\mathcal T_{\mathrm{peak}}
&\iff g_t>g_{t-1}\ \text{且}\ g_t>g_{t+1}.
\end{aligned}
$$

**符号：** $\bar y_t$ 是该帧的 ROI 空间均值，$g_t$ 为全局场功率（GFP），$\mathcal T_{\mathrm{peak}}$ 为峰值时间点集合。前后两帧必须属于同一连续有效段。

#### 第三步　从峰值帧训练四张空间模板

对每个峰值脑图进行空间去均值与 L2 归一化，以空间相关系数平方和 GFP 峰权重衡量模板拟合，并将同一患者的 ON/OFF 放在同一留出折。

$$
\begin{aligned}
\widetilde{\boldsymbol y}_t
&=\frac{\boldsymbol y_t-\bar y_t\boldsymbol 1}
{\|\boldsymbol y_t-\bar y_t\boldsymbol 1\|_2},\\
c_{m,k}&=\operatorname{corr}
(\widetilde{\boldsymbol y}_m,\boldsymbol M_k),\\
Q&=\frac{\displaystyle\sum_{m=1}^{M}a_m\max_{1\le k\le4}c_{m,k}^{\,2}}
{\displaystyle\sum_{m=1}^{M}a_m}.
\end{aligned}
$$

**符号：** $\boldsymbol M_k\in\mathbb R^{78}$ 为第 $k$ 张空间模板，$m$ 为峰值帧编号，$M$ 为训练峰值总数，$c_{m,k}$ 为 Pearson 空间相关，$a_m$ 为训练权重。每位受试者的总训练权重为 1，同一患者的 ON/OFF 各占 0.5，再分配给峰值帧。$Q$ 是加权拟合分数，相关平方使模板整体正负号不改变得分。

#### 第四步　使用动态规划逐帧解码

对留出扫描的每个连续有效块，联合最小化逐帧模板拟合误差与状态切换惩罚，得到该块的最优标签序列。

$$
\begin{aligned}
\boldsymbol z_B^{\,*}
&=\underset{\boldsymbol z_B\in\{1,2,3,4\}^{|B|}}{\arg\min}L_B(\boldsymbol z_B),\\
L_B(\boldsymbol z_B)
&=\sum_{t\in B}w_t(1-c_{t,z_t}^{\,2})
+\lambda\!\!\sum_{\substack{t\in B\\t-1\in B}}
\mathbf1(z_t\ne z_{t-1}),\\
w_t&=\frac{g_t^2}
{\displaystyle\frac{1}{F}\sum_{u\in\mathcal T_{\mathrm{valid}}}g_u^2},
\qquad\lambda=0.04.
\end{aligned}
$$

**符号：** $B$ 是连续有效时间块，$z_t\in\{1,2,3,4\}$ 是候选状态标签，$c_{t,z_t}$ 为该帧与所选模板的空间相关，$w_t$ 为本扫描 GFP 平方归一化权重，$F$ 是有效帧数。指示函数 $\mathbf1(\cdot)$ 在相邻标签不同时为 1；不同有效块之间不累计切换次数。

#### 第五步　五折模板统一 M1–M4 编号

将各折的四张模板与第 0 折的参考模板做一一匹配，以绝对空间相关总和最大的映射统一状态编号。

$$
\begin{aligned}
h_{k,j}&=\operatorname{corr}
(\boldsymbol M_k^{(\mathrm{fold})},\boldsymbol M_j^{(0)}),\\
\pi^*&=\underset{\pi\in\mathfrak S_4}{\arg\max}
\sum_{k=1}^{4}|h_{k,\pi(k)}|,\\
s_t&=\pi^*(z_t).
\end{aligned}
$$

**符号：** $\mathfrak S_4$ 为四个状态的一一排列集合，$\pi^*(k)$ 为本折状态 $k$ 对应的参考编号，$s_t$ 为统一后的状态标签。本研究复用已冻结的匹配及质量门槛，不重新训练或重新匹配。

#### 第六步　从标签序列提取时间动力学

把每个状态的相邻有效帧合并为连续段，缺帧和状态改变均构成分段边界，据此计算平均持续时间、占用率、出现率与转移概率。

$$
\begin{aligned}
D_k&=\frac{F_k\,\mathrm{TR}}{R_k}
&&\text{(平均持续时间，秒)},\\
C_k&=\frac{F_k}{F}
&&\text{(占用率)},\\
O_k&=\frac{R_k}{F\,\mathrm{TR}}
&&\text{(出现率，段/秒)},\\
C_k&=D_k\,O_k
&&\text{(同一窗口下的恒等式)},\\
P_{ij}&=\frac{N_{ij}}{\sum_{j'=1}^{4}N_{ij'}}
&&\text{(包含自循环的转移概率)}.
\end{aligned}
$$

**符号：** $F_k$ 为状态 $k$ 的有效帧数，$R_k$ 为其连续段数，$F=\sum_k F_k$ 为全部有效帧数，$N_{ij}$ 是同一连续有效块内从状态 $i$ 到状态 $j$ 的相邻标签对数。无可计算分母时对应指标记为未定义。若出现率显示为“段/分钟”，需使用 $60O_k$。

### 1.3 计算口径与表格读法

**差值怎么看。** 同一患者的影像差值按 ON 减 OFF 计算，负数表示 ON 时该指标较小；运动改善按 OFF 减 ON 计算，正数表示评分下降。原始 $P$ 为单项检验结果，$q$ 为同一预设检验家族中的 BH-FDR 校正值。BH4、BH20、BH36、BH80 的检验家族不同，不应混用。

$
q_{(i)}=\min\left\{1,\ \min_{j\ge i}\frac{m}{j}p_{(j)}\right\},
\qquad p_{(1)}\le\cdots\le p_{(m)}.
$

**符号：** $m$ 为预先规定的检验总数，$i$ 为升序排列位置。报告 $q<0.05$ 时，表示该项通过对应家族的 BH-FDR 校正。

**复核 A3 时用到的细节。** 每次扫描保留原有的 210 帧时间轴，仅分析有效帧。 [输入与滤波核查](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/2d66fb12b5883aa3a81f30c5cf9bd749d6ffaaad/V3_BOLD_Microstate_Method_Optimization/reports/input_and_filter_audit.md) · [冻结 A3 方法](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/2d66fb12b5883aa3a81f30c5cf9bd749d6ffaaad/V4_Microstate_Statistical_Significance/reports/Statistical_Methods.md) · [标签核验](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/58bb1ad27964150cfa5765018967f4604804222f/BOLD_Microstate_Behavior_ON_OFF/round4/transition/results/Transition_Run_Manifest.json)

- F1 和 N0 用于处理信号。每个连续有效段先去线性趋势和均值，各脑区再在扫描内做时间标准化。比较脑图形状时，每帧减去 78 区的平均值，再缩放到单位长度。
- G1 用于学习模板。每位受试者的总训练权重为 1，患者的 ON 和 OFF 各占 0.5，每次扫描再把自身权重均分给峰值帧。
- S1 用动态规划逐段求出第四步的最小代价序列，缺帧两侧分别标记。

---

## 二、结论一｜帕金森患者 OFF 状态下 M4 持续时间显著延长

### 方法与公式

先算每个人每种状态的平均持续时间，再比较 25 名 OFF 患者与 15 名健康对照。表中报告组均值之差，分布符合预定条件时用 Welch t 检验，其余情况用 Mann–Whitney U 检验。

$$
\Delta\bar D_k^{\,\mathrm{OFF-HC}}
=\bar D_{k,\mathrm{OFF}}-\bar D_{k,\mathrm{HC}}
$$

k`$ 是状态编号，两项 # STN-DBS 帕金森病 BOLD 微状态动力学研究阶段性报告

本研究用静息态 fMRI 比较同一批帕金森病患者在脑深部刺激开启（ON）和关闭（OFF）时的脑活动。**ON 时，M2 和 M4 每次连续出现的时间平均缩短了 2.23 秒和 3.07 秒。** 患者的运动总分也平均下降了 20.68 分，但微状态变化幅度与个人运动改善幅度的关联均未通过预设的多重比较校正。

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

HC 指健康对照。本队列有 15 名 HC 提供影像参照，WEiDA 原论文报告了 16 名。项目中的 HC 评分零值是描述性约定，原始运动评估记录待核实。脑—行为关联使用患者的 ON/OFF 配对历史评分。 [临床访视审计](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/58bb1ad27964150cfa5765018967f4604804222f/BOLD_Microstate_Behavior_ON_OFF/round4/audit/Clinical_Timing_Audit_Report.md) · [WEiDA 原论文](https://doi.org/10.1038/s41531-026-01354-3)

### 1.2 微状态怎么计算

**方法流程：** 将 BOLD 信号转换为 78 个脑区的时间序列，计算 GFP 峰值，使用五折折外训练生成四张空间模板，逐帧解码并统一状态编号，最后提取时间动力学指标。

M1–M4 是四种 78 维**空间模式**；每次扫描对每帧分配一个状态标签，标签随时间的变化才是微状态序列。空间模板整体反号不影响极性不敏感的匹配结果。

#### 第一步　提取 78 个 ROI 的 BOLD 时间序列

对预处理后的 BOLD 影像按 AAL78 图谱提取各 ROI 的体素均值，之后沿用冻结流程中的 0.01–0.08 Hz 信号口径、去趋势和标准化。

$$
x_{t,r}=\frac{1}{|V_r|}\sum_{v\in V_r}b_{t,v},
\qquad X=(x_{t,r})\in\mathbb{R}^{T\times78}
$$

**符号：** $t$ 是帧号，$r\in\{1,\ldots,78\}$ 是脑区编号，$V_r$ 是该脑区的体素集合，$b_{t,v}$ 为体素信号，$x_{t,r}$ 为 ROI 均值，$T$ 为扫描时间点数。TR 为 2.1 秒。此式表示 ROI 提取，不意味着重新滤波已滤波的体素图像。

#### 第二步　计算 GFP 并选择峰值帧

对每个 ROI 在有效连续段内去趋势、在扫描内按时间标准化为 $y_{t,r}$，计算一帧的空间标准差，仅选取严格高于前后相邻有效帧的局部峰用于训练。

$$
\begin{aligned}
\bar y_t&=\frac{1}{78}\sum_{r=1}^{78}y_{t,r},\\
g_t&=\sqrt{\frac{1}{78}\sum_{r=1}^{78}(y_{t,r}-\bar y_t)^2},\\
t\in\mathcal T_{\mathrm{peak}}
&\iff g_t>g_{t-1}\ \text{且}\ g_t>g_{t+1}.
\end{aligned}
$$

**符号：** $\bar y_t$ 是该帧的 ROI 空间均值，$g_t$ 为全局场功率（GFP），$\mathcal T_{\mathrm{peak}}$ 为峰值时间点集合。前后两帧必须属于同一连续有效段。

#### 第三步　从峰值帧训练四张空间模板

对每个峰值脑图进行空间去均值与 L2 归一化，以空间相关系数平方和 GFP 峰权重衡量模板拟合，并将同一患者的 ON/OFF 放在同一留出折。

$$
\begin{aligned}
\widetilde{\boldsymbol y}_t
&=\frac{\boldsymbol y_t-\bar y_t\boldsymbol 1}
{\|\boldsymbol y_t-\bar y_t\boldsymbol 1\|_2},\\
c_{m,k}&=\operatorname{corr}
(\widetilde{\boldsymbol y}_m,\boldsymbol M_k),\\
Q&=\frac{\displaystyle\sum_{m=1}^{M}a_m\max_{1\le k\le4}c_{m,k}^{\,2}}
{\displaystyle\sum_{m=1}^{M}a_m}.
\end{aligned}
$$

**符号：** $\boldsymbol M_k\in\mathbb R^{78}$ 为第 $k$ 张空间模板，$m$ 为峰值帧编号，$M$ 为训练峰值总数，$c_{m,k}$ 为 Pearson 空间相关，$a_m$ 为训练权重。每位受试者的总训练权重为 1，同一患者的 ON/OFF 各占 0.5，再分配给峰值帧。$Q$ 是加权拟合分数，相关平方使模板整体正负号不改变得分。

#### 第四步　使用动态规划逐帧解码

对留出扫描的每个连续有效块，联合最小化逐帧模板拟合误差与状态切换惩罚，得到该块的最优标签序列。

$$
\begin{aligned}
\boldsymbol z_B^{\,*}
&=\underset{\boldsymbol z_B\in\{1,2,3,4\}^{|B|}}{\arg\min}L_B(\boldsymbol z_B),\\
L_B(\boldsymbol z_B)
&=\sum_{t\in B}w_t(1-c_{t,z_t}^{\,2})
+\lambda\!\!\sum_{\substack{t\in B\\t-1\in B}}
\mathbf1(z_t\ne z_{t-1}),\\
w_t&=\frac{g_t^2}
{\displaystyle\frac{1}{F}\sum_{u\in\mathcal T_{\mathrm{valid}}}g_u^2},
\qquad\lambda=0.04.
\end{aligned}
$$

**符号：** $B$ 是连续有效时间块，$z_t\in\{1,2,3,4\}$ 是候选状态标签，$c_{t,z_t}$ 为该帧与所选模板的空间相关，$w_t$ 为本扫描 GFP 平方归一化权重，$F$ 是有效帧数。指示函数 $\mathbf1(\cdot)$ 在相邻标签不同时为 1；不同有效块之间不累计切换次数。

#### 第五步　五折模板统一 M1–M4 编号

将各折的四张模板与第 0 折的参考模板做一一匹配，以绝对空间相关总和最大的映射统一状态编号。

$$
\begin{aligned}
h_{k,j}&=\operatorname{corr}
(\boldsymbol M_k^{(\mathrm{fold})},\boldsymbol M_j^{(0)}),\\
\pi^*&=\underset{\pi\in\mathfrak S_4}{\arg\max}
\sum_{k=1}^{4}|h_{k,\pi(k)}|,\\
s_t&=\pi^*(z_t).
\end{aligned}
$$

**符号：** $\mathfrak S_4$ 为四个状态的一一排列集合，$\pi^*(k)$ 为本折状态 $k$ 对应的参考编号，$s_t$ 为统一后的状态标签。本研究复用已冻结的匹配及质量门槛，不重新训练或重新匹配。

#### 第六步　从标签序列提取时间动力学

把每个状态的相邻有效帧合并为连续段，缺帧和状态改变均构成分段边界，据此计算平均持续时间、占用率、出现率与转移概率。

$$
\begin{aligned}
D_k&=\frac{F_k\,\mathrm{TR}}{R_k}
&&\text{(平均持续时间，秒)},\\
C_k&=\frac{F_k}{F}
&&\text{(占用率)},\\
O_k&=\frac{R_k}{F\,\mathrm{TR}}
&&\text{(出现率，段/秒)},\\
C_k&=D_k\,O_k
&&\text{(同一窗口下的恒等式)},\\
P_{ij}&=\frac{N_{ij}}{\sum_{j'=1}^{4}N_{ij'}}
&&\text{(包含自循环的转移概率)}.
\end{aligned}
$$

**符号：** $F_k$ 为状态 $k$ 的有效帧数，$R_k$ 为其连续段数，$F=\sum_k F_k$ 为全部有效帧数，$N_{ij}$ 是同一连续有效块内从状态 $i$ 到状态 $j$ 的相邻标签对数。无可计算分母时对应指标记为未定义。若出现率显示为“段/分钟”，需使用 $60O_k$。

### 1.3 计算口径与表格读法

**差值怎么看。** 同一患者的影像差值按 ON 减 OFF 计算，负数表示 ON 时该指标较小；运动改善按 OFF 减 ON 计算，正数表示评分下降。原始 $P$ 为单项检验结果，$q$ 为同一预设检验家族中的 BH-FDR 校正值。BH4、BH20、BH36、BH80 的检验家族不同，不应混用。

$
q_{(i)}=\min\left\{1,\ \min_{j\ge i}\frac{m}{j}p_{(j)}\right\},
\qquad p_{(1)}\le\cdots\le p_{(m)}.
$

**符号：** $m$ 为预先规定的检验总数，$i$ 为升序排列位置。报告 $q<0.05$ 时，表示该项通过对应家族的 BH-FDR 校正。

**复核 A3 时用到的细节。** 每次扫描保留原有的 210 帧时间轴，仅分析有效帧。 [输入与滤波核查](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/2d66fb12b5883aa3a81f30c5cf9bd749d6ffaaad/V3_BOLD_Microstate_Method_Optimization/reports/input_and_filter_audit.md) · [冻结 A3 方法](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/2d66fb12b5883aa3a81f30c5cf9bd749d6ffaaad/V4_Microstate_Statistical_Significance/reports/Statistical_Methods.md) · [标签核验](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/58bb1ad27964150cfa5765018967f4604804222f/BOLD_Microstate_Behavior_ON_OFF/round4/transition/results/Transition_Run_Manifest.json)

- F1 和 N0 用于处理信号。每个连续有效段先去线性趋势和均值，各脑区再在扫描内做时间标准化。比较脑图形状时，每帧减去 78 区的平均值，再缩放到单位长度。
- G1 用于学习模板。每位受试者的总训练权重为 1，患者的 ON 和 OFF 各占 0.5，每次扫描再把自身权重均分给峰值帧。
- S1 用动态规划逐段求出第四步的最小代价序列，缺帧两侧分别标记。

---

## 二、结论一｜帕金森患者 OFF 状态下 M4 持续时间显著延长

### 方法与公式

先算每个人每种状态的平均持续时间，再比较 25 名 OFF 患者与 15 名健康对照。表中报告组均值之差，分布符合预定条件时用 Welch t 检验，其余情况用 Mann–Whitney U 检验。

$$
\Delta\bar D_k^{\,\mathrm{OFF-HC}}
=\bar D_{k,\mathrm{OFF}}-\bar D_{k,\mathrm{HC}}
$$

\bar D`$ 分别是 OFF 患者与 HC 的组内平均持续时间；差值单位为秒，正值表示 OFF 组持续时间更长。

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

### 解释

M4 在患者 OFF 条件下表现出更长的连续驻留，说明该空间状态的时间组织与健康对照不同。

这属于疾病相关的微状态时间特征，不代表 M4 必然是帕金森病特异性状态，也不能直接将其解释为运动抑制或某个功能网络的异常激活。

**与 WEiDA 的对应**

两种分析均发现了 OFF 患者与 HC 之间的脑状态动态异常，但 WEiDA 主要报告特定状态占比的异常，本研究的主要阳性指标是 M4 持续时间。

---

## 三、结论二｜ON 条件下 M2、M4 持续时间显著缩短

### 方法与公式

分别计算每名患者四种状态的 ON/OFF 持续时间差，再根据各态配对差值的分布使用双侧配对 t 检验或 Wilcoxon 符号秩检验，对四态一起做 BH 校正。

$$
\begin{aligned}
\Delta D_{p,k}&=D_{p,k}^{\mathrm{ON}}-D_{p,k}^{\mathrm{OFF}},\\
\overline{\Delta D}_k&=\frac{1}{n}\sum_{p=1}^{n}\Delta D_{p,k},
\qquad n=25.
\end{aligned}
$$

**符号**　$`p`$ 表示患者，$`k`$ 表示状态，两项 $`D`$ 是同一患者在 ON 和 OFF 时该状态的平均持续时间。$`\Delta D_{pk}`$ 是配对变化，负值表示 ON 时缩短。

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

### 解释

ON 条件与 M2、M4 的连续驻留特征变化有关。它说明特定 BOLD 空间模式的连续停留时间发生改变，脑功能改善与灵活性需要相应的测量证据。

**与 WEiDA 的对应**

两种方法均观察到 ON/OFF 条件下的脑状态时间动力学变化。但 WEiDA 未报告持续时间的显著正常化，因此本研究的 M2、M4 结果属于互补发现，而不是对该项指标的直接复现。

---

## 四、结论三｜ON 条件下 M4 持续时间向 HC 参照靠近

### 方法与公式

15 名健康对照的 M4 平均持续时间为 7.67 秒。对每名患者，分别算 ON 和 OFF 的 M4 持续时间与此均值相差多少秒，两个距离都取绝对值。

$$
\begin{aligned}
d_p^{\mathrm{OFF}}&=\left|D_{p,4}^{\mathrm{OFF}}-\bar D_{4,\mathrm{HC}}\right|,\\
d_p^{\mathrm{ON}}&=\left|D_{p,4}^{\mathrm{ON}}-\bar D_{4,\mathrm{HC}}\right|,\\
\Delta d_p&=d_p^{\mathrm{OFF}}-d_p^{\mathrm{ON}}.
\end{aligned}
$$

**符号**　$`D_{p4}`$ 是患者 $`p`$ 的 M4 平均持续时间，上标表示刺激条件，$`\bar{D}_{4,\mathrm{HC}}`$ 是健康对照的 M4 均值。每对竖线取距离的绝对值，$`\Delta d_p`$ 为正表示 ON 时更接近健康参照。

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

### 解释

M4 的疾病相关持续时间差异在 ON 条件下有所减小。

该方向与 WEiDA 部分动态指标向健康参照靠近的现象相似。此处估计量是单个持续时间指标与 HC 均值的绝对距离，统计等效性尚未判定。 [Round 2 健康参照报告](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/58bb1ad27964150cfa5765018967f4604804222f/BOLD_Microstate_Behavior_ON_OFF/round2/reports/ON_OFF_Round2_Report.md)

---

## 五、结论四｜ON/OFF 条件下整体微状态转换组织显著改变

### 方法与公式

在同一连续有效时间段内，对每一帧都记录紧接着的下一帧去了哪个状态，段末无下一帧时停止计数。四种起点各有四种去向，形成一张 4 行 4 列的表。以 M4 到 M1 为例，下一帧仍是 M4 的情况也计入分母。

$$
P_{ij}=\frac{N_{ij}}{\sum_{k=1}^{4}N_{ik}}
$$

**符号**　$`i`$ 是当前状态，$`j`$ 是下一帧的状态，$`N_{ij}`$ 数同一有效段内这样的相邻帧对。分母让 $`k`$ 遍历四个可能去向，包含仍停在 $`i`$ 的次数。$`P_{ij}`$ 是从 $`i`$ 出发下一帧到 $`j`$ 的概率。

对每名患者计算 12 条非对角路径的 ON−OFF 概率差，对**整条 12 维向量**做配对符号翻转，并在每次置换后重新计算固定迹收缩的 Wald 统计量。

$
\begin{aligned}
\boldsymbol\delta_p
&=\left(P_{p,ij}^{\mathrm{ON}}-P_{p,ij}^{\mathrm{OFF}}\right)_{i\ne j}
\in\mathbb R^{12},\\
\bar{\boldsymbol\delta}
&=\frac{1}{n}\sum_{p=1}^{n}\boldsymbol\delta_p,\\
\widehat\Sigma_{\alpha}
&=(1-\alpha)\widehat\Sigma+
\alpha\frac{\operatorname{tr}(\widehat\Sigma)}{12}I_{12},
\qquad\alpha=0.10,\\
W_{\mathrm{obs}}
&=n\,\bar{\boldsymbol\delta}^{\,\mathsf T}
\widehat\Sigma_{\alpha}^{-1}\bar{\boldsymbol\delta},
\qquad n=25,\\
p_{\mathrm{perm}}
&=\frac{1+\sum_{b=1}^{B}\mathbf1(W_b\ge W_{\mathrm{obs}})}{B+1},
\qquad B=10\,000.
\end{aligned}
$

**符号：** $\widehat\Sigma$ 为配对差向量的样本协方差矩阵，$I_{12}$ 为单位矩阵，$W_b$ 是第 $b$ 次**整人同号翻转**后重新估计协方差得到的平方 Wald 统计量。使用其右尾置换分布检验整体双侧变化。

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

### 解释

置换检验支持联合向量在 ON/OFF 条件间发生变化。各路径的方向、幅度和校正证据见 Round 4 路径报告。

**与 WEiDA 的对应**

两项研究均观察到神经调控条件相关的脑状态转换重组。WEiDA 主要定位了特定路径，本研究则获得了多维整体转移组织变化的统计证据。

---

## 六、结论五｜M4 的维持、进入和退出表现出方向性重组

### 方法与公式

当前帧是 M4 时，可以问两个不同的问题。第一个是下一帧有多大概率仍是 M4，第二个是已经离开 M4 时有多大概率去了 M1。两者的分母不同。

$$
P_{44}=\frac{N_{44}}{N_{41}+N_{42}+N_{43}+N_{44}}
$$

**符号**　$`N_{4j}`$ 是当前帧为 M4、下一帧为状态 $`j`$ 的次数。$`P_{44}`$ 是下一帧仍为 M4 的概率，离开 M4 的概率为 $`1-P_{44}`$。

$$
P_{41}^{\mathrm{exit}}=\frac{N_{41}}{N_{41}+N_{42}+N_{43}}
$$

**符号**　上标 $\mathrm{exit}$ 表示已经离开 M4，$P_{41}^{\mathrm{exit}}$ 是这些离开事件中下一帧为 M1 的比例。

$
P_{i4}=\frac{N_{i4}}{\sum_{j=1}^{4}N_{ij}},
\quad i\in\{1,2,3\},
\qquad P_{\mathrm{leave},4}=1-P_{44}.
$

进入 M4 的三条路径各自以 M1、M2、M3 的全部有效来源邻对为分母；离开概率与 M4 自循环概率严格互补。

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

### 解释

M4 自循环下降与连续驻留缩短来自同一标签序列。自循环与总离开概率在数学上互补。退出后最常见的组均值去向从 OFF 的 M2 变为 ON 的 M1。完整行分母和退出条件分母各有一个 36 项路径家族，两家族均无 BH 或 Holm 通过项。进入和退出方向保留为候选线索。 [M4 动力学与配对效应](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/58bb1ad27964150cfa5765018967f4604804222f/BOLD_Microstate_Behavior_ON_OFF/round5/reports/Round5_M4_Mechanistic_Report.md)

---

## 七、结论六｜M4 占用率降低主要由连续驻留时间缩短构成

### 方法与公式

占用率是该状态帧数占全部有效帧的比例，出现率是该状态的连续段数除以总有效时间。把时间都换算成秒，就能区分某种状态是每次停留变短，还是出现次数变少。

$$
C_k=\frac{F_k}{F}=D_k O_k,
\qquad O_k=\frac{R_k}{F\,\mathrm{TR}}\quad(\text{段/秒})
$$

**符号**　# STN-DBS 帕金森病 BOLD 微状态动力学研究阶段性报告

本研究用静息态 fMRI 比较同一批帕金森病患者在脑深部刺激开启（ON）和关闭（OFF）时的脑活动。**ON 时，M2 和 M4 每次连续出现的时间平均缩短了 2.23 秒和 3.07 秒。** 患者的运动总分也平均下降了 20.68 分，但微状态变化幅度与个人运动改善幅度的关联均未通过预设的多重比较校正。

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

HC 指健康对照。本队列有 15 名 HC 提供影像参照，WEiDA 原论文报告了 16 名。项目中的 HC 评分零值是描述性约定，原始运动评估记录待核实。脑—行为关联使用患者的 ON/OFF 配对历史评分。 [临床访视审计](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/58bb1ad27964150cfa5765018967f4604804222f/BOLD_Microstate_Behavior_ON_OFF/round4/audit/Clinical_Timing_Audit_Report.md) · [WEiDA 原论文](https://doi.org/10.1038/s41531-026-01354-3)

### 1.2 微状态怎么计算

**方法流程：** 将 BOLD 信号转换为 78 个脑区的时间序列，计算 GFP 峰值，使用五折折外训练生成四张空间模板，逐帧解码并统一状态编号，最后提取时间动力学指标。

M1–M4 是四种 78 维**空间模式**；每次扫描对每帧分配一个状态标签，标签随时间的变化才是微状态序列。空间模板整体反号不影响极性不敏感的匹配结果。

#### 第一步　提取 78 个 ROI 的 BOLD 时间序列

对预处理后的 BOLD 影像按 AAL78 图谱提取各 ROI 的体素均值，之后沿用冻结流程中的 0.01–0.08 Hz 信号口径、去趋势和标准化。

$$
x_{t,r}=\frac{1}{|V_r|}\sum_{v\in V_r}b_{t,v},
\qquad X=(x_{t,r})\in\mathbb{R}^{T\times78}
$$

**符号：** $t$ 是帧号，$r\in\{1,\ldots,78\}$ 是脑区编号，$V_r$ 是该脑区的体素集合，$b_{t,v}$ 为体素信号，$x_{t,r}$ 为 ROI 均值，$T$ 为扫描时间点数。TR 为 2.1 秒。此式表示 ROI 提取，不意味着重新滤波已滤波的体素图像。

#### 第二步　计算 GFP 并选择峰值帧

对每个 ROI 在有效连续段内去趋势、在扫描内按时间标准化为 $y_{t,r}$，计算一帧的空间标准差，仅选取严格高于前后相邻有效帧的局部峰用于训练。

$$
\begin{aligned}
\bar y_t&=\frac{1}{78}\sum_{r=1}^{78}y_{t,r},\\
g_t&=\sqrt{\frac{1}{78}\sum_{r=1}^{78}(y_{t,r}-\bar y_t)^2},\\
t\in\mathcal T_{\mathrm{peak}}
&\iff g_t>g_{t-1}\ \text{且}\ g_t>g_{t+1}.
\end{aligned}
$$

**符号：** $\bar y_t$ 是该帧的 ROI 空间均值，$g_t$ 为全局场功率（GFP），$\mathcal T_{\mathrm{peak}}$ 为峰值时间点集合。前后两帧必须属于同一连续有效段。

#### 第三步　从峰值帧训练四张空间模板

对每个峰值脑图进行空间去均值与 L2 归一化，以空间相关系数平方和 GFP 峰权重衡量模板拟合，并将同一患者的 ON/OFF 放在同一留出折。

$$
\begin{aligned}
\widetilde{\boldsymbol y}_t
&=\frac{\boldsymbol y_t-\bar y_t\boldsymbol 1}
{\|\boldsymbol y_t-\bar y_t\boldsymbol 1\|_2},\\
c_{m,k}&=\operatorname{corr}
(\widetilde{\boldsymbol y}_m,\boldsymbol M_k),\\
Q&=\frac{\displaystyle\sum_{m=1}^{M}a_m\max_{1\le k\le4}c_{m,k}^{\,2}}
{\displaystyle\sum_{m=1}^{M}a_m}.
\end{aligned}
$$

**符号：** $\boldsymbol M_k\in\mathbb R^{78}$ 为第 $k$ 张空间模板，$m$ 为峰值帧编号，$M$ 为训练峰值总数，$c_{m,k}$ 为 Pearson 空间相关，$a_m$ 为训练权重。每位受试者的总训练权重为 1，同一患者的 ON/OFF 各占 0.5，再分配给峰值帧。$Q$ 是加权拟合分数，相关平方使模板整体正负号不改变得分。

#### 第四步　使用动态规划逐帧解码

对留出扫描的每个连续有效块，联合最小化逐帧模板拟合误差与状态切换惩罚，得到该块的最优标签序列。

$$
\begin{aligned}
\boldsymbol z_B^{\,*}
&=\underset{\boldsymbol z_B\in\{1,2,3,4\}^{|B|}}{\arg\min}L_B(\boldsymbol z_B),\\
L_B(\boldsymbol z_B)
&=\sum_{t\in B}w_t(1-c_{t,z_t}^{\,2})
+\lambda\!\!\sum_{\substack{t\in B\\t-1\in B}}
\mathbf1(z_t\ne z_{t-1}),\\
w_t&=\frac{g_t^2}
{\displaystyle\frac{1}{F}\sum_{u\in\mathcal T_{\mathrm{valid}}}g_u^2},
\qquad\lambda=0.04.
\end{aligned}
$$

**符号：** $B$ 是连续有效时间块，$z_t\in\{1,2,3,4\}$ 是候选状态标签，$c_{t,z_t}$ 为该帧与所选模板的空间相关，$w_t$ 为本扫描 GFP 平方归一化权重，$F$ 是有效帧数。指示函数 $\mathbf1(\cdot)$ 在相邻标签不同时为 1；不同有效块之间不累计切换次数。

#### 第五步　五折模板统一 M1–M4 编号

将各折的四张模板与第 0 折的参考模板做一一匹配，以绝对空间相关总和最大的映射统一状态编号。

$$
\begin{aligned}
h_{k,j}&=\operatorname{corr}
(\boldsymbol M_k^{(\mathrm{fold})},\boldsymbol M_j^{(0)}),\\
\pi^*&=\underset{\pi\in\mathfrak S_4}{\arg\max}
\sum_{k=1}^{4}|h_{k,\pi(k)}|,\\
s_t&=\pi^*(z_t).
\end{aligned}
$$

**符号：** $\mathfrak S_4$ 为四个状态的一一排列集合，$\pi^*(k)$ 为本折状态 $k$ 对应的参考编号，$s_t$ 为统一后的状态标签。本研究复用已冻结的匹配及质量门槛，不重新训练或重新匹配。

#### 第六步　从标签序列提取时间动力学

把每个状态的相邻有效帧合并为连续段，缺帧和状态改变均构成分段边界，据此计算平均持续时间、占用率、出现率与转移概率。

$$
\begin{aligned}
D_k&=\frac{F_k\,\mathrm{TR}}{R_k}
&&\text{(平均持续时间，秒)},\\
C_k&=\frac{F_k}{F}
&&\text{(占用率)},\\
O_k&=\frac{R_k}{F\,\mathrm{TR}}
&&\text{(出现率，段/秒)},\\
C_k&=D_k\,O_k
&&\text{(同一窗口下的恒等式)},\\
P_{ij}&=\frac{N_{ij}}{\sum_{j'=1}^{4}N_{ij'}}
&&\text{(包含自循环的转移概率)}.
\end{aligned}
$$

**符号：** $F_k$ 为状态 $k$ 的有效帧数，$R_k$ 为其连续段数，$F=\sum_k F_k$ 为全部有效帧数，$N_{ij}$ 是同一连续有效块内从状态 $i$ 到状态 $j$ 的相邻标签对数。无可计算分母时对应指标记为未定义。若出现率显示为“段/分钟”，需使用 $60O_k$。

### 1.3 计算口径与表格读法

**差值怎么看。** 同一患者的影像差值按 ON 减 OFF 计算，负数表示 ON 时该指标较小；运动改善按 OFF 减 ON 计算，正数表示评分下降。原始 $P$ 为单项检验结果，$q$ 为同一预设检验家族中的 BH-FDR 校正值。BH4、BH20、BH36、BH80 的检验家族不同，不应混用。

$
q_{(i)}=\min\left\{1,\ \min_{j\ge i}\frac{m}{j}p_{(j)}\right\},
\qquad p_{(1)}\le\cdots\le p_{(m)}.
$

**符号：** $m$ 为预先规定的检验总数，$i$ 为升序排列位置。报告 $q<0.05$ 时，表示该项通过对应家族的 BH-FDR 校正。

**复核 A3 时用到的细节。** 每次扫描保留原有的 210 帧时间轴，仅分析有效帧。 [输入与滤波核查](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/2d66fb12b5883aa3a81f30c5cf9bd749d6ffaaad/V3_BOLD_Microstate_Method_Optimization/reports/input_and_filter_audit.md) · [冻结 A3 方法](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/2d66fb12b5883aa3a81f30c5cf9bd749d6ffaaad/V4_Microstate_Statistical_Significance/reports/Statistical_Methods.md) · [标签核验](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/58bb1ad27964150cfa5765018967f4604804222f/BOLD_Microstate_Behavior_ON_OFF/round4/transition/results/Transition_Run_Manifest.json)

- F1 和 N0 用于处理信号。每个连续有效段先去线性趋势和均值，各脑区再在扫描内做时间标准化。比较脑图形状时，每帧减去 78 区的平均值，再缩放到单位长度。
- G1 用于学习模板。每位受试者的总训练权重为 1，患者的 ON 和 OFF 各占 0.5，每次扫描再把自身权重均分给峰值帧。
- S1 用动态规划逐段求出第四步的最小代价序列，缺帧两侧分别标记。

---

## 二、结论一｜帕金森患者 OFF 状态下 M4 持续时间显著延长

### 方法与公式

先算每个人每种状态的平均持续时间，再比较 25 名 OFF 患者与 15 名健康对照。表中报告组均值之差，分布符合预定条件时用 Welch t 检验，其余情况用 Mann–Whitney U 检验。

$$
\Delta\bar D_k^{\,\mathrm{OFF-HC}}
=\bar D_{k,\mathrm{OFF}}-\bar D_{k,\mathrm{HC}}
$$

**符号**　# STN-DBS 帕金森病 BOLD 微状态动力学研究阶段性报告

本研究用静息态 fMRI 比较同一批帕金森病患者在脑深部刺激开启（ON）和关闭（OFF）时的脑活动。**ON 时，M2 和 M4 每次连续出现的时间平均缩短了 2.23 秒和 3.07 秒。** 患者的运动总分也平均下降了 20.68 分，但微状态变化幅度与个人运动改善幅度的关联均未通过预设的多重比较校正。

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

HC 指健康对照。本队列有 15 名 HC 提供影像参照，WEiDA 原论文报告了 16 名。项目中的 HC 评分零值是描述性约定，原始运动评估记录待核实。脑—行为关联使用患者的 ON/OFF 配对历史评分。 [临床访视审计](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/58bb1ad27964150cfa5765018967f4604804222f/BOLD_Microstate_Behavior_ON_OFF/round4/audit/Clinical_Timing_Audit_Report.md) · [WEiDA 原论文](https://doi.org/10.1038/s41531-026-01354-3)

### 1.2 微状态怎么计算

**方法流程：** 将 BOLD 信号转换为 78 个脑区的时间序列，计算 GFP 峰值，使用五折折外训练生成四张空间模板，逐帧解码并统一状态编号，最后提取时间动力学指标。

M1–M4 是四种 78 维**空间模式**；每次扫描对每帧分配一个状态标签，标签随时间的变化才是微状态序列。空间模板整体反号不影响极性不敏感的匹配结果。

#### 第一步　提取 78 个 ROI 的 BOLD 时间序列

对预处理后的 BOLD 影像按 AAL78 图谱提取各 ROI 的体素均值，之后沿用冻结流程中的 0.01–0.08 Hz 信号口径、去趋势和标准化。

$$
x_{t,r}=\frac{1}{|V_r|}\sum_{v\in V_r}b_{t,v},
\qquad X=(x_{t,r})\in\mathbb{R}^{T\times78}
$$

**符号：** $t$ 是帧号，$r\in\{1,\ldots,78\}$ 是脑区编号，$V_r$ 是该脑区的体素集合，$b_{t,v}$ 为体素信号，$x_{t,r}$ 为 ROI 均值，$T$ 为扫描时间点数。TR 为 2.1 秒。此式表示 ROI 提取，不意味着重新滤波已滤波的体素图像。

#### 第二步　计算 GFP 并选择峰值帧

对每个 ROI 在有效连续段内去趋势、在扫描内按时间标准化为 $y_{t,r}$，计算一帧的空间标准差，仅选取严格高于前后相邻有效帧的局部峰用于训练。

$$
\begin{aligned}
\bar y_t&=\frac{1}{78}\sum_{r=1}^{78}y_{t,r},\\
g_t&=\sqrt{\frac{1}{78}\sum_{r=1}^{78}(y_{t,r}-\bar y_t)^2},\\
t\in\mathcal T_{\mathrm{peak}}
&\iff g_t>g_{t-1}\ \text{且}\ g_t>g_{t+1}.
\end{aligned}
$$

**符号：** $\bar y_t$ 是该帧的 ROI 空间均值，$g_t$ 为全局场功率（GFP），$\mathcal T_{\mathrm{peak}}$ 为峰值时间点集合。前后两帧必须属于同一连续有效段。

#### 第三步　从峰值帧训练四张空间模板

对每个峰值脑图进行空间去均值与 L2 归一化，以空间相关系数平方和 GFP 峰权重衡量模板拟合，并将同一患者的 ON/OFF 放在同一留出折。

$$
\begin{aligned}
\widetilde{\boldsymbol y}_t
&=\frac{\boldsymbol y_t-\bar y_t\boldsymbol 1}
{\|\boldsymbol y_t-\bar y_t\boldsymbol 1\|_2},\\
c_{m,k}&=\operatorname{corr}
(\widetilde{\boldsymbol y}_m,\boldsymbol M_k),\\
Q&=\frac{\displaystyle\sum_{m=1}^{M}a_m\max_{1\le k\le4}c_{m,k}^{\,2}}
{\displaystyle\sum_{m=1}^{M}a_m}.
\end{aligned}
$$

**符号：** $\boldsymbol M_k\in\mathbb R^{78}$ 为第 $k$ 张空间模板，$m$ 为峰值帧编号，$M$ 为训练峰值总数，$c_{m,k}$ 为 Pearson 空间相关，$a_m$ 为训练权重。每位受试者的总训练权重为 1，同一患者的 ON/OFF 各占 0.5，再分配给峰值帧。$Q$ 是加权拟合分数，相关平方使模板整体正负号不改变得分。

#### 第四步　使用动态规划逐帧解码

对留出扫描的每个连续有效块，联合最小化逐帧模板拟合误差与状态切换惩罚，得到该块的最优标签序列。

$$
\begin{aligned}
\boldsymbol z_B^{\,*}
&=\underset{\boldsymbol z_B\in\{1,2,3,4\}^{|B|}}{\arg\min}L_B(\boldsymbol z_B),\\
L_B(\boldsymbol z_B)
&=\sum_{t\in B}w_t(1-c_{t,z_t}^{\,2})
+\lambda\!\!\sum_{\substack{t\in B\\t-1\in B}}
\mathbf1(z_t\ne z_{t-1}),\\
w_t&=\frac{g_t^2}
{\displaystyle\frac{1}{F}\sum_{u\in\mathcal T_{\mathrm{valid}}}g_u^2},
\qquad\lambda=0.04.
\end{aligned}
$$

**符号：** $B$ 是连续有效时间块，$z_t\in\{1,2,3,4\}$ 是候选状态标签，$c_{t,z_t}$ 为该帧与所选模板的空间相关，$w_t$ 为本扫描 GFP 平方归一化权重，$F$ 是有效帧数。指示函数 $\mathbf1(\cdot)$ 在相邻标签不同时为 1；不同有效块之间不累计切换次数。

#### 第五步　五折模板统一 M1–M4 编号

将各折的四张模板与第 0 折的参考模板做一一匹配，以绝对空间相关总和最大的映射统一状态编号。

$$
\begin{aligned}
h_{k,j}&=\operatorname{corr}
(\boldsymbol M_k^{(\mathrm{fold})},\boldsymbol M_j^{(0)}),\\
\pi^*&=\underset{\pi\in\mathfrak S_4}{\arg\max}
\sum_{k=1}^{4}|h_{k,\pi(k)}|,\\
s_t&=\pi^*(z_t).
\end{aligned}
$$

**符号：** $\mathfrak S_4$ 为四个状态的一一排列集合，$\pi^*(k)$ 为本折状态 $k$ 对应的参考编号，$s_t$ 为统一后的状态标签。本研究复用已冻结的匹配及质量门槛，不重新训练或重新匹配。

#### 第六步　从标签序列提取时间动力学

把每个状态的相邻有效帧合并为连续段，缺帧和状态改变均构成分段边界，据此计算平均持续时间、占用率、出现率与转移概率。

$$
\begin{aligned}
D_k&=\frac{F_k\,\mathrm{TR}}{R_k}
&&\text{(平均持续时间，秒)},\\
C_k&=\frac{F_k}{F}
&&\text{(占用率)},\\
O_k&=\frac{R_k}{F\,\mathrm{TR}}
&&\text{(出现率，段/秒)},\\
C_k&=D_k\,O_k
&&\text{(同一窗口下的恒等式)},\\
P_{ij}&=\frac{N_{ij}}{\sum_{j'=1}^{4}N_{ij'}}
&&\text{(包含自循环的转移概率)}.
\end{aligned}
$$

**符号：** $F_k$ 为状态 $k$ 的有效帧数，$R_k$ 为其连续段数，$F=\sum_k F_k$ 为全部有效帧数，$N_{ij}$ 是同一连续有效块内从状态 $i$ 到状态 $j$ 的相邻标签对数。无可计算分母时对应指标记为未定义。若出现率显示为“段/分钟”，需使用 $60O_k$。

### 1.3 计算口径与表格读法

**差值怎么看。** 同一患者的影像差值按 ON 减 OFF 计算，负数表示 ON 时该指标较小；运动改善按 OFF 减 ON 计算，正数表示评分下降。原始 $P$ 为单项检验结果，$q$ 为同一预设检验家族中的 BH-FDR 校正值。BH4、BH20、BH36、BH80 的检验家族不同，不应混用。

$
q_{(i)}=\min\left\{1,\ \min_{j\ge i}\frac{m}{j}p_{(j)}\right\},
\qquad p_{(1)}\le\cdots\le p_{(m)}.
$

**符号：** $m$ 为预先规定的检验总数，$i$ 为升序排列位置。报告 $q<0.05$ 时，表示该项通过对应家族的 BH-FDR 校正。

**复核 A3 时用到的细节。** 每次扫描保留原有的 210 帧时间轴，仅分析有效帧。 [输入与滤波核查](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/2d66fb12b5883aa3a81f30c5cf9bd749d6ffaaad/V3_BOLD_Microstate_Method_Optimization/reports/input_and_filter_audit.md) · [冻结 A3 方法](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/2d66fb12b5883aa3a81f30c5cf9bd749d6ffaaad/V4_Microstate_Statistical_Significance/reports/Statistical_Methods.md) · [标签核验](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/58bb1ad27964150cfa5765018967f4604804222f/BOLD_Microstate_Behavior_ON_OFF/round4/transition/results/Transition_Run_Manifest.json)

- F1 和 N0 用于处理信号。每个连续有效段先去线性趋势和均值，各脑区再在扫描内做时间标准化。比较脑图形状时，每帧减去 78 区的平均值，再缩放到单位长度。
- G1 用于学习模板。每位受试者的总训练权重为 1，患者的 ON 和 OFF 各占 0.5，每次扫描再把自身权重均分给峰值帧。
- S1 用动态规划逐段求出第四步的最小代价序列，缺帧两侧分别标记。

---

## 二、结论一｜帕金森患者 OFF 状态下 M4 持续时间显著延长

### 方法与公式

先算每个人每种状态的平均持续时间，再比较 25 名 OFF 患者与 15 名健康对照。表中报告组均值之差，分布符合预定条件时用 Welch t 检验，其余情况用 Mann–Whitney U 检验。

$$
\Delta\bar D_k^{\,\mathrm{OFF-HC}}
=\bar D_{k,\mathrm{OFF}}-\bar D_{k,\mathrm{HC}}
$$

k`$ 是状态编号，两项 # STN-DBS 帕金森病 BOLD 微状态动力学研究阶段性报告

本研究用静息态 fMRI 比较同一批帕金森病患者在脑深部刺激开启（ON）和关闭（OFF）时的脑活动。**ON 时，M2 和 M4 每次连续出现的时间平均缩短了 2.23 秒和 3.07 秒。** 患者的运动总分也平均下降了 20.68 分，但微状态变化幅度与个人运动改善幅度的关联均未通过预设的多重比较校正。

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

HC 指健康对照。本队列有 15 名 HC 提供影像参照，WEiDA 原论文报告了 16 名。项目中的 HC 评分零值是描述性约定，原始运动评估记录待核实。脑—行为关联使用患者的 ON/OFF 配对历史评分。 [临床访视审计](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/58bb1ad27964150cfa5765018967f4604804222f/BOLD_Microstate_Behavior_ON_OFF/round4/audit/Clinical_Timing_Audit_Report.md) · [WEiDA 原论文](https://doi.org/10.1038/s41531-026-01354-3)

### 1.2 微状态怎么计算

**方法流程：** 将 BOLD 信号转换为 78 个脑区的时间序列，计算 GFP 峰值，使用五折折外训练生成四张空间模板，逐帧解码并统一状态编号，最后提取时间动力学指标。

M1–M4 是四种 78 维**空间模式**；每次扫描对每帧分配一个状态标签，标签随时间的变化才是微状态序列。空间模板整体反号不影响极性不敏感的匹配结果。

#### 第一步　提取 78 个 ROI 的 BOLD 时间序列

对预处理后的 BOLD 影像按 AAL78 图谱提取各 ROI 的体素均值，之后沿用冻结流程中的 0.01–0.08 Hz 信号口径、去趋势和标准化。

$$
x_{t,r}=\frac{1}{|V_r|}\sum_{v\in V_r}b_{t,v},
\qquad X=(x_{t,r})\in\mathbb{R}^{T\times78}
$$

**符号：** $t$ 是帧号，$r\in\{1,\ldots,78\}$ 是脑区编号，$V_r$ 是该脑区的体素集合，$b_{t,v}$ 为体素信号，$x_{t,r}$ 为 ROI 均值，$T$ 为扫描时间点数。TR 为 2.1 秒。此式表示 ROI 提取，不意味着重新滤波已滤波的体素图像。

#### 第二步　计算 GFP 并选择峰值帧

对每个 ROI 在有效连续段内去趋势、在扫描内按时间标准化为 $y_{t,r}$，计算一帧的空间标准差，仅选取严格高于前后相邻有效帧的局部峰用于训练。

$$
\begin{aligned}
\bar y_t&=\frac{1}{78}\sum_{r=1}^{78}y_{t,r},\\
g_t&=\sqrt{\frac{1}{78}\sum_{r=1}^{78}(y_{t,r}-\bar y_t)^2},\\
t\in\mathcal T_{\mathrm{peak}}
&\iff g_t>g_{t-1}\ \text{且}\ g_t>g_{t+1}.
\end{aligned}
$$

**符号：** $\bar y_t$ 是该帧的 ROI 空间均值，$g_t$ 为全局场功率（GFP），$\mathcal T_{\mathrm{peak}}$ 为峰值时间点集合。前后两帧必须属于同一连续有效段。

#### 第三步　从峰值帧训练四张空间模板

对每个峰值脑图进行空间去均值与 L2 归一化，以空间相关系数平方和 GFP 峰权重衡量模板拟合，并将同一患者的 ON/OFF 放在同一留出折。

$$
\begin{aligned}
\widetilde{\boldsymbol y}_t
&=\frac{\boldsymbol y_t-\bar y_t\boldsymbol 1}
{\|\boldsymbol y_t-\bar y_t\boldsymbol 1\|_2},\\
c_{m,k}&=\operatorname{corr}
(\widetilde{\boldsymbol y}_m,\boldsymbol M_k),\\
Q&=\frac{\displaystyle\sum_{m=1}^{M}a_m\max_{1\le k\le4}c_{m,k}^{\,2}}
{\displaystyle\sum_{m=1}^{M}a_m}.
\end{aligned}
$$

**符号：** $\boldsymbol M_k\in\mathbb R^{78}$ 为第 $k$ 张空间模板，$m$ 为峰值帧编号，$M$ 为训练峰值总数，$c_{m,k}$ 为 Pearson 空间相关，$a_m$ 为训练权重。每位受试者的总训练权重为 1，同一患者的 ON/OFF 各占 0.5，再分配给峰值帧。$Q$ 是加权拟合分数，相关平方使模板整体正负号不改变得分。

#### 第四步　使用动态规划逐帧解码

对留出扫描的每个连续有效块，联合最小化逐帧模板拟合误差与状态切换惩罚，得到该块的最优标签序列。

$$
\begin{aligned}
\boldsymbol z_B^{\,*}
&=\underset{\boldsymbol z_B\in\{1,2,3,4\}^{|B|}}{\arg\min}L_B(\boldsymbol z_B),\\
L_B(\boldsymbol z_B)
&=\sum_{t\in B}w_t(1-c_{t,z_t}^{\,2})
+\lambda\!\!\sum_{\substack{t\in B\\t-1\in B}}
\mathbf1(z_t\ne z_{t-1}),\\
w_t&=\frac{g_t^2}
{\displaystyle\frac{1}{F}\sum_{u\in\mathcal T_{\mathrm{valid}}}g_u^2},
\qquad\lambda=0.04.
\end{aligned}
$$

**符号：** $B$ 是连续有效时间块，$z_t\in\{1,2,3,4\}$ 是候选状态标签，$c_{t,z_t}$ 为该帧与所选模板的空间相关，$w_t$ 为本扫描 GFP 平方归一化权重，$F$ 是有效帧数。指示函数 $\mathbf1(\cdot)$ 在相邻标签不同时为 1；不同有效块之间不累计切换次数。

#### 第五步　五折模板统一 M1–M4 编号

将各折的四张模板与第 0 折的参考模板做一一匹配，以绝对空间相关总和最大的映射统一状态编号。

$$
\begin{aligned}
h_{k,j}&=\operatorname{corr}
(\boldsymbol M_k^{(\mathrm{fold})},\boldsymbol M_j^{(0)}),\\
\pi^*&=\underset{\pi\in\mathfrak S_4}{\arg\max}
\sum_{k=1}^{4}|h_{k,\pi(k)}|,\\
s_t&=\pi^*(z_t).
\end{aligned}
$$

**符号：** $\mathfrak S_4$ 为四个状态的一一排列集合，$\pi^*(k)$ 为本折状态 $k$ 对应的参考编号，$s_t$ 为统一后的状态标签。本研究复用已冻结的匹配及质量门槛，不重新训练或重新匹配。

#### 第六步　从标签序列提取时间动力学

把每个状态的相邻有效帧合并为连续段，缺帧和状态改变均构成分段边界，据此计算平均持续时间、占用率、出现率与转移概率。

$$
\begin{aligned}
D_k&=\frac{F_k\,\mathrm{TR}}{R_k}
&&\text{(平均持续时间，秒)},\\
C_k&=\frac{F_k}{F}
&&\text{(占用率)},\\
O_k&=\frac{R_k}{F\,\mathrm{TR}}
&&\text{(出现率，段/秒)},\\
C_k&=D_k\,O_k
&&\text{(同一窗口下的恒等式)},\\
P_{ij}&=\frac{N_{ij}}{\sum_{j'=1}^{4}N_{ij'}}
&&\text{(包含自循环的转移概率)}.
\end{aligned}
$$

**符号：** $F_k$ 为状态 $k$ 的有效帧数，$R_k$ 为其连续段数，$F=\sum_k F_k$ 为全部有效帧数，$N_{ij}$ 是同一连续有效块内从状态 $i$ 到状态 $j$ 的相邻标签对数。无可计算分母时对应指标记为未定义。若出现率显示为“段/分钟”，需使用 $60O_k$。

### 1.3 计算口径与表格读法

**差值怎么看。** 同一患者的影像差值按 ON 减 OFF 计算，负数表示 ON 时该指标较小；运动改善按 OFF 减 ON 计算，正数表示评分下降。原始 $P$ 为单项检验结果，$q$ 为同一预设检验家族中的 BH-FDR 校正值。BH4、BH20、BH36、BH80 的检验家族不同，不应混用。

$
q_{(i)}=\min\left\{1,\ \min_{j\ge i}\frac{m}{j}p_{(j)}\right\},
\qquad p_{(1)}\le\cdots\le p_{(m)}.
$

**符号：** $m$ 为预先规定的检验总数，$i$ 为升序排列位置。报告 $q<0.05$ 时，表示该项通过对应家族的 BH-FDR 校正。

**复核 A3 时用到的细节。** 每次扫描保留原有的 210 帧时间轴，仅分析有效帧。 [输入与滤波核查](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/2d66fb12b5883aa3a81f30c5cf9bd749d6ffaaad/V3_BOLD_Microstate_Method_Optimization/reports/input_and_filter_audit.md) · [冻结 A3 方法](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/2d66fb12b5883aa3a81f30c5cf9bd749d6ffaaad/V4_Microstate_Statistical_Significance/reports/Statistical_Methods.md) · [标签核验](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/58bb1ad27964150cfa5765018967f4604804222f/BOLD_Microstate_Behavior_ON_OFF/round4/transition/results/Transition_Run_Manifest.json)

- F1 和 N0 用于处理信号。每个连续有效段先去线性趋势和均值，各脑区再在扫描内做时间标准化。比较脑图形状时，每帧减去 78 区的平均值，再缩放到单位长度。
- G1 用于学习模板。每位受试者的总训练权重为 1，患者的 ON 和 OFF 各占 0.5，每次扫描再把自身权重均分给峰值帧。
- S1 用动态规划逐段求出第四步的最小代价序列，缺帧两侧分别标记。

---

## 二、结论一｜帕金森患者 OFF 状态下 M4 持续时间显著延长

### 方法与公式

先算每个人每种状态的平均持续时间，再比较 25 名 OFF 患者与 15 名健康对照。表中报告组均值之差，分布符合预定条件时用 Welch t 检验，其余情况用 Mann–Whitney U 检验。

$$
\Delta\bar D_k^{\,\mathrm{OFF-HC}}
=\bar D_{k,\mathrm{OFF}}-\bar D_{k,\mathrm{HC}}
$$

\bar D`$ 分别是 OFF 患者与 HC 的组内平均持续时间；差值单位为秒，正值表示 OFF 组持续时间更长。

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

### 解释

M4 在患者 OFF 条件下表现出更长的连续驻留，说明该空间状态的时间组织与健康对照不同。

这属于疾病相关的微状态时间特征，不代表 M4 必然是帕金森病特异性状态，也不能直接将其解释为运动抑制或某个功能网络的异常激活。

**与 WEiDA 的对应**

两种分析均发现了 OFF 患者与 HC 之间的脑状态动态异常，但 WEiDA 主要报告特定状态占比的异常，本研究的主要阳性指标是 M4 持续时间。

---

## 三、结论二｜ON 条件下 M2、M4 持续时间显著缩短

### 方法与公式

分别计算每名患者四种状态的 ON/OFF 持续时间差，再根据各态配对差值的分布使用双侧配对 t 检验或 Wilcoxon 符号秩检验，对四态一起做 BH 校正。

$$
\begin{aligned}
\Delta D_{p,k}&=D_{p,k}^{\mathrm{ON}}-D_{p,k}^{\mathrm{OFF}},\\
\overline{\Delta D}_k&=\frac{1}{n}\sum_{p=1}^{n}\Delta D_{p,k},
\qquad n=25.
\end{aligned}
$$

**符号**　$`p`$ 表示患者，$`k`$ 表示状态，两项 $`D`$ 是同一患者在 ON 和 OFF 时该状态的平均持续时间。$`\Delta D_{pk}`$ 是配对变化，负值表示 ON 时缩短。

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

### 解释

ON 条件与 M2、M4 的连续驻留特征变化有关。它说明特定 BOLD 空间模式的连续停留时间发生改变，脑功能改善与灵活性需要相应的测量证据。

**与 WEiDA 的对应**

两种方法均观察到 ON/OFF 条件下的脑状态时间动力学变化。但 WEiDA 未报告持续时间的显著正常化，因此本研究的 M2、M4 结果属于互补发现，而不是对该项指标的直接复现。

---

## 四、结论三｜ON 条件下 M4 持续时间向 HC 参照靠近

### 方法与公式

15 名健康对照的 M4 平均持续时间为 7.67 秒。对每名患者，分别算 ON 和 OFF 的 M4 持续时间与此均值相差多少秒，两个距离都取绝对值。

$$
\begin{aligned}
d_p^{\mathrm{OFF}}&=\left|D_{p,4}^{\mathrm{OFF}}-\bar D_{4,\mathrm{HC}}\right|,\\
d_p^{\mathrm{ON}}&=\left|D_{p,4}^{\mathrm{ON}}-\bar D_{4,\mathrm{HC}}\right|,\\
\Delta d_p&=d_p^{\mathrm{OFF}}-d_p^{\mathrm{ON}}.
\end{aligned}
$$

**符号**　$`D_{p4}`$ 是患者 $`p`$ 的 M4 平均持续时间，上标表示刺激条件，$`\bar{D}_{4,\mathrm{HC}}`$ 是健康对照的 M4 均值。每对竖线取距离的绝对值，$`\Delta d_p`$ 为正表示 ON 时更接近健康参照。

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

### 解释

M4 的疾病相关持续时间差异在 ON 条件下有所减小。

该方向与 WEiDA 部分动态指标向健康参照靠近的现象相似。此处估计量是单个持续时间指标与 HC 均值的绝对距离，统计等效性尚未判定。 [Round 2 健康参照报告](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/58bb1ad27964150cfa5765018967f4604804222f/BOLD_Microstate_Behavior_ON_OFF/round2/reports/ON_OFF_Round2_Report.md)

---

## 五、结论四｜ON/OFF 条件下整体微状态转换组织显著改变

### 方法与公式

在同一连续有效时间段内，对每一帧都记录紧接着的下一帧去了哪个状态，段末无下一帧时停止计数。四种起点各有四种去向，形成一张 4 行 4 列的表。以 M4 到 M1 为例，下一帧仍是 M4 的情况也计入分母。

$$
P_{ij}=\frac{N_{ij}}{\sum_{k=1}^{4}N_{ik}}
$$

**符号**　$`i`$ 是当前状态，$`j`$ 是下一帧的状态，$`N_{ij}`$ 数同一有效段内这样的相邻帧对。分母让 $`k`$ 遍历四个可能去向，包含仍停在 $`i`$ 的次数。$`P_{ij}`$ 是从 $`i`$ 出发下一帧到 $`j`$ 的概率。

对每名患者计算 12 条非对角路径的 ON−OFF 概率差，对**整条 12 维向量**做配对符号翻转，并在每次置换后重新计算固定迹收缩的 Wald 统计量。

$
\begin{aligned}
\boldsymbol\delta_p
&=\left(P_{p,ij}^{\mathrm{ON}}-P_{p,ij}^{\mathrm{OFF}}\right)_{i\ne j}
\in\mathbb R^{12},\\
\bar{\boldsymbol\delta}
&=\frac{1}{n}\sum_{p=1}^{n}\boldsymbol\delta_p,\\
\widehat\Sigma_{\alpha}
&=(1-\alpha)\widehat\Sigma+
\alpha\frac{\operatorname{tr}(\widehat\Sigma)}{12}I_{12},
\qquad\alpha=0.10,\\
W_{\mathrm{obs}}
&=n\,\bar{\boldsymbol\delta}^{\,\mathsf T}
\widehat\Sigma_{\alpha}^{-1}\bar{\boldsymbol\delta},
\qquad n=25,\\
p_{\mathrm{perm}}
&=\frac{1+\sum_{b=1}^{B}\mathbf1(W_b\ge W_{\mathrm{obs}})}{B+1},
\qquad B=10\,000.
\end{aligned}
$

**符号：** $\widehat\Sigma$ 为配对差向量的样本协方差矩阵，$I_{12}$ 为单位矩阵，$W_b$ 是第 $b$ 次**整人同号翻转**后重新估计协方差得到的平方 Wald 统计量。使用其右尾置换分布检验整体双侧变化。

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

### 解释

置换检验支持联合向量在 ON/OFF 条件间发生变化。各路径的方向、幅度和校正证据见 Round 4 路径报告。

**与 WEiDA 的对应**

两项研究均观察到神经调控条件相关的脑状态转换重组。WEiDA 主要定位了特定路径，本研究则获得了多维整体转移组织变化的统计证据。

---

## 六、结论五｜M4 的维持、进入和退出表现出方向性重组

### 方法与公式

当前帧是 M4 时，可以问两个不同的问题。第一个是下一帧有多大概率仍是 M4，第二个是已经离开 M4 时有多大概率去了 M1。两者的分母不同。

$$
P_{44}=\frac{N_{44}}{N_{41}+N_{42}+N_{43}+N_{44}}
$$

**符号**　$`N_{4j}`$ 是当前帧为 M4、下一帧为状态 $`j`$ 的次数。$`P_{44}`$ 是下一帧仍为 M4 的概率，离开 M4 的概率为 $`1-P_{44}`$。

$$
P_{41}^{\mathrm{exit}}=\frac{N_{41}}{N_{41}+N_{42}+N_{43}}
$$

**符号**　上标 $\mathrm{exit}$ 表示已经离开 M4，$P_{41}^{\mathrm{exit}}$ 是这些离开事件中下一帧为 M1 的比例。

$
P_{i4}=\frac{N_{i4}}{\sum_{j=1}^{4}N_{ij}},
\quad i\in\{1,2,3\},
\qquad P_{\mathrm{leave},4}=1-P_{44}.
$

进入 M4 的三条路径各自以 M1、M2、M3 的全部有效来源邻对为分母；离开概率与 M4 自循环概率严格互补。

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

### 解释

M4 自循环下降与连续驻留缩短来自同一标签序列。自循环与总离开概率在数学上互补。退出后最常见的组均值去向从 OFF 的 M2 变为 ON 的 M1。完整行分母和退出条件分母各有一个 36 项路径家族，两家族均无 BH 或 Holm 通过项。进入和退出方向保留为候选线索。 [M4 动力学与配对效应](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/58bb1ad27964150cfa5765018967f4604804222f/BOLD_Microstate_Behavior_ON_OFF/round5/reports/Round5_M4_Mechanistic_Report.md)

---

## 七、结论六｜M4 占用率降低主要由连续驻留时间缩短构成

### 方法与公式

占用率是该状态帧数占全部有效帧的比例，出现率是该状态的连续段数除以总有效时间。把时间都换算成秒，就能区分某种状态是每次停留变短，还是出现次数变少。

$$
C_k=\frac{F_k}{F}=D_k O_k,
\qquad O_k=\frac{R_k}{F\,\mathrm{TR}}\quad(\text{段/秒})
$$

F_k`$、# STN-DBS 帕金森病 BOLD 微状态动力学研究阶段性报告

本研究用静息态 fMRI 比较同一批帕金森病患者在脑深部刺激开启（ON）和关闭（OFF）时的脑活动。**ON 时，M2 和 M4 每次连续出现的时间平均缩短了 2.23 秒和 3.07 秒。** 患者的运动总分也平均下降了 20.68 分，但微状态变化幅度与个人运动改善幅度的关联均未通过预设的多重比较校正。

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

HC 指健康对照。本队列有 15 名 HC 提供影像参照，WEiDA 原论文报告了 16 名。项目中的 HC 评分零值是描述性约定，原始运动评估记录待核实。脑—行为关联使用患者的 ON/OFF 配对历史评分。 [临床访视审计](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/58bb1ad27964150cfa5765018967f4604804222f/BOLD_Microstate_Behavior_ON_OFF/round4/audit/Clinical_Timing_Audit_Report.md) · [WEiDA 原论文](https://doi.org/10.1038/s41531-026-01354-3)

### 1.2 微状态怎么计算

**方法流程：** 将 BOLD 信号转换为 78 个脑区的时间序列，计算 GFP 峰值，使用五折折外训练生成四张空间模板，逐帧解码并统一状态编号，最后提取时间动力学指标。

M1–M4 是四种 78 维**空间模式**；每次扫描对每帧分配一个状态标签，标签随时间的变化才是微状态序列。空间模板整体反号不影响极性不敏感的匹配结果。

#### 第一步　提取 78 个 ROI 的 BOLD 时间序列

对预处理后的 BOLD 影像按 AAL78 图谱提取各 ROI 的体素均值，之后沿用冻结流程中的 0.01–0.08 Hz 信号口径、去趋势和标准化。

$$
x_{t,r}=\frac{1}{|V_r|}\sum_{v\in V_r}b_{t,v},
\qquad X=(x_{t,r})\in\mathbb{R}^{T\times78}
$$

**符号：** $t$ 是帧号，$r\in\{1,\ldots,78\}$ 是脑区编号，$V_r$ 是该脑区的体素集合，$b_{t,v}$ 为体素信号，$x_{t,r}$ 为 ROI 均值，$T$ 为扫描时间点数。TR 为 2.1 秒。此式表示 ROI 提取，不意味着重新滤波已滤波的体素图像。

#### 第二步　计算 GFP 并选择峰值帧

对每个 ROI 在有效连续段内去趋势、在扫描内按时间标准化为 $y_{t,r}$，计算一帧的空间标准差，仅选取严格高于前后相邻有效帧的局部峰用于训练。

$$
\begin{aligned}
\bar y_t&=\frac{1}{78}\sum_{r=1}^{78}y_{t,r},\\
g_t&=\sqrt{\frac{1}{78}\sum_{r=1}^{78}(y_{t,r}-\bar y_t)^2},\\
t\in\mathcal T_{\mathrm{peak}}
&\iff g_t>g_{t-1}\ \text{且}\ g_t>g_{t+1}.
\end{aligned}
$$

**符号：** $\bar y_t$ 是该帧的 ROI 空间均值，$g_t$ 为全局场功率（GFP），$\mathcal T_{\mathrm{peak}}$ 为峰值时间点集合。前后两帧必须属于同一连续有效段。

#### 第三步　从峰值帧训练四张空间模板

对每个峰值脑图进行空间去均值与 L2 归一化，以空间相关系数平方和 GFP 峰权重衡量模板拟合，并将同一患者的 ON/OFF 放在同一留出折。

$$
\begin{aligned}
\widetilde{\boldsymbol y}_t
&=\frac{\boldsymbol y_t-\bar y_t\boldsymbol 1}
{\|\boldsymbol y_t-\bar y_t\boldsymbol 1\|_2},\\
c_{m,k}&=\operatorname{corr}
(\widetilde{\boldsymbol y}_m,\boldsymbol M_k),\\
Q&=\frac{\displaystyle\sum_{m=1}^{M}a_m\max_{1\le k\le4}c_{m,k}^{\,2}}
{\displaystyle\sum_{m=1}^{M}a_m}.
\end{aligned}
$$

**符号：** $\boldsymbol M_k\in\mathbb R^{78}$ 为第 $k$ 张空间模板，$m$ 为峰值帧编号，$M$ 为训练峰值总数，$c_{m,k}$ 为 Pearson 空间相关，$a_m$ 为训练权重。每位受试者的总训练权重为 1，同一患者的 ON/OFF 各占 0.5，再分配给峰值帧。$Q$ 是加权拟合分数，相关平方使模板整体正负号不改变得分。

#### 第四步　使用动态规划逐帧解码

对留出扫描的每个连续有效块，联合最小化逐帧模板拟合误差与状态切换惩罚，得到该块的最优标签序列。

$$
\begin{aligned}
\boldsymbol z_B^{\,*}
&=\underset{\boldsymbol z_B\in\{1,2,3,4\}^{|B|}}{\arg\min}L_B(\boldsymbol z_B),\\
L_B(\boldsymbol z_B)
&=\sum_{t\in B}w_t(1-c_{t,z_t}^{\,2})
+\lambda\!\!\sum_{\substack{t\in B\\t-1\in B}}
\mathbf1(z_t\ne z_{t-1}),\\
w_t&=\frac{g_t^2}
{\displaystyle\frac{1}{F}\sum_{u\in\mathcal T_{\mathrm{valid}}}g_u^2},
\qquad\lambda=0.04.
\end{aligned}
$$

**符号：** $B$ 是连续有效时间块，$z_t\in\{1,2,3,4\}$ 是候选状态标签，$c_{t,z_t}$ 为该帧与所选模板的空间相关，$w_t$ 为本扫描 GFP 平方归一化权重，$F$ 是有效帧数。指示函数 $\mathbf1(\cdot)$ 在相邻标签不同时为 1；不同有效块之间不累计切换次数。

#### 第五步　五折模板统一 M1–M4 编号

将各折的四张模板与第 0 折的参考模板做一一匹配，以绝对空间相关总和最大的映射统一状态编号。

$$
\begin{aligned}
h_{k,j}&=\operatorname{corr}
(\boldsymbol M_k^{(\mathrm{fold})},\boldsymbol M_j^{(0)}),\\
\pi^*&=\underset{\pi\in\mathfrak S_4}{\arg\max}
\sum_{k=1}^{4}|h_{k,\pi(k)}|,\\
s_t&=\pi^*(z_t).
\end{aligned}
$$

**符号：** $\mathfrak S_4$ 为四个状态的一一排列集合，$\pi^*(k)$ 为本折状态 $k$ 对应的参考编号，$s_t$ 为统一后的状态标签。本研究复用已冻结的匹配及质量门槛，不重新训练或重新匹配。

#### 第六步　从标签序列提取时间动力学

把每个状态的相邻有效帧合并为连续段，缺帧和状态改变均构成分段边界，据此计算平均持续时间、占用率、出现率与转移概率。

$$
\begin{aligned}
D_k&=\frac{F_k\,\mathrm{TR}}{R_k}
&&\text{(平均持续时间，秒)},\\
C_k&=\frac{F_k}{F}
&&\text{(占用率)},\\
O_k&=\frac{R_k}{F\,\mathrm{TR}}
&&\text{(出现率，段/秒)},\\
C_k&=D_k\,O_k
&&\text{(同一窗口下的恒等式)},\\
P_{ij}&=\frac{N_{ij}}{\sum_{j'=1}^{4}N_{ij'}}
&&\text{(包含自循环的转移概率)}.
\end{aligned}
$$

**符号：** $F_k$ 为状态 $k$ 的有效帧数，$R_k$ 为其连续段数，$F=\sum_k F_k$ 为全部有效帧数，$N_{ij}$ 是同一连续有效块内从状态 $i$ 到状态 $j$ 的相邻标签对数。无可计算分母时对应指标记为未定义。若出现率显示为“段/分钟”，需使用 $60O_k$。

### 1.3 计算口径与表格读法

**差值怎么看。** 同一患者的影像差值按 ON 减 OFF 计算，负数表示 ON 时该指标较小；运动改善按 OFF 减 ON 计算，正数表示评分下降。原始 $P$ 为单项检验结果，$q$ 为同一预设检验家族中的 BH-FDR 校正值。BH4、BH20、BH36、BH80 的检验家族不同，不应混用。

$
q_{(i)}=\min\left\{1,\ \min_{j\ge i}\frac{m}{j}p_{(j)}\right\},
\qquad p_{(1)}\le\cdots\le p_{(m)}.
$

**符号：** $m$ 为预先规定的检验总数，$i$ 为升序排列位置。报告 $q<0.05$ 时，表示该项通过对应家族的 BH-FDR 校正。

**复核 A3 时用到的细节。** 每次扫描保留原有的 210 帧时间轴，仅分析有效帧。 [输入与滤波核查](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/2d66fb12b5883aa3a81f30c5cf9bd749d6ffaaad/V3_BOLD_Microstate_Method_Optimization/reports/input_and_filter_audit.md) · [冻结 A3 方法](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/2d66fb12b5883aa3a81f30c5cf9bd749d6ffaaad/V4_Microstate_Statistical_Significance/reports/Statistical_Methods.md) · [标签核验](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/58bb1ad27964150cfa5765018967f4604804222f/BOLD_Microstate_Behavior_ON_OFF/round4/transition/results/Transition_Run_Manifest.json)

- F1 和 N0 用于处理信号。每个连续有效段先去线性趋势和均值，各脑区再在扫描内做时间标准化。比较脑图形状时，每帧减去 78 区的平均值，再缩放到单位长度。
- G1 用于学习模板。每位受试者的总训练权重为 1，患者的 ON 和 OFF 各占 0.5，每次扫描再把自身权重均分给峰值帧。
- S1 用动态规划逐段求出第四步的最小代价序列，缺帧两侧分别标记。

---

## 二、结论一｜帕金森患者 OFF 状态下 M4 持续时间显著延长

### 方法与公式

先算每个人每种状态的平均持续时间，再比较 25 名 OFF 患者与 15 名健康对照。表中报告组均值之差，分布符合预定条件时用 Welch t 检验，其余情况用 Mann–Whitney U 检验。

$$
\Delta\bar D_k^{\,\mathrm{OFF-HC}}
=\bar D_{k,\mathrm{OFF}}-\bar D_{k,\mathrm{HC}}
$$

**符号**　# STN-DBS 帕金森病 BOLD 微状态动力学研究阶段性报告

本研究用静息态 fMRI 比较同一批帕金森病患者在脑深部刺激开启（ON）和关闭（OFF）时的脑活动。**ON 时，M2 和 M4 每次连续出现的时间平均缩短了 2.23 秒和 3.07 秒。** 患者的运动总分也平均下降了 20.68 分，但微状态变化幅度与个人运动改善幅度的关联均未通过预设的多重比较校正。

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

HC 指健康对照。本队列有 15 名 HC 提供影像参照，WEiDA 原论文报告了 16 名。项目中的 HC 评分零值是描述性约定，原始运动评估记录待核实。脑—行为关联使用患者的 ON/OFF 配对历史评分。 [临床访视审计](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/58bb1ad27964150cfa5765018967f4604804222f/BOLD_Microstate_Behavior_ON_OFF/round4/audit/Clinical_Timing_Audit_Report.md) · [WEiDA 原论文](https://doi.org/10.1038/s41531-026-01354-3)

### 1.2 微状态怎么计算

**方法流程：** 将 BOLD 信号转换为 78 个脑区的时间序列，计算 GFP 峰值，使用五折折外训练生成四张空间模板，逐帧解码并统一状态编号，最后提取时间动力学指标。

M1–M4 是四种 78 维**空间模式**；每次扫描对每帧分配一个状态标签，标签随时间的变化才是微状态序列。空间模板整体反号不影响极性不敏感的匹配结果。

#### 第一步　提取 78 个 ROI 的 BOLD 时间序列

对预处理后的 BOLD 影像按 AAL78 图谱提取各 ROI 的体素均值，之后沿用冻结流程中的 0.01–0.08 Hz 信号口径、去趋势和标准化。

$$
x_{t,r}=\frac{1}{|V_r|}\sum_{v\in V_r}b_{t,v},
\qquad X=(x_{t,r})\in\mathbb{R}^{T\times78}
$$

**符号：** $t$ 是帧号，$r\in\{1,\ldots,78\}$ 是脑区编号，$V_r$ 是该脑区的体素集合，$b_{t,v}$ 为体素信号，$x_{t,r}$ 为 ROI 均值，$T$ 为扫描时间点数。TR 为 2.1 秒。此式表示 ROI 提取，不意味着重新滤波已滤波的体素图像。

#### 第二步　计算 GFP 并选择峰值帧

对每个 ROI 在有效连续段内去趋势、在扫描内按时间标准化为 $y_{t,r}$，计算一帧的空间标准差，仅选取严格高于前后相邻有效帧的局部峰用于训练。

$$
\begin{aligned}
\bar y_t&=\frac{1}{78}\sum_{r=1}^{78}y_{t,r},\\
g_t&=\sqrt{\frac{1}{78}\sum_{r=1}^{78}(y_{t,r}-\bar y_t)^2},\\
t\in\mathcal T_{\mathrm{peak}}
&\iff g_t>g_{t-1}\ \text{且}\ g_t>g_{t+1}.
\end{aligned}
$$

**符号：** $\bar y_t$ 是该帧的 ROI 空间均值，$g_t$ 为全局场功率（GFP），$\mathcal T_{\mathrm{peak}}$ 为峰值时间点集合。前后两帧必须属于同一连续有效段。

#### 第三步　从峰值帧训练四张空间模板

对每个峰值脑图进行空间去均值与 L2 归一化，以空间相关系数平方和 GFP 峰权重衡量模板拟合，并将同一患者的 ON/OFF 放在同一留出折。

$$
\begin{aligned}
\widetilde{\boldsymbol y}_t
&=\frac{\boldsymbol y_t-\bar y_t\boldsymbol 1}
{\|\boldsymbol y_t-\bar y_t\boldsymbol 1\|_2},\\
c_{m,k}&=\operatorname{corr}
(\widetilde{\boldsymbol y}_m,\boldsymbol M_k),\\
Q&=\frac{\displaystyle\sum_{m=1}^{M}a_m\max_{1\le k\le4}c_{m,k}^{\,2}}
{\displaystyle\sum_{m=1}^{M}a_m}.
\end{aligned}
$$

**符号：** $\boldsymbol M_k\in\mathbb R^{78}$ 为第 $k$ 张空间模板，$m$ 为峰值帧编号，$M$ 为训练峰值总数，$c_{m,k}$ 为 Pearson 空间相关，$a_m$ 为训练权重。每位受试者的总训练权重为 1，同一患者的 ON/OFF 各占 0.5，再分配给峰值帧。$Q$ 是加权拟合分数，相关平方使模板整体正负号不改变得分。

#### 第四步　使用动态规划逐帧解码

对留出扫描的每个连续有效块，联合最小化逐帧模板拟合误差与状态切换惩罚，得到该块的最优标签序列。

$$
\begin{aligned}
\boldsymbol z_B^{\,*}
&=\underset{\boldsymbol z_B\in\{1,2,3,4\}^{|B|}}{\arg\min}L_B(\boldsymbol z_B),\\
L_B(\boldsymbol z_B)
&=\sum_{t\in B}w_t(1-c_{t,z_t}^{\,2})
+\lambda\!\!\sum_{\substack{t\in B\\t-1\in B}}
\mathbf1(z_t\ne z_{t-1}),\\
w_t&=\frac{g_t^2}
{\displaystyle\frac{1}{F}\sum_{u\in\mathcal T_{\mathrm{valid}}}g_u^2},
\qquad\lambda=0.04.
\end{aligned}
$$

**符号：** $B$ 是连续有效时间块，$z_t\in\{1,2,3,4\}$ 是候选状态标签，$c_{t,z_t}$ 为该帧与所选模板的空间相关，$w_t$ 为本扫描 GFP 平方归一化权重，$F$ 是有效帧数。指示函数 $\mathbf1(\cdot)$ 在相邻标签不同时为 1；不同有效块之间不累计切换次数。

#### 第五步　五折模板统一 M1–M4 编号

将各折的四张模板与第 0 折的参考模板做一一匹配，以绝对空间相关总和最大的映射统一状态编号。

$$
\begin{aligned}
h_{k,j}&=\operatorname{corr}
(\boldsymbol M_k^{(\mathrm{fold})},\boldsymbol M_j^{(0)}),\\
\pi^*&=\underset{\pi\in\mathfrak S_4}{\arg\max}
\sum_{k=1}^{4}|h_{k,\pi(k)}|,\\
s_t&=\pi^*(z_t).
\end{aligned}
$$

**符号：** $\mathfrak S_4$ 为四个状态的一一排列集合，$\pi^*(k)$ 为本折状态 $k$ 对应的参考编号，$s_t$ 为统一后的状态标签。本研究复用已冻结的匹配及质量门槛，不重新训练或重新匹配。

#### 第六步　从标签序列提取时间动力学

把每个状态的相邻有效帧合并为连续段，缺帧和状态改变均构成分段边界，据此计算平均持续时间、占用率、出现率与转移概率。

$$
\begin{aligned}
D_k&=\frac{F_k\,\mathrm{TR}}{R_k}
&&\text{(平均持续时间，秒)},\\
C_k&=\frac{F_k}{F}
&&\text{(占用率)},\\
O_k&=\frac{R_k}{F\,\mathrm{TR}}
&&\text{(出现率，段/秒)},\\
C_k&=D_k\,O_k
&&\text{(同一窗口下的恒等式)},\\
P_{ij}&=\frac{N_{ij}}{\sum_{j'=1}^{4}N_{ij'}}
&&\text{(包含自循环的转移概率)}.
\end{aligned}
$$

**符号：** $F_k$ 为状态 $k$ 的有效帧数，$R_k$ 为其连续段数，$F=\sum_k F_k$ 为全部有效帧数，$N_{ij}$ 是同一连续有效块内从状态 $i$ 到状态 $j$ 的相邻标签对数。无可计算分母时对应指标记为未定义。若出现率显示为“段/分钟”，需使用 $60O_k$。

### 1.3 计算口径与表格读法

**差值怎么看。** 同一患者的影像差值按 ON 减 OFF 计算，负数表示 ON 时该指标较小；运动改善按 OFF 减 ON 计算，正数表示评分下降。原始 $P$ 为单项检验结果，$q$ 为同一预设检验家族中的 BH-FDR 校正值。BH4、BH20、BH36、BH80 的检验家族不同，不应混用。

$
q_{(i)}=\min\left\{1,\ \min_{j\ge i}\frac{m}{j}p_{(j)}\right\},
\qquad p_{(1)}\le\cdots\le p_{(m)}.
$

**符号：** $m$ 为预先规定的检验总数，$i$ 为升序排列位置。报告 $q<0.05$ 时，表示该项通过对应家族的 BH-FDR 校正。

**复核 A3 时用到的细节。** 每次扫描保留原有的 210 帧时间轴，仅分析有效帧。 [输入与滤波核查](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/2d66fb12b5883aa3a81f30c5cf9bd749d6ffaaad/V3_BOLD_Microstate_Method_Optimization/reports/input_and_filter_audit.md) · [冻结 A3 方法](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/2d66fb12b5883aa3a81f30c5cf9bd749d6ffaaad/V4_Microstate_Statistical_Significance/reports/Statistical_Methods.md) · [标签核验](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/58bb1ad27964150cfa5765018967f4604804222f/BOLD_Microstate_Behavior_ON_OFF/round4/transition/results/Transition_Run_Manifest.json)

- F1 和 N0 用于处理信号。每个连续有效段先去线性趋势和均值，各脑区再在扫描内做时间标准化。比较脑图形状时，每帧减去 78 区的平均值，再缩放到单位长度。
- G1 用于学习模板。每位受试者的总训练权重为 1，患者的 ON 和 OFF 各占 0.5，每次扫描再把自身权重均分给峰值帧。
- S1 用动态规划逐段求出第四步的最小代价序列，缺帧两侧分别标记。

---

## 二、结论一｜帕金森患者 OFF 状态下 M4 持续时间显著延长

### 方法与公式

先算每个人每种状态的平均持续时间，再比较 25 名 OFF 患者与 15 名健康对照。表中报告组均值之差，分布符合预定条件时用 Welch t 检验，其余情况用 Mann–Whitney U 检验。

$$
\Delta\bar D_k^{\,\mathrm{OFF-HC}}
=\bar D_{k,\mathrm{OFF}}-\bar D_{k,\mathrm{HC}}
$$

k`$ 是状态编号，两项 # STN-DBS 帕金森病 BOLD 微状态动力学研究阶段性报告

本研究用静息态 fMRI 比较同一批帕金森病患者在脑深部刺激开启（ON）和关闭（OFF）时的脑活动。**ON 时，M2 和 M4 每次连续出现的时间平均缩短了 2.23 秒和 3.07 秒。** 患者的运动总分也平均下降了 20.68 分，但微状态变化幅度与个人运动改善幅度的关联均未通过预设的多重比较校正。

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

HC 指健康对照。本队列有 15 名 HC 提供影像参照，WEiDA 原论文报告了 16 名。项目中的 HC 评分零值是描述性约定，原始运动评估记录待核实。脑—行为关联使用患者的 ON/OFF 配对历史评分。 [临床访视审计](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/58bb1ad27964150cfa5765018967f4604804222f/BOLD_Microstate_Behavior_ON_OFF/round4/audit/Clinical_Timing_Audit_Report.md) · [WEiDA 原论文](https://doi.org/10.1038/s41531-026-01354-3)

### 1.2 微状态怎么计算

**方法流程：** 将 BOLD 信号转换为 78 个脑区的时间序列，计算 GFP 峰值，使用五折折外训练生成四张空间模板，逐帧解码并统一状态编号，最后提取时间动力学指标。

M1–M4 是四种 78 维**空间模式**；每次扫描对每帧分配一个状态标签，标签随时间的变化才是微状态序列。空间模板整体反号不影响极性不敏感的匹配结果。

#### 第一步　提取 78 个 ROI 的 BOLD 时间序列

对预处理后的 BOLD 影像按 AAL78 图谱提取各 ROI 的体素均值，之后沿用冻结流程中的 0.01–0.08 Hz 信号口径、去趋势和标准化。

$$
x_{t,r}=\frac{1}{|V_r|}\sum_{v\in V_r}b_{t,v},
\qquad X=(x_{t,r})\in\mathbb{R}^{T\times78}
$$

**符号：** $t$ 是帧号，$r\in\{1,\ldots,78\}$ 是脑区编号，$V_r$ 是该脑区的体素集合，$b_{t,v}$ 为体素信号，$x_{t,r}$ 为 ROI 均值，$T$ 为扫描时间点数。TR 为 2.1 秒。此式表示 ROI 提取，不意味着重新滤波已滤波的体素图像。

#### 第二步　计算 GFP 并选择峰值帧

对每个 ROI 在有效连续段内去趋势、在扫描内按时间标准化为 $y_{t,r}$，计算一帧的空间标准差，仅选取严格高于前后相邻有效帧的局部峰用于训练。

$$
\begin{aligned}
\bar y_t&=\frac{1}{78}\sum_{r=1}^{78}y_{t,r},\\
g_t&=\sqrt{\frac{1}{78}\sum_{r=1}^{78}(y_{t,r}-\bar y_t)^2},\\
t\in\mathcal T_{\mathrm{peak}}
&\iff g_t>g_{t-1}\ \text{且}\ g_t>g_{t+1}.
\end{aligned}
$$

**符号：** $\bar y_t$ 是该帧的 ROI 空间均值，$g_t$ 为全局场功率（GFP），$\mathcal T_{\mathrm{peak}}$ 为峰值时间点集合。前后两帧必须属于同一连续有效段。

#### 第三步　从峰值帧训练四张空间模板

对每个峰值脑图进行空间去均值与 L2 归一化，以空间相关系数平方和 GFP 峰权重衡量模板拟合，并将同一患者的 ON/OFF 放在同一留出折。

$$
\begin{aligned}
\widetilde{\boldsymbol y}_t
&=\frac{\boldsymbol y_t-\bar y_t\boldsymbol 1}
{\|\boldsymbol y_t-\bar y_t\boldsymbol 1\|_2},\\
c_{m,k}&=\operatorname{corr}
(\widetilde{\boldsymbol y}_m,\boldsymbol M_k),\\
Q&=\frac{\displaystyle\sum_{m=1}^{M}a_m\max_{1\le k\le4}c_{m,k}^{\,2}}
{\displaystyle\sum_{m=1}^{M}a_m}.
\end{aligned}
$$

**符号：** $\boldsymbol M_k\in\mathbb R^{78}$ 为第 $k$ 张空间模板，$m$ 为峰值帧编号，$M$ 为训练峰值总数，$c_{m,k}$ 为 Pearson 空间相关，$a_m$ 为训练权重。每位受试者的总训练权重为 1，同一患者的 ON/OFF 各占 0.5，再分配给峰值帧。$Q$ 是加权拟合分数，相关平方使模板整体正负号不改变得分。

#### 第四步　使用动态规划逐帧解码

对留出扫描的每个连续有效块，联合最小化逐帧模板拟合误差与状态切换惩罚，得到该块的最优标签序列。

$$
\begin{aligned}
\boldsymbol z_B^{\,*}
&=\underset{\boldsymbol z_B\in\{1,2,3,4\}^{|B|}}{\arg\min}L_B(\boldsymbol z_B),\\
L_B(\boldsymbol z_B)
&=\sum_{t\in B}w_t(1-c_{t,z_t}^{\,2})
+\lambda\!\!\sum_{\substack{t\in B\\t-1\in B}}
\mathbf1(z_t\ne z_{t-1}),\\
w_t&=\frac{g_t^2}
{\displaystyle\frac{1}{F}\sum_{u\in\mathcal T_{\mathrm{valid}}}g_u^2},
\qquad\lambda=0.04.
\end{aligned}
$$

**符号：** $B$ 是连续有效时间块，$z_t\in\{1,2,3,4\}$ 是候选状态标签，$c_{t,z_t}$ 为该帧与所选模板的空间相关，$w_t$ 为本扫描 GFP 平方归一化权重，$F$ 是有效帧数。指示函数 $\mathbf1(\cdot)$ 在相邻标签不同时为 1；不同有效块之间不累计切换次数。

#### 第五步　五折模板统一 M1–M4 编号

将各折的四张模板与第 0 折的参考模板做一一匹配，以绝对空间相关总和最大的映射统一状态编号。

$$
\begin{aligned}
h_{k,j}&=\operatorname{corr}
(\boldsymbol M_k^{(\mathrm{fold})},\boldsymbol M_j^{(0)}),\\
\pi^*&=\underset{\pi\in\mathfrak S_4}{\arg\max}
\sum_{k=1}^{4}|h_{k,\pi(k)}|,\\
s_t&=\pi^*(z_t).
\end{aligned}
$$

**符号：** $\mathfrak S_4$ 为四个状态的一一排列集合，$\pi^*(k)$ 为本折状态 $k$ 对应的参考编号，$s_t$ 为统一后的状态标签。本研究复用已冻结的匹配及质量门槛，不重新训练或重新匹配。

#### 第六步　从标签序列提取时间动力学

把每个状态的相邻有效帧合并为连续段，缺帧和状态改变均构成分段边界，据此计算平均持续时间、占用率、出现率与转移概率。

$$
\begin{aligned}
D_k&=\frac{F_k\,\mathrm{TR}}{R_k}
&&\text{(平均持续时间，秒)},\\
C_k&=\frac{F_k}{F}
&&\text{(占用率)},\\
O_k&=\frac{R_k}{F\,\mathrm{TR}}
&&\text{(出现率，段/秒)},\\
C_k&=D_k\,O_k
&&\text{(同一窗口下的恒等式)},\\
P_{ij}&=\frac{N_{ij}}{\sum_{j'=1}^{4}N_{ij'}}
&&\text{(包含自循环的转移概率)}.
\end{aligned}
$$

**符号：** $F_k$ 为状态 $k$ 的有效帧数，$R_k$ 为其连续段数，$F=\sum_k F_k$ 为全部有效帧数，$N_{ij}$ 是同一连续有效块内从状态 $i$ 到状态 $j$ 的相邻标签对数。无可计算分母时对应指标记为未定义。若出现率显示为“段/分钟”，需使用 $60O_k$。

### 1.3 计算口径与表格读法

**差值怎么看。** 同一患者的影像差值按 ON 减 OFF 计算，负数表示 ON 时该指标较小；运动改善按 OFF 减 ON 计算，正数表示评分下降。原始 $P$ 为单项检验结果，$q$ 为同一预设检验家族中的 BH-FDR 校正值。BH4、BH20、BH36、BH80 的检验家族不同，不应混用。

$
q_{(i)}=\min\left\{1,\ \min_{j\ge i}\frac{m}{j}p_{(j)}\right\},
\qquad p_{(1)}\le\cdots\le p_{(m)}.
$

**符号：** $m$ 为预先规定的检验总数，$i$ 为升序排列位置。报告 $q<0.05$ 时，表示该项通过对应家族的 BH-FDR 校正。

**复核 A3 时用到的细节。** 每次扫描保留原有的 210 帧时间轴，仅分析有效帧。 [输入与滤波核查](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/2d66fb12b5883aa3a81f30c5cf9bd749d6ffaaad/V3_BOLD_Microstate_Method_Optimization/reports/input_and_filter_audit.md) · [冻结 A3 方法](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/2d66fb12b5883aa3a81f30c5cf9bd749d6ffaaad/V4_Microstate_Statistical_Significance/reports/Statistical_Methods.md) · [标签核验](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/58bb1ad27964150cfa5765018967f4604804222f/BOLD_Microstate_Behavior_ON_OFF/round4/transition/results/Transition_Run_Manifest.json)

- F1 和 N0 用于处理信号。每个连续有效段先去线性趋势和均值，各脑区再在扫描内做时间标准化。比较脑图形状时，每帧减去 78 区的平均值，再缩放到单位长度。
- G1 用于学习模板。每位受试者的总训练权重为 1，患者的 ON 和 OFF 各占 0.5，每次扫描再把自身权重均分给峰值帧。
- S1 用动态规划逐段求出第四步的最小代价序列，缺帧两侧分别标记。

---

## 二、结论一｜帕金森患者 OFF 状态下 M4 持续时间显著延长

### 方法与公式

先算每个人每种状态的平均持续时间，再比较 25 名 OFF 患者与 15 名健康对照。表中报告组均值之差，分布符合预定条件时用 Welch t 检验，其余情况用 Mann–Whitney U 检验。

$$
\Delta\bar D_k^{\,\mathrm{OFF-HC}}
=\bar D_{k,\mathrm{OFF}}-\bar D_{k,\mathrm{HC}}
$$

\bar D`$ 分别是 OFF 患者与 HC 的组内平均持续时间；差值单位为秒，正值表示 OFF 组持续时间更长。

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

### 解释

M4 在患者 OFF 条件下表现出更长的连续驻留，说明该空间状态的时间组织与健康对照不同。

这属于疾病相关的微状态时间特征，不代表 M4 必然是帕金森病特异性状态，也不能直接将其解释为运动抑制或某个功能网络的异常激活。

**与 WEiDA 的对应**

两种分析均发现了 OFF 患者与 HC 之间的脑状态动态异常，但 WEiDA 主要报告特定状态占比的异常，本研究的主要阳性指标是 M4 持续时间。

---

## 三、结论二｜ON 条件下 M2、M4 持续时间显著缩短

### 方法与公式

分别计算每名患者四种状态的 ON/OFF 持续时间差，再根据各态配对差值的分布使用双侧配对 t 检验或 Wilcoxon 符号秩检验，对四态一起做 BH 校正。

$$
\begin{aligned}
\Delta D_{p,k}&=D_{p,k}^{\mathrm{ON}}-D_{p,k}^{\mathrm{OFF}},\\
\overline{\Delta D}_k&=\frac{1}{n}\sum_{p=1}^{n}\Delta D_{p,k},
\qquad n=25.
\end{aligned}
$$

**符号**　$`p`$ 表示患者，$`k`$ 表示状态，两项 $`D`$ 是同一患者在 ON 和 OFF 时该状态的平均持续时间。$`\Delta D_{pk}`$ 是配对变化，负值表示 ON 时缩短。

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

### 解释

ON 条件与 M2、M4 的连续驻留特征变化有关。它说明特定 BOLD 空间模式的连续停留时间发生改变，脑功能改善与灵活性需要相应的测量证据。

**与 WEiDA 的对应**

两种方法均观察到 ON/OFF 条件下的脑状态时间动力学变化。但 WEiDA 未报告持续时间的显著正常化，因此本研究的 M2、M4 结果属于互补发现，而不是对该项指标的直接复现。

---

## 四、结论三｜ON 条件下 M4 持续时间向 HC 参照靠近

### 方法与公式

15 名健康对照的 M4 平均持续时间为 7.67 秒。对每名患者，分别算 ON 和 OFF 的 M4 持续时间与此均值相差多少秒，两个距离都取绝对值。

$$
\begin{aligned}
d_p^{\mathrm{OFF}}&=\left|D_{p,4}^{\mathrm{OFF}}-\bar D_{4,\mathrm{HC}}\right|,\\
d_p^{\mathrm{ON}}&=\left|D_{p,4}^{\mathrm{ON}}-\bar D_{4,\mathrm{HC}}\right|,\\
\Delta d_p&=d_p^{\mathrm{OFF}}-d_p^{\mathrm{ON}}.
\end{aligned}
$$

**符号**　$`D_{p4}`$ 是患者 $`p`$ 的 M4 平均持续时间，上标表示刺激条件，$`\bar{D}_{4,\mathrm{HC}}`$ 是健康对照的 M4 均值。每对竖线取距离的绝对值，$`\Delta d_p`$ 为正表示 ON 时更接近健康参照。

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

### 解释

M4 的疾病相关持续时间差异在 ON 条件下有所减小。

该方向与 WEiDA 部分动态指标向健康参照靠近的现象相似。此处估计量是单个持续时间指标与 HC 均值的绝对距离，统计等效性尚未判定。 [Round 2 健康参照报告](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/58bb1ad27964150cfa5765018967f4604804222f/BOLD_Microstate_Behavior_ON_OFF/round2/reports/ON_OFF_Round2_Report.md)

---

## 五、结论四｜ON/OFF 条件下整体微状态转换组织显著改变

### 方法与公式

在同一连续有效时间段内，对每一帧都记录紧接着的下一帧去了哪个状态，段末无下一帧时停止计数。四种起点各有四种去向，形成一张 4 行 4 列的表。以 M4 到 M1 为例，下一帧仍是 M4 的情况也计入分母。

$$
P_{ij}=\frac{N_{ij}}{\sum_{k=1}^{4}N_{ik}}
$$

**符号**　$`i`$ 是当前状态，$`j`$ 是下一帧的状态，$`N_{ij}`$ 数同一有效段内这样的相邻帧对。分母让 $`k`$ 遍历四个可能去向，包含仍停在 $`i`$ 的次数。$`P_{ij}`$ 是从 $`i`$ 出发下一帧到 $`j`$ 的概率。

对每名患者计算 12 条非对角路径的 ON−OFF 概率差，对**整条 12 维向量**做配对符号翻转，并在每次置换后重新计算固定迹收缩的 Wald 统计量。

$
\begin{aligned}
\boldsymbol\delta_p
&=\left(P_{p,ij}^{\mathrm{ON}}-P_{p,ij}^{\mathrm{OFF}}\right)_{i\ne j}
\in\mathbb R^{12},\\
\bar{\boldsymbol\delta}
&=\frac{1}{n}\sum_{p=1}^{n}\boldsymbol\delta_p,\\
\widehat\Sigma_{\alpha}
&=(1-\alpha)\widehat\Sigma+
\alpha\frac{\operatorname{tr}(\widehat\Sigma)}{12}I_{12},
\qquad\alpha=0.10,\\
W_{\mathrm{obs}}
&=n\,\bar{\boldsymbol\delta}^{\,\mathsf T}
\widehat\Sigma_{\alpha}^{-1}\bar{\boldsymbol\delta},
\qquad n=25,\\
p_{\mathrm{perm}}
&=\frac{1+\sum_{b=1}^{B}\mathbf1(W_b\ge W_{\mathrm{obs}})}{B+1},
\qquad B=10\,000.
\end{aligned}
$

**符号：** $\widehat\Sigma$ 为配对差向量的样本协方差矩阵，$I_{12}$ 为单位矩阵，$W_b$ 是第 $b$ 次**整人同号翻转**后重新估计协方差得到的平方 Wald 统计量。使用其右尾置换分布检验整体双侧变化。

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

### 解释

置换检验支持联合向量在 ON/OFF 条件间发生变化。各路径的方向、幅度和校正证据见 Round 4 路径报告。

**与 WEiDA 的对应**

两项研究均观察到神经调控条件相关的脑状态转换重组。WEiDA 主要定位了特定路径，本研究则获得了多维整体转移组织变化的统计证据。

---

## 六、结论五｜M4 的维持、进入和退出表现出方向性重组

### 方法与公式

当前帧是 M4 时，可以问两个不同的问题。第一个是下一帧有多大概率仍是 M4，第二个是已经离开 M4 时有多大概率去了 M1。两者的分母不同。

$$
P_{44}=\frac{N_{44}}{N_{41}+N_{42}+N_{43}+N_{44}}
$$

**符号**　$`N_{4j}`$ 是当前帧为 M4、下一帧为状态 $`j`$ 的次数。$`P_{44}`$ 是下一帧仍为 M4 的概率，离开 M4 的概率为 $`1-P_{44}`$。

$$
P_{41}^{\mathrm{exit}}=\frac{N_{41}}{N_{41}+N_{42}+N_{43}}
$$

**符号**　上标 $\mathrm{exit}$ 表示已经离开 M4，$P_{41}^{\mathrm{exit}}$ 是这些离开事件中下一帧为 M1 的比例。

$
P_{i4}=\frac{N_{i4}}{\sum_{j=1}^{4}N_{ij}},
\quad i\in\{1,2,3\},
\qquad P_{\mathrm{leave},4}=1-P_{44}.
$

进入 M4 的三条路径各自以 M1、M2、M3 的全部有效来源邻对为分母；离开概率与 M4 自循环概率严格互补。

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

### 解释

M4 自循环下降与连续驻留缩短来自同一标签序列。自循环与总离开概率在数学上互补。退出后最常见的组均值去向从 OFF 的 M2 变为 ON 的 M1。完整行分母和退出条件分母各有一个 36 项路径家族，两家族均无 BH 或 Holm 通过项。进入和退出方向保留为候选线索。 [M4 动力学与配对效应](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/58bb1ad27964150cfa5765018967f4604804222f/BOLD_Microstate_Behavior_ON_OFF/round5/reports/Round5_M4_Mechanistic_Report.md)

---

## 七、结论六｜M4 占用率降低主要由连续驻留时间缩短构成

### 方法与公式

占用率是该状态帧数占全部有效帧的比例，出现率是该状态的连续段数除以总有效时间。把时间都换算成秒，就能区分某种状态是每次停留变短，还是出现次数变少。

$$
C_k=\frac{F_k}{F}=D_k O_k,
\qquad O_k=\frac{R_k}{F\,\mathrm{TR}}\quad(\text{段/秒})
$$

F`$ 分别为该态与全部有效帧数，# STN-DBS 帕金森病 BOLD 微状态动力学研究阶段性报告

本研究用静息态 fMRI 比较同一批帕金森病患者在脑深部刺激开启（ON）和关闭（OFF）时的脑活动。**ON 时，M2 和 M4 每次连续出现的时间平均缩短了 2.23 秒和 3.07 秒。** 患者的运动总分也平均下降了 20.68 分，但微状态变化幅度与个人运动改善幅度的关联均未通过预设的多重比较校正。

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

HC 指健康对照。本队列有 15 名 HC 提供影像参照，WEiDA 原论文报告了 16 名。项目中的 HC 评分零值是描述性约定，原始运动评估记录待核实。脑—行为关联使用患者的 ON/OFF 配对历史评分。 [临床访视审计](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/58bb1ad27964150cfa5765018967f4604804222f/BOLD_Microstate_Behavior_ON_OFF/round4/audit/Clinical_Timing_Audit_Report.md) · [WEiDA 原论文](https://doi.org/10.1038/s41531-026-01354-3)

### 1.2 微状态怎么计算

**方法流程：** 将 BOLD 信号转换为 78 个脑区的时间序列，计算 GFP 峰值，使用五折折外训练生成四张空间模板，逐帧解码并统一状态编号，最后提取时间动力学指标。

M1–M4 是四种 78 维**空间模式**；每次扫描对每帧分配一个状态标签，标签随时间的变化才是微状态序列。空间模板整体反号不影响极性不敏感的匹配结果。

#### 第一步　提取 78 个 ROI 的 BOLD 时间序列

对预处理后的 BOLD 影像按 AAL78 图谱提取各 ROI 的体素均值，之后沿用冻结流程中的 0.01–0.08 Hz 信号口径、去趋势和标准化。

$$
x_{t,r}=\frac{1}{|V_r|}\sum_{v\in V_r}b_{t,v},
\qquad X=(x_{t,r})\in\mathbb{R}^{T\times78}
$$

**符号：** $t$ 是帧号，$r\in\{1,\ldots,78\}$ 是脑区编号，$V_r$ 是该脑区的体素集合，$b_{t,v}$ 为体素信号，$x_{t,r}$ 为 ROI 均值，$T$ 为扫描时间点数。TR 为 2.1 秒。此式表示 ROI 提取，不意味着重新滤波已滤波的体素图像。

#### 第二步　计算 GFP 并选择峰值帧

对每个 ROI 在有效连续段内去趋势、在扫描内按时间标准化为 $y_{t,r}$，计算一帧的空间标准差，仅选取严格高于前后相邻有效帧的局部峰用于训练。

$$
\begin{aligned}
\bar y_t&=\frac{1}{78}\sum_{r=1}^{78}y_{t,r},\\
g_t&=\sqrt{\frac{1}{78}\sum_{r=1}^{78}(y_{t,r}-\bar y_t)^2},\\
t\in\mathcal T_{\mathrm{peak}}
&\iff g_t>g_{t-1}\ \text{且}\ g_t>g_{t+1}.
\end{aligned}
$$

**符号：** $\bar y_t$ 是该帧的 ROI 空间均值，$g_t$ 为全局场功率（GFP），$\mathcal T_{\mathrm{peak}}$ 为峰值时间点集合。前后两帧必须属于同一连续有效段。

#### 第三步　从峰值帧训练四张空间模板

对每个峰值脑图进行空间去均值与 L2 归一化，以空间相关系数平方和 GFP 峰权重衡量模板拟合，并将同一患者的 ON/OFF 放在同一留出折。

$$
\begin{aligned}
\widetilde{\boldsymbol y}_t
&=\frac{\boldsymbol y_t-\bar y_t\boldsymbol 1}
{\|\boldsymbol y_t-\bar y_t\boldsymbol 1\|_2},\\
c_{m,k}&=\operatorname{corr}
(\widetilde{\boldsymbol y}_m,\boldsymbol M_k),\\
Q&=\frac{\displaystyle\sum_{m=1}^{M}a_m\max_{1\le k\le4}c_{m,k}^{\,2}}
{\displaystyle\sum_{m=1}^{M}a_m}.
\end{aligned}
$$

**符号：** $\boldsymbol M_k\in\mathbb R^{78}$ 为第 $k$ 张空间模板，$m$ 为峰值帧编号，$M$ 为训练峰值总数，$c_{m,k}$ 为 Pearson 空间相关，$a_m$ 为训练权重。每位受试者的总训练权重为 1，同一患者的 ON/OFF 各占 0.5，再分配给峰值帧。$Q$ 是加权拟合分数，相关平方使模板整体正负号不改变得分。

#### 第四步　使用动态规划逐帧解码

对留出扫描的每个连续有效块，联合最小化逐帧模板拟合误差与状态切换惩罚，得到该块的最优标签序列。

$$
\begin{aligned}
\boldsymbol z_B^{\,*}
&=\underset{\boldsymbol z_B\in\{1,2,3,4\}^{|B|}}{\arg\min}L_B(\boldsymbol z_B),\\
L_B(\boldsymbol z_B)
&=\sum_{t\in B}w_t(1-c_{t,z_t}^{\,2})
+\lambda\!\!\sum_{\substack{t\in B\\t-1\in B}}
\mathbf1(z_t\ne z_{t-1}),\\
w_t&=\frac{g_t^2}
{\displaystyle\frac{1}{F}\sum_{u\in\mathcal T_{\mathrm{valid}}}g_u^2},
\qquad\lambda=0.04.
\end{aligned}
$$

**符号：** $B$ 是连续有效时间块，$z_t\in\{1,2,3,4\}$ 是候选状态标签，$c_{t,z_t}$ 为该帧与所选模板的空间相关，$w_t$ 为本扫描 GFP 平方归一化权重，$F$ 是有效帧数。指示函数 $\mathbf1(\cdot)$ 在相邻标签不同时为 1；不同有效块之间不累计切换次数。

#### 第五步　五折模板统一 M1–M4 编号

将各折的四张模板与第 0 折的参考模板做一一匹配，以绝对空间相关总和最大的映射统一状态编号。

$$
\begin{aligned}
h_{k,j}&=\operatorname{corr}
(\boldsymbol M_k^{(\mathrm{fold})},\boldsymbol M_j^{(0)}),\\
\pi^*&=\underset{\pi\in\mathfrak S_4}{\arg\max}
\sum_{k=1}^{4}|h_{k,\pi(k)}|,\\
s_t&=\pi^*(z_t).
\end{aligned}
$$

**符号：** $\mathfrak S_4$ 为四个状态的一一排列集合，$\pi^*(k)$ 为本折状态 $k$ 对应的参考编号，$s_t$ 为统一后的状态标签。本研究复用已冻结的匹配及质量门槛，不重新训练或重新匹配。

#### 第六步　从标签序列提取时间动力学

把每个状态的相邻有效帧合并为连续段，缺帧和状态改变均构成分段边界，据此计算平均持续时间、占用率、出现率与转移概率。

$$
\begin{aligned}
D_k&=\frac{F_k\,\mathrm{TR}}{R_k}
&&\text{(平均持续时间，秒)},\\
C_k&=\frac{F_k}{F}
&&\text{(占用率)},\\
O_k&=\frac{R_k}{F\,\mathrm{TR}}
&&\text{(出现率，段/秒)},\\
C_k&=D_k\,O_k
&&\text{(同一窗口下的恒等式)},\\
P_{ij}&=\frac{N_{ij}}{\sum_{j'=1}^{4}N_{ij'}}
&&\text{(包含自循环的转移概率)}.
\end{aligned}
$$

**符号：** $F_k$ 为状态 $k$ 的有效帧数，$R_k$ 为其连续段数，$F=\sum_k F_k$ 为全部有效帧数，$N_{ij}$ 是同一连续有效块内从状态 $i$ 到状态 $j$ 的相邻标签对数。无可计算分母时对应指标记为未定义。若出现率显示为“段/分钟”，需使用 $60O_k$。

### 1.3 计算口径与表格读法

**差值怎么看。** 同一患者的影像差值按 ON 减 OFF 计算，负数表示 ON 时该指标较小；运动改善按 OFF 减 ON 计算，正数表示评分下降。原始 $P$ 为单项检验结果，$q$ 为同一预设检验家族中的 BH-FDR 校正值。BH4、BH20、BH36、BH80 的检验家族不同，不应混用。

$
q_{(i)}=\min\left\{1,\ \min_{j\ge i}\frac{m}{j}p_{(j)}\right\},
\qquad p_{(1)}\le\cdots\le p_{(m)}.
$

**符号：** $m$ 为预先规定的检验总数，$i$ 为升序排列位置。报告 $q<0.05$ 时，表示该项通过对应家族的 BH-FDR 校正。

**复核 A3 时用到的细节。** 每次扫描保留原有的 210 帧时间轴，仅分析有效帧。 [输入与滤波核查](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/2d66fb12b5883aa3a81f30c5cf9bd749d6ffaaad/V3_BOLD_Microstate_Method_Optimization/reports/input_and_filter_audit.md) · [冻结 A3 方法](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/2d66fb12b5883aa3a81f30c5cf9bd749d6ffaaad/V4_Microstate_Statistical_Significance/reports/Statistical_Methods.md) · [标签核验](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/58bb1ad27964150cfa5765018967f4604804222f/BOLD_Microstate_Behavior_ON_OFF/round4/transition/results/Transition_Run_Manifest.json)

- F1 和 N0 用于处理信号。每个连续有效段先去线性趋势和均值，各脑区再在扫描内做时间标准化。比较脑图形状时，每帧减去 78 区的平均值，再缩放到单位长度。
- G1 用于学习模板。每位受试者的总训练权重为 1，患者的 ON 和 OFF 各占 0.5，每次扫描再把自身权重均分给峰值帧。
- S1 用动态规划逐段求出第四步的最小代价序列，缺帧两侧分别标记。

---

## 二、结论一｜帕金森患者 OFF 状态下 M4 持续时间显著延长

### 方法与公式

先算每个人每种状态的平均持续时间，再比较 25 名 OFF 患者与 15 名健康对照。表中报告组均值之差，分布符合预定条件时用 Welch t 检验，其余情况用 Mann–Whitney U 检验。

$$
\Delta\bar D_k^{\,\mathrm{OFF-HC}}
=\bar D_{k,\mathrm{OFF}}-\bar D_{k,\mathrm{HC}}
$$

**符号**　# STN-DBS 帕金森病 BOLD 微状态动力学研究阶段性报告

本研究用静息态 fMRI 比较同一批帕金森病患者在脑深部刺激开启（ON）和关闭（OFF）时的脑活动。**ON 时，M2 和 M4 每次连续出现的时间平均缩短了 2.23 秒和 3.07 秒。** 患者的运动总分也平均下降了 20.68 分，但微状态变化幅度与个人运动改善幅度的关联均未通过预设的多重比较校正。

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

HC 指健康对照。本队列有 15 名 HC 提供影像参照，WEiDA 原论文报告了 16 名。项目中的 HC 评分零值是描述性约定，原始运动评估记录待核实。脑—行为关联使用患者的 ON/OFF 配对历史评分。 [临床访视审计](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/58bb1ad27964150cfa5765018967f4604804222f/BOLD_Microstate_Behavior_ON_OFF/round4/audit/Clinical_Timing_Audit_Report.md) · [WEiDA 原论文](https://doi.org/10.1038/s41531-026-01354-3)

### 1.2 微状态怎么计算

**方法流程：** 将 BOLD 信号转换为 78 个脑区的时间序列，计算 GFP 峰值，使用五折折外训练生成四张空间模板，逐帧解码并统一状态编号，最后提取时间动力学指标。

M1–M4 是四种 78 维**空间模式**；每次扫描对每帧分配一个状态标签，标签随时间的变化才是微状态序列。空间模板整体反号不影响极性不敏感的匹配结果。

#### 第一步　提取 78 个 ROI 的 BOLD 时间序列

对预处理后的 BOLD 影像按 AAL78 图谱提取各 ROI 的体素均值，之后沿用冻结流程中的 0.01–0.08 Hz 信号口径、去趋势和标准化。

$$
x_{t,r}=\frac{1}{|V_r|}\sum_{v\in V_r}b_{t,v},
\qquad X=(x_{t,r})\in\mathbb{R}^{T\times78}
$$

**符号：** $t$ 是帧号，$r\in\{1,\ldots,78\}$ 是脑区编号，$V_r$ 是该脑区的体素集合，$b_{t,v}$ 为体素信号，$x_{t,r}$ 为 ROI 均值，$T$ 为扫描时间点数。TR 为 2.1 秒。此式表示 ROI 提取，不意味着重新滤波已滤波的体素图像。

#### 第二步　计算 GFP 并选择峰值帧

对每个 ROI 在有效连续段内去趋势、在扫描内按时间标准化为 $y_{t,r}$，计算一帧的空间标准差，仅选取严格高于前后相邻有效帧的局部峰用于训练。

$$
\begin{aligned}
\bar y_t&=\frac{1}{78}\sum_{r=1}^{78}y_{t,r},\\
g_t&=\sqrt{\frac{1}{78}\sum_{r=1}^{78}(y_{t,r}-\bar y_t)^2},\\
t\in\mathcal T_{\mathrm{peak}}
&\iff g_t>g_{t-1}\ \text{且}\ g_t>g_{t+1}.
\end{aligned}
$$

**符号：** $\bar y_t$ 是该帧的 ROI 空间均值，$g_t$ 为全局场功率（GFP），$\mathcal T_{\mathrm{peak}}$ 为峰值时间点集合。前后两帧必须属于同一连续有效段。

#### 第三步　从峰值帧训练四张空间模板

对每个峰值脑图进行空间去均值与 L2 归一化，以空间相关系数平方和 GFP 峰权重衡量模板拟合，并将同一患者的 ON/OFF 放在同一留出折。

$$
\begin{aligned}
\widetilde{\boldsymbol y}_t
&=\frac{\boldsymbol y_t-\bar y_t\boldsymbol 1}
{\|\boldsymbol y_t-\bar y_t\boldsymbol 1\|_2},\\
c_{m,k}&=\operatorname{corr}
(\widetilde{\boldsymbol y}_m,\boldsymbol M_k),\\
Q&=\frac{\displaystyle\sum_{m=1}^{M}a_m\max_{1\le k\le4}c_{m,k}^{\,2}}
{\displaystyle\sum_{m=1}^{M}a_m}.
\end{aligned}
$$

**符号：** $\boldsymbol M_k\in\mathbb R^{78}$ 为第 $k$ 张空间模板，$m$ 为峰值帧编号，$M$ 为训练峰值总数，$c_{m,k}$ 为 Pearson 空间相关，$a_m$ 为训练权重。每位受试者的总训练权重为 1，同一患者的 ON/OFF 各占 0.5，再分配给峰值帧。$Q$ 是加权拟合分数，相关平方使模板整体正负号不改变得分。

#### 第四步　使用动态规划逐帧解码

对留出扫描的每个连续有效块，联合最小化逐帧模板拟合误差与状态切换惩罚，得到该块的最优标签序列。

$$
\begin{aligned}
\boldsymbol z_B^{\,*}
&=\underset{\boldsymbol z_B\in\{1,2,3,4\}^{|B|}}{\arg\min}L_B(\boldsymbol z_B),\\
L_B(\boldsymbol z_B)
&=\sum_{t\in B}w_t(1-c_{t,z_t}^{\,2})
+\lambda\!\!\sum_{\substack{t\in B\\t-1\in B}}
\mathbf1(z_t\ne z_{t-1}),\\
w_t&=\frac{g_t^2}
{\displaystyle\frac{1}{F}\sum_{u\in\mathcal T_{\mathrm{valid}}}g_u^2},
\qquad\lambda=0.04.
\end{aligned}
$$

**符号：** $B$ 是连续有效时间块，$z_t\in\{1,2,3,4\}$ 是候选状态标签，$c_{t,z_t}$ 为该帧与所选模板的空间相关，$w_t$ 为本扫描 GFP 平方归一化权重，$F$ 是有效帧数。指示函数 $\mathbf1(\cdot)$ 在相邻标签不同时为 1；不同有效块之间不累计切换次数。

#### 第五步　五折模板统一 M1–M4 编号

将各折的四张模板与第 0 折的参考模板做一一匹配，以绝对空间相关总和最大的映射统一状态编号。

$$
\begin{aligned}
h_{k,j}&=\operatorname{corr}
(\boldsymbol M_k^{(\mathrm{fold})},\boldsymbol M_j^{(0)}),\\
\pi^*&=\underset{\pi\in\mathfrak S_4}{\arg\max}
\sum_{k=1}^{4}|h_{k,\pi(k)}|,\\
s_t&=\pi^*(z_t).
\end{aligned}
$$

**符号：** $\mathfrak S_4$ 为四个状态的一一排列集合，$\pi^*(k)$ 为本折状态 $k$ 对应的参考编号，$s_t$ 为统一后的状态标签。本研究复用已冻结的匹配及质量门槛，不重新训练或重新匹配。

#### 第六步　从标签序列提取时间动力学

把每个状态的相邻有效帧合并为连续段，缺帧和状态改变均构成分段边界，据此计算平均持续时间、占用率、出现率与转移概率。

$$
\begin{aligned}
D_k&=\frac{F_k\,\mathrm{TR}}{R_k}
&&\text{(平均持续时间，秒)},\\
C_k&=\frac{F_k}{F}
&&\text{(占用率)},\\
O_k&=\frac{R_k}{F\,\mathrm{TR}}
&&\text{(出现率，段/秒)},\\
C_k&=D_k\,O_k
&&\text{(同一窗口下的恒等式)},\\
P_{ij}&=\frac{N_{ij}}{\sum_{j'=1}^{4}N_{ij'}}
&&\text{(包含自循环的转移概率)}.
\end{aligned}
$$

**符号：** $F_k$ 为状态 $k$ 的有效帧数，$R_k$ 为其连续段数，$F=\sum_k F_k$ 为全部有效帧数，$N_{ij}$ 是同一连续有效块内从状态 $i$ 到状态 $j$ 的相邻标签对数。无可计算分母时对应指标记为未定义。若出现率显示为“段/分钟”，需使用 $60O_k$。

### 1.3 计算口径与表格读法

**差值怎么看。** 同一患者的影像差值按 ON 减 OFF 计算，负数表示 ON 时该指标较小；运动改善按 OFF 减 ON 计算，正数表示评分下降。原始 $P$ 为单项检验结果，$q$ 为同一预设检验家族中的 BH-FDR 校正值。BH4、BH20、BH36、BH80 的检验家族不同，不应混用。

$
q_{(i)}=\min\left\{1,\ \min_{j\ge i}\frac{m}{j}p_{(j)}\right\},
\qquad p_{(1)}\le\cdots\le p_{(m)}.
$

**符号：** $m$ 为预先规定的检验总数，$i$ 为升序排列位置。报告 $q<0.05$ 时，表示该项通过对应家族的 BH-FDR 校正。

**复核 A3 时用到的细节。** 每次扫描保留原有的 210 帧时间轴，仅分析有效帧。 [输入与滤波核查](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/2d66fb12b5883aa3a81f30c5cf9bd749d6ffaaad/V3_BOLD_Microstate_Method_Optimization/reports/input_and_filter_audit.md) · [冻结 A3 方法](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/2d66fb12b5883aa3a81f30c5cf9bd749d6ffaaad/V4_Microstate_Statistical_Significance/reports/Statistical_Methods.md) · [标签核验](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/58bb1ad27964150cfa5765018967f4604804222f/BOLD_Microstate_Behavior_ON_OFF/round4/transition/results/Transition_Run_Manifest.json)

- F1 和 N0 用于处理信号。每个连续有效段先去线性趋势和均值，各脑区再在扫描内做时间标准化。比较脑图形状时，每帧减去 78 区的平均值，再缩放到单位长度。
- G1 用于学习模板。每位受试者的总训练权重为 1，患者的 ON 和 OFF 各占 0.5，每次扫描再把自身权重均分给峰值帧。
- S1 用动态规划逐段求出第四步的最小代价序列，缺帧两侧分别标记。

---

## 二、结论一｜帕金森患者 OFF 状态下 M4 持续时间显著延长

### 方法与公式

先算每个人每种状态的平均持续时间，再比较 25 名 OFF 患者与 15 名健康对照。表中报告组均值之差，分布符合预定条件时用 Welch t 检验，其余情况用 Mann–Whitney U 检验。

$$
\Delta\bar D_k^{\,\mathrm{OFF-HC}}
=\bar D_{k,\mathrm{OFF}}-\bar D_{k,\mathrm{HC}}
$$

k`$ 是状态编号，两项 # STN-DBS 帕金森病 BOLD 微状态动力学研究阶段性报告

本研究用静息态 fMRI 比较同一批帕金森病患者在脑深部刺激开启（ON）和关闭（OFF）时的脑活动。**ON 时，M2 和 M4 每次连续出现的时间平均缩短了 2.23 秒和 3.07 秒。** 患者的运动总分也平均下降了 20.68 分，但微状态变化幅度与个人运动改善幅度的关联均未通过预设的多重比较校正。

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

HC 指健康对照。本队列有 15 名 HC 提供影像参照，WEiDA 原论文报告了 16 名。项目中的 HC 评分零值是描述性约定，原始运动评估记录待核实。脑—行为关联使用患者的 ON/OFF 配对历史评分。 [临床访视审计](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/58bb1ad27964150cfa5765018967f4604804222f/BOLD_Microstate_Behavior_ON_OFF/round4/audit/Clinical_Timing_Audit_Report.md) · [WEiDA 原论文](https://doi.org/10.1038/s41531-026-01354-3)

### 1.2 微状态怎么计算

**方法流程：** 将 BOLD 信号转换为 78 个脑区的时间序列，计算 GFP 峰值，使用五折折外训练生成四张空间模板，逐帧解码并统一状态编号，最后提取时间动力学指标。

M1–M4 是四种 78 维**空间模式**；每次扫描对每帧分配一个状态标签，标签随时间的变化才是微状态序列。空间模板整体反号不影响极性不敏感的匹配结果。

#### 第一步　提取 78 个 ROI 的 BOLD 时间序列

对预处理后的 BOLD 影像按 AAL78 图谱提取各 ROI 的体素均值，之后沿用冻结流程中的 0.01–0.08 Hz 信号口径、去趋势和标准化。

$$
x_{t,r}=\frac{1}{|V_r|}\sum_{v\in V_r}b_{t,v},
\qquad X=(x_{t,r})\in\mathbb{R}^{T\times78}
$$

**符号：** $t$ 是帧号，$r\in\{1,\ldots,78\}$ 是脑区编号，$V_r$ 是该脑区的体素集合，$b_{t,v}$ 为体素信号，$x_{t,r}$ 为 ROI 均值，$T$ 为扫描时间点数。TR 为 2.1 秒。此式表示 ROI 提取，不意味着重新滤波已滤波的体素图像。

#### 第二步　计算 GFP 并选择峰值帧

对每个 ROI 在有效连续段内去趋势、在扫描内按时间标准化为 $y_{t,r}$，计算一帧的空间标准差，仅选取严格高于前后相邻有效帧的局部峰用于训练。

$$
\begin{aligned}
\bar y_t&=\frac{1}{78}\sum_{r=1}^{78}y_{t,r},\\
g_t&=\sqrt{\frac{1}{78}\sum_{r=1}^{78}(y_{t,r}-\bar y_t)^2},\\
t\in\mathcal T_{\mathrm{peak}}
&\iff g_t>g_{t-1}\ \text{且}\ g_t>g_{t+1}.
\end{aligned}
$$

**符号：** $\bar y_t$ 是该帧的 ROI 空间均值，$g_t$ 为全局场功率（GFP），$\mathcal T_{\mathrm{peak}}$ 为峰值时间点集合。前后两帧必须属于同一连续有效段。

#### 第三步　从峰值帧训练四张空间模板

对每个峰值脑图进行空间去均值与 L2 归一化，以空间相关系数平方和 GFP 峰权重衡量模板拟合，并将同一患者的 ON/OFF 放在同一留出折。

$$
\begin{aligned}
\widetilde{\boldsymbol y}_t
&=\frac{\boldsymbol y_t-\bar y_t\boldsymbol 1}
{\|\boldsymbol y_t-\bar y_t\boldsymbol 1\|_2},\\
c_{m,k}&=\operatorname{corr}
(\widetilde{\boldsymbol y}_m,\boldsymbol M_k),\\
Q&=\frac{\displaystyle\sum_{m=1}^{M}a_m\max_{1\le k\le4}c_{m,k}^{\,2}}
{\displaystyle\sum_{m=1}^{M}a_m}.
\end{aligned}
$$

**符号：** $\boldsymbol M_k\in\mathbb R^{78}$ 为第 $k$ 张空间模板，$m$ 为峰值帧编号，$M$ 为训练峰值总数，$c_{m,k}$ 为 Pearson 空间相关，$a_m$ 为训练权重。每位受试者的总训练权重为 1，同一患者的 ON/OFF 各占 0.5，再分配给峰值帧。$Q$ 是加权拟合分数，相关平方使模板整体正负号不改变得分。

#### 第四步　使用动态规划逐帧解码

对留出扫描的每个连续有效块，联合最小化逐帧模板拟合误差与状态切换惩罚，得到该块的最优标签序列。

$$
\begin{aligned}
\boldsymbol z_B^{\,*}
&=\underset{\boldsymbol z_B\in\{1,2,3,4\}^{|B|}}{\arg\min}L_B(\boldsymbol z_B),\\
L_B(\boldsymbol z_B)
&=\sum_{t\in B}w_t(1-c_{t,z_t}^{\,2})
+\lambda\!\!\sum_{\substack{t\in B\\t-1\in B}}
\mathbf1(z_t\ne z_{t-1}),\\
w_t&=\frac{g_t^2}
{\displaystyle\frac{1}{F}\sum_{u\in\mathcal T_{\mathrm{valid}}}g_u^2},
\qquad\lambda=0.04.
\end{aligned}
$$

**符号：** $B$ 是连续有效时间块，$z_t\in\{1,2,3,4\}$ 是候选状态标签，$c_{t,z_t}$ 为该帧与所选模板的空间相关，$w_t$ 为本扫描 GFP 平方归一化权重，$F$ 是有效帧数。指示函数 $\mathbf1(\cdot)$ 在相邻标签不同时为 1；不同有效块之间不累计切换次数。

#### 第五步　五折模板统一 M1–M4 编号

将各折的四张模板与第 0 折的参考模板做一一匹配，以绝对空间相关总和最大的映射统一状态编号。

$$
\begin{aligned}
h_{k,j}&=\operatorname{corr}
(\boldsymbol M_k^{(\mathrm{fold})},\boldsymbol M_j^{(0)}),\\
\pi^*&=\underset{\pi\in\mathfrak S_4}{\arg\max}
\sum_{k=1}^{4}|h_{k,\pi(k)}|,\\
s_t&=\pi^*(z_t).
\end{aligned}
$$

**符号：** $\mathfrak S_4$ 为四个状态的一一排列集合，$\pi^*(k)$ 为本折状态 $k$ 对应的参考编号，$s_t$ 为统一后的状态标签。本研究复用已冻结的匹配及质量门槛，不重新训练或重新匹配。

#### 第六步　从标签序列提取时间动力学

把每个状态的相邻有效帧合并为连续段，缺帧和状态改变均构成分段边界，据此计算平均持续时间、占用率、出现率与转移概率。

$$
\begin{aligned}
D_k&=\frac{F_k\,\mathrm{TR}}{R_k}
&&\text{(平均持续时间，秒)},\\
C_k&=\frac{F_k}{F}
&&\text{(占用率)},\\
O_k&=\frac{R_k}{F\,\mathrm{TR}}
&&\text{(出现率，段/秒)},\\
C_k&=D_k\,O_k
&&\text{(同一窗口下的恒等式)},\\
P_{ij}&=\frac{N_{ij}}{\sum_{j'=1}^{4}N_{ij'}}
&&\text{(包含自循环的转移概率)}.
\end{aligned}
$$

**符号：** $F_k$ 为状态 $k$ 的有效帧数，$R_k$ 为其连续段数，$F=\sum_k F_k$ 为全部有效帧数，$N_{ij}$ 是同一连续有效块内从状态 $i$ 到状态 $j$ 的相邻标签对数。无可计算分母时对应指标记为未定义。若出现率显示为“段/分钟”，需使用 $60O_k$。

### 1.3 计算口径与表格读法

**差值怎么看。** 同一患者的影像差值按 ON 减 OFF 计算，负数表示 ON 时该指标较小；运动改善按 OFF 减 ON 计算，正数表示评分下降。原始 $P$ 为单项检验结果，$q$ 为同一预设检验家族中的 BH-FDR 校正值。BH4、BH20、BH36、BH80 的检验家族不同，不应混用。

$
q_{(i)}=\min\left\{1,\ \min_{j\ge i}\frac{m}{j}p_{(j)}\right\},
\qquad p_{(1)}\le\cdots\le p_{(m)}.
$

**符号：** $m$ 为预先规定的检验总数，$i$ 为升序排列位置。报告 $q<0.05$ 时，表示该项通过对应家族的 BH-FDR 校正。

**复核 A3 时用到的细节。** 每次扫描保留原有的 210 帧时间轴，仅分析有效帧。 [输入与滤波核查](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/2d66fb12b5883aa3a81f30c5cf9bd749d6ffaaad/V3_BOLD_Microstate_Method_Optimization/reports/input_and_filter_audit.md) · [冻结 A3 方法](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/2d66fb12b5883aa3a81f30c5cf9bd749d6ffaaad/V4_Microstate_Statistical_Significance/reports/Statistical_Methods.md) · [标签核验](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/58bb1ad27964150cfa5765018967f4604804222f/BOLD_Microstate_Behavior_ON_OFF/round4/transition/results/Transition_Run_Manifest.json)

- F1 和 N0 用于处理信号。每个连续有效段先去线性趋势和均值，各脑区再在扫描内做时间标准化。比较脑图形状时，每帧减去 78 区的平均值，再缩放到单位长度。
- G1 用于学习模板。每位受试者的总训练权重为 1，患者的 ON 和 OFF 各占 0.5，每次扫描再把自身权重均分给峰值帧。
- S1 用动态规划逐段求出第四步的最小代价序列，缺帧两侧分别标记。

---

## 二、结论一｜帕金森患者 OFF 状态下 M4 持续时间显著延长

### 方法与公式

先算每个人每种状态的平均持续时间，再比较 25 名 OFF 患者与 15 名健康对照。表中报告组均值之差，分布符合预定条件时用 Welch t 检验，其余情况用 Mann–Whitney U 检验。

$$
\Delta\bar D_k^{\,\mathrm{OFF-HC}}
=\bar D_{k,\mathrm{OFF}}-\bar D_{k,\mathrm{HC}}
$$

\bar D`$ 分别是 OFF 患者与 HC 的组内平均持续时间；差值单位为秒，正值表示 OFF 组持续时间更长。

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

### 解释

M4 在患者 OFF 条件下表现出更长的连续驻留，说明该空间状态的时间组织与健康对照不同。

这属于疾病相关的微状态时间特征，不代表 M4 必然是帕金森病特异性状态，也不能直接将其解释为运动抑制或某个功能网络的异常激活。

**与 WEiDA 的对应**

两种分析均发现了 OFF 患者与 HC 之间的脑状态动态异常，但 WEiDA 主要报告特定状态占比的异常，本研究的主要阳性指标是 M4 持续时间。

---

## 三、结论二｜ON 条件下 M2、M4 持续时间显著缩短

### 方法与公式

分别计算每名患者四种状态的 ON/OFF 持续时间差，再根据各态配对差值的分布使用双侧配对 t 检验或 Wilcoxon 符号秩检验，对四态一起做 BH 校正。

$$
\begin{aligned}
\Delta D_{p,k}&=D_{p,k}^{\mathrm{ON}}-D_{p,k}^{\mathrm{OFF}},\\
\overline{\Delta D}_k&=\frac{1}{n}\sum_{p=1}^{n}\Delta D_{p,k},
\qquad n=25.
\end{aligned}
$$

**符号**　$`p`$ 表示患者，$`k`$ 表示状态，两项 $`D`$ 是同一患者在 ON 和 OFF 时该状态的平均持续时间。$`\Delta D_{pk}`$ 是配对变化，负值表示 ON 时缩短。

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

### 解释

ON 条件与 M2、M4 的连续驻留特征变化有关。它说明特定 BOLD 空间模式的连续停留时间发生改变，脑功能改善与灵活性需要相应的测量证据。

**与 WEiDA 的对应**

两种方法均观察到 ON/OFF 条件下的脑状态时间动力学变化。但 WEiDA 未报告持续时间的显著正常化，因此本研究的 M2、M4 结果属于互补发现，而不是对该项指标的直接复现。

---

## 四、结论三｜ON 条件下 M4 持续时间向 HC 参照靠近

### 方法与公式

15 名健康对照的 M4 平均持续时间为 7.67 秒。对每名患者，分别算 ON 和 OFF 的 M4 持续时间与此均值相差多少秒，两个距离都取绝对值。

$$
\begin{aligned}
d_p^{\mathrm{OFF}}&=\left|D_{p,4}^{\mathrm{OFF}}-\bar D_{4,\mathrm{HC}}\right|,\\
d_p^{\mathrm{ON}}&=\left|D_{p,4}^{\mathrm{ON}}-\bar D_{4,\mathrm{HC}}\right|,\\
\Delta d_p&=d_p^{\mathrm{OFF}}-d_p^{\mathrm{ON}}.
\end{aligned}
$$

**符号**　$`D_{p4}`$ 是患者 $`p`$ 的 M4 平均持续时间，上标表示刺激条件，$`\bar{D}_{4,\mathrm{HC}}`$ 是健康对照的 M4 均值。每对竖线取距离的绝对值，$`\Delta d_p`$ 为正表示 ON 时更接近健康参照。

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

### 解释

M4 的疾病相关持续时间差异在 ON 条件下有所减小。

该方向与 WEiDA 部分动态指标向健康参照靠近的现象相似。此处估计量是单个持续时间指标与 HC 均值的绝对距离，统计等效性尚未判定。 [Round 2 健康参照报告](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/58bb1ad27964150cfa5765018967f4604804222f/BOLD_Microstate_Behavior_ON_OFF/round2/reports/ON_OFF_Round2_Report.md)

---

## 五、结论四｜ON/OFF 条件下整体微状态转换组织显著改变

### 方法与公式

在同一连续有效时间段内，对每一帧都记录紧接着的下一帧去了哪个状态，段末无下一帧时停止计数。四种起点各有四种去向，形成一张 4 行 4 列的表。以 M4 到 M1 为例，下一帧仍是 M4 的情况也计入分母。

$$
P_{ij}=\frac{N_{ij}}{\sum_{k=1}^{4}N_{ik}}
$$

**符号**　$`i`$ 是当前状态，$`j`$ 是下一帧的状态，$`N_{ij}`$ 数同一有效段内这样的相邻帧对。分母让 $`k`$ 遍历四个可能去向，包含仍停在 $`i`$ 的次数。$`P_{ij}`$ 是从 $`i`$ 出发下一帧到 $`j`$ 的概率。

对每名患者计算 12 条非对角路径的 ON−OFF 概率差，对**整条 12 维向量**做配对符号翻转，并在每次置换后重新计算固定迹收缩的 Wald 统计量。

$
\begin{aligned}
\boldsymbol\delta_p
&=\left(P_{p,ij}^{\mathrm{ON}}-P_{p,ij}^{\mathrm{OFF}}\right)_{i\ne j}
\in\mathbb R^{12},\\
\bar{\boldsymbol\delta}
&=\frac{1}{n}\sum_{p=1}^{n}\boldsymbol\delta_p,\\
\widehat\Sigma_{\alpha}
&=(1-\alpha)\widehat\Sigma+
\alpha\frac{\operatorname{tr}(\widehat\Sigma)}{12}I_{12},
\qquad\alpha=0.10,\\
W_{\mathrm{obs}}
&=n\,\bar{\boldsymbol\delta}^{\,\mathsf T}
\widehat\Sigma_{\alpha}^{-1}\bar{\boldsymbol\delta},
\qquad n=25,\\
p_{\mathrm{perm}}
&=\frac{1+\sum_{b=1}^{B}\mathbf1(W_b\ge W_{\mathrm{obs}})}{B+1},
\qquad B=10\,000.
\end{aligned}
$

**符号：** $\widehat\Sigma$ 为配对差向量的样本协方差矩阵，$I_{12}$ 为单位矩阵，$W_b$ 是第 $b$ 次**整人同号翻转**后重新估计协方差得到的平方 Wald 统计量。使用其右尾置换分布检验整体双侧变化。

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

### 解释

置换检验支持联合向量在 ON/OFF 条件间发生变化。各路径的方向、幅度和校正证据见 Round 4 路径报告。

**与 WEiDA 的对应**

两项研究均观察到神经调控条件相关的脑状态转换重组。WEiDA 主要定位了特定路径，本研究则获得了多维整体转移组织变化的统计证据。

---

## 六、结论五｜M4 的维持、进入和退出表现出方向性重组

### 方法与公式

当前帧是 M4 时，可以问两个不同的问题。第一个是下一帧有多大概率仍是 M4，第二个是已经离开 M4 时有多大概率去了 M1。两者的分母不同。

$$
P_{44}=\frac{N_{44}}{N_{41}+N_{42}+N_{43}+N_{44}}
$$

**符号**　$`N_{4j}`$ 是当前帧为 M4、下一帧为状态 $`j`$ 的次数。$`P_{44}`$ 是下一帧仍为 M4 的概率，离开 M4 的概率为 $`1-P_{44}`$。

$$
P_{41}^{\mathrm{exit}}=\frac{N_{41}}{N_{41}+N_{42}+N_{43}}
$$

**符号**　上标 $\mathrm{exit}$ 表示已经离开 M4，$P_{41}^{\mathrm{exit}}$ 是这些离开事件中下一帧为 M1 的比例。

$
P_{i4}=\frac{N_{i4}}{\sum_{j=1}^{4}N_{ij}},
\quad i\in\{1,2,3\},
\qquad P_{\mathrm{leave},4}=1-P_{44}.
$

进入 M4 的三条路径各自以 M1、M2、M3 的全部有效来源邻对为分母；离开概率与 M4 自循环概率严格互补。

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

### 解释

M4 自循环下降与连续驻留缩短来自同一标签序列。自循环与总离开概率在数学上互补。退出后最常见的组均值去向从 OFF 的 M2 变为 ON 的 M1。完整行分母和退出条件分母各有一个 36 项路径家族，两家族均无 BH 或 Holm 通过项。进入和退出方向保留为候选线索。 [M4 动力学与配对效应](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/58bb1ad27964150cfa5765018967f4604804222f/BOLD_Microstate_Behavior_ON_OFF/round5/reports/Round5_M4_Mechanistic_Report.md)

---

## 七、结论六｜M4 占用率降低主要由连续驻留时间缩短构成

### 方法与公式

占用率是该状态帧数占全部有效帧的比例，出现率是该状态的连续段数除以总有效时间。把时间都换算成秒，就能区分某种状态是每次停留变短，还是出现次数变少。

$$
C_k=\frac{F_k}{F}=D_k O_k,
\qquad O_k=\frac{R_k}{F\,\mathrm{TR}}\quad(\text{段/秒})
$$

R_k`$ 是连续段数；# STN-DBS 帕金森病 BOLD 微状态动力学研究阶段性报告

本研究用静息态 fMRI 比较同一批帕金森病患者在脑深部刺激开启（ON）和关闭（OFF）时的脑活动。**ON 时，M2 和 M4 每次连续出现的时间平均缩短了 2.23 秒和 3.07 秒。** 患者的运动总分也平均下降了 20.68 分，但微状态变化幅度与个人运动改善幅度的关联均未通过预设的多重比较校正。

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

HC 指健康对照。本队列有 15 名 HC 提供影像参照，WEiDA 原论文报告了 16 名。项目中的 HC 评分零值是描述性约定，原始运动评估记录待核实。脑—行为关联使用患者的 ON/OFF 配对历史评分。 [临床访视审计](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/58bb1ad27964150cfa5765018967f4604804222f/BOLD_Microstate_Behavior_ON_OFF/round4/audit/Clinical_Timing_Audit_Report.md) · [WEiDA 原论文](https://doi.org/10.1038/s41531-026-01354-3)

### 1.2 微状态怎么计算

**方法流程：** 将 BOLD 信号转换为 78 个脑区的时间序列，计算 GFP 峰值，使用五折折外训练生成四张空间模板，逐帧解码并统一状态编号，最后提取时间动力学指标。

M1–M4 是四种 78 维**空间模式**；每次扫描对每帧分配一个状态标签，标签随时间的变化才是微状态序列。空间模板整体反号不影响极性不敏感的匹配结果。

#### 第一步　提取 78 个 ROI 的 BOLD 时间序列

对预处理后的 BOLD 影像按 AAL78 图谱提取各 ROI 的体素均值，之后沿用冻结流程中的 0.01–0.08 Hz 信号口径、去趋势和标准化。

$$
x_{t,r}=\frac{1}{|V_r|}\sum_{v\in V_r}b_{t,v},
\qquad X=(x_{t,r})\in\mathbb{R}^{T\times78}
$$

**符号：** $t$ 是帧号，$r\in\{1,\ldots,78\}$ 是脑区编号，$V_r$ 是该脑区的体素集合，$b_{t,v}$ 为体素信号，$x_{t,r}$ 为 ROI 均值，$T$ 为扫描时间点数。TR 为 2.1 秒。此式表示 ROI 提取，不意味着重新滤波已滤波的体素图像。

#### 第二步　计算 GFP 并选择峰值帧

对每个 ROI 在有效连续段内去趋势、在扫描内按时间标准化为 $y_{t,r}$，计算一帧的空间标准差，仅选取严格高于前后相邻有效帧的局部峰用于训练。

$$
\begin{aligned}
\bar y_t&=\frac{1}{78}\sum_{r=1}^{78}y_{t,r},\\
g_t&=\sqrt{\frac{1}{78}\sum_{r=1}^{78}(y_{t,r}-\bar y_t)^2},\\
t\in\mathcal T_{\mathrm{peak}}
&\iff g_t>g_{t-1}\ \text{且}\ g_t>g_{t+1}.
\end{aligned}
$$

**符号：** $\bar y_t$ 是该帧的 ROI 空间均值，$g_t$ 为全局场功率（GFP），$\mathcal T_{\mathrm{peak}}$ 为峰值时间点集合。前后两帧必须属于同一连续有效段。

#### 第三步　从峰值帧训练四张空间模板

对每个峰值脑图进行空间去均值与 L2 归一化，以空间相关系数平方和 GFP 峰权重衡量模板拟合，并将同一患者的 ON/OFF 放在同一留出折。

$$
\begin{aligned}
\widetilde{\boldsymbol y}_t
&=\frac{\boldsymbol y_t-\bar y_t\boldsymbol 1}
{\|\boldsymbol y_t-\bar y_t\boldsymbol 1\|_2},\\
c_{m,k}&=\operatorname{corr}
(\widetilde{\boldsymbol y}_m,\boldsymbol M_k),\\
Q&=\frac{\displaystyle\sum_{m=1}^{M}a_m\max_{1\le k\le4}c_{m,k}^{\,2}}
{\displaystyle\sum_{m=1}^{M}a_m}.
\end{aligned}
$$

**符号：** $\boldsymbol M_k\in\mathbb R^{78}$ 为第 $k$ 张空间模板，$m$ 为峰值帧编号，$M$ 为训练峰值总数，$c_{m,k}$ 为 Pearson 空间相关，$a_m$ 为训练权重。每位受试者的总训练权重为 1，同一患者的 ON/OFF 各占 0.5，再分配给峰值帧。$Q$ 是加权拟合分数，相关平方使模板整体正负号不改变得分。

#### 第四步　使用动态规划逐帧解码

对留出扫描的每个连续有效块，联合最小化逐帧模板拟合误差与状态切换惩罚，得到该块的最优标签序列。

$$
\begin{aligned}
\boldsymbol z_B^{\,*}
&=\underset{\boldsymbol z_B\in\{1,2,3,4\}^{|B|}}{\arg\min}L_B(\boldsymbol z_B),\\
L_B(\boldsymbol z_B)
&=\sum_{t\in B}w_t(1-c_{t,z_t}^{\,2})
+\lambda\!\!\sum_{\substack{t\in B\\t-1\in B}}
\mathbf1(z_t\ne z_{t-1}),\\
w_t&=\frac{g_t^2}
{\displaystyle\frac{1}{F}\sum_{u\in\mathcal T_{\mathrm{valid}}}g_u^2},
\qquad\lambda=0.04.
\end{aligned}
$$

**符号：** $B$ 是连续有效时间块，$z_t\in\{1,2,3,4\}$ 是候选状态标签，$c_{t,z_t}$ 为该帧与所选模板的空间相关，$w_t$ 为本扫描 GFP 平方归一化权重，$F$ 是有效帧数。指示函数 $\mathbf1(\cdot)$ 在相邻标签不同时为 1；不同有效块之间不累计切换次数。

#### 第五步　五折模板统一 M1–M4 编号

将各折的四张模板与第 0 折的参考模板做一一匹配，以绝对空间相关总和最大的映射统一状态编号。

$$
\begin{aligned}
h_{k,j}&=\operatorname{corr}
(\boldsymbol M_k^{(\mathrm{fold})},\boldsymbol M_j^{(0)}),\\
\pi^*&=\underset{\pi\in\mathfrak S_4}{\arg\max}
\sum_{k=1}^{4}|h_{k,\pi(k)}|,\\
s_t&=\pi^*(z_t).
\end{aligned}
$$

**符号：** $\mathfrak S_4$ 为四个状态的一一排列集合，$\pi^*(k)$ 为本折状态 $k$ 对应的参考编号，$s_t$ 为统一后的状态标签。本研究复用已冻结的匹配及质量门槛，不重新训练或重新匹配。

#### 第六步　从标签序列提取时间动力学

把每个状态的相邻有效帧合并为连续段，缺帧和状态改变均构成分段边界，据此计算平均持续时间、占用率、出现率与转移概率。

$$
\begin{aligned}
D_k&=\frac{F_k\,\mathrm{TR}}{R_k}
&&\text{(平均持续时间，秒)},\\
C_k&=\frac{F_k}{F}
&&\text{(占用率)},\\
O_k&=\frac{R_k}{F\,\mathrm{TR}}
&&\text{(出现率，段/秒)},\\
C_k&=D_k\,O_k
&&\text{(同一窗口下的恒等式)},\\
P_{ij}&=\frac{N_{ij}}{\sum_{j'=1}^{4}N_{ij'}}
&&\text{(包含自循环的转移概率)}.
\end{aligned}
$$

**符号：** $F_k$ 为状态 $k$ 的有效帧数，$R_k$ 为其连续段数，$F=\sum_k F_k$ 为全部有效帧数，$N_{ij}$ 是同一连续有效块内从状态 $i$ 到状态 $j$ 的相邻标签对数。无可计算分母时对应指标记为未定义。若出现率显示为“段/分钟”，需使用 $60O_k$。

### 1.3 计算口径与表格读法

**差值怎么看。** 同一患者的影像差值按 ON 减 OFF 计算，负数表示 ON 时该指标较小；运动改善按 OFF 减 ON 计算，正数表示评分下降。原始 $P$ 为单项检验结果，$q$ 为同一预设检验家族中的 BH-FDR 校正值。BH4、BH20、BH36、BH80 的检验家族不同，不应混用。

$
q_{(i)}=\min\left\{1,\ \min_{j\ge i}\frac{m}{j}p_{(j)}\right\},
\qquad p_{(1)}\le\cdots\le p_{(m)}.
$

**符号：** $m$ 为预先规定的检验总数，$i$ 为升序排列位置。报告 $q<0.05$ 时，表示该项通过对应家族的 BH-FDR 校正。

**复核 A3 时用到的细节。** 每次扫描保留原有的 210 帧时间轴，仅分析有效帧。 [输入与滤波核查](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/2d66fb12b5883aa3a81f30c5cf9bd749d6ffaaad/V3_BOLD_Microstate_Method_Optimization/reports/input_and_filter_audit.md) · [冻结 A3 方法](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/2d66fb12b5883aa3a81f30c5cf9bd749d6ffaaad/V4_Microstate_Statistical_Significance/reports/Statistical_Methods.md) · [标签核验](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/58bb1ad27964150cfa5765018967f4604804222f/BOLD_Microstate_Behavior_ON_OFF/round4/transition/results/Transition_Run_Manifest.json)

- F1 和 N0 用于处理信号。每个连续有效段先去线性趋势和均值，各脑区再在扫描内做时间标准化。比较脑图形状时，每帧减去 78 区的平均值，再缩放到单位长度。
- G1 用于学习模板。每位受试者的总训练权重为 1，患者的 ON 和 OFF 各占 0.5，每次扫描再把自身权重均分给峰值帧。
- S1 用动态规划逐段求出第四步的最小代价序列，缺帧两侧分别标记。

---

## 二、结论一｜帕金森患者 OFF 状态下 M4 持续时间显著延长

### 方法与公式

先算每个人每种状态的平均持续时间，再比较 25 名 OFF 患者与 15 名健康对照。表中报告组均值之差，分布符合预定条件时用 Welch t 检验，其余情况用 Mann–Whitney U 检验。

$$
\Delta\bar D_k^{\,\mathrm{OFF-HC}}
=\bar D_{k,\mathrm{OFF}}-\bar D_{k,\mathrm{HC}}
$$

**符号**　# STN-DBS 帕金森病 BOLD 微状态动力学研究阶段性报告

本研究用静息态 fMRI 比较同一批帕金森病患者在脑深部刺激开启（ON）和关闭（OFF）时的脑活动。**ON 时，M2 和 M4 每次连续出现的时间平均缩短了 2.23 秒和 3.07 秒。** 患者的运动总分也平均下降了 20.68 分，但微状态变化幅度与个人运动改善幅度的关联均未通过预设的多重比较校正。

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

HC 指健康对照。本队列有 15 名 HC 提供影像参照，WEiDA 原论文报告了 16 名。项目中的 HC 评分零值是描述性约定，原始运动评估记录待核实。脑—行为关联使用患者的 ON/OFF 配对历史评分。 [临床访视审计](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/58bb1ad27964150cfa5765018967f4604804222f/BOLD_Microstate_Behavior_ON_OFF/round4/audit/Clinical_Timing_Audit_Report.md) · [WEiDA 原论文](https://doi.org/10.1038/s41531-026-01354-3)

### 1.2 微状态怎么计算

**方法流程：** 将 BOLD 信号转换为 78 个脑区的时间序列，计算 GFP 峰值，使用五折折外训练生成四张空间模板，逐帧解码并统一状态编号，最后提取时间动力学指标。

M1–M4 是四种 78 维**空间模式**；每次扫描对每帧分配一个状态标签，标签随时间的变化才是微状态序列。空间模板整体反号不影响极性不敏感的匹配结果。

#### 第一步　提取 78 个 ROI 的 BOLD 时间序列

对预处理后的 BOLD 影像按 AAL78 图谱提取各 ROI 的体素均值，之后沿用冻结流程中的 0.01–0.08 Hz 信号口径、去趋势和标准化。

$$
x_{t,r}=\frac{1}{|V_r|}\sum_{v\in V_r}b_{t,v},
\qquad X=(x_{t,r})\in\mathbb{R}^{T\times78}
$$

**符号：** $t$ 是帧号，$r\in\{1,\ldots,78\}$ 是脑区编号，$V_r$ 是该脑区的体素集合，$b_{t,v}$ 为体素信号，$x_{t,r}$ 为 ROI 均值，$T$ 为扫描时间点数。TR 为 2.1 秒。此式表示 ROI 提取，不意味着重新滤波已滤波的体素图像。

#### 第二步　计算 GFP 并选择峰值帧

对每个 ROI 在有效连续段内去趋势、在扫描内按时间标准化为 $y_{t,r}$，计算一帧的空间标准差，仅选取严格高于前后相邻有效帧的局部峰用于训练。

$$
\begin{aligned}
\bar y_t&=\frac{1}{78}\sum_{r=1}^{78}y_{t,r},\\
g_t&=\sqrt{\frac{1}{78}\sum_{r=1}^{78}(y_{t,r}-\bar y_t)^2},\\
t\in\mathcal T_{\mathrm{peak}}
&\iff g_t>g_{t-1}\ \text{且}\ g_t>g_{t+1}.
\end{aligned}
$$

**符号：** $\bar y_t$ 是该帧的 ROI 空间均值，$g_t$ 为全局场功率（GFP），$\mathcal T_{\mathrm{peak}}$ 为峰值时间点集合。前后两帧必须属于同一连续有效段。

#### 第三步　从峰值帧训练四张空间模板

对每个峰值脑图进行空间去均值与 L2 归一化，以空间相关系数平方和 GFP 峰权重衡量模板拟合，并将同一患者的 ON/OFF 放在同一留出折。

$$
\begin{aligned}
\widetilde{\boldsymbol y}_t
&=\frac{\boldsymbol y_t-\bar y_t\boldsymbol 1}
{\|\boldsymbol y_t-\bar y_t\boldsymbol 1\|_2},\\
c_{m,k}&=\operatorname{corr}
(\widetilde{\boldsymbol y}_m,\boldsymbol M_k),\\
Q&=\frac{\displaystyle\sum_{m=1}^{M}a_m\max_{1\le k\le4}c_{m,k}^{\,2}}
{\displaystyle\sum_{m=1}^{M}a_m}.
\end{aligned}
$$

**符号：** $\boldsymbol M_k\in\mathbb R^{78}$ 为第 $k$ 张空间模板，$m$ 为峰值帧编号，$M$ 为训练峰值总数，$c_{m,k}$ 为 Pearson 空间相关，$a_m$ 为训练权重。每位受试者的总训练权重为 1，同一患者的 ON/OFF 各占 0.5，再分配给峰值帧。$Q$ 是加权拟合分数，相关平方使模板整体正负号不改变得分。

#### 第四步　使用动态规划逐帧解码

对留出扫描的每个连续有效块，联合最小化逐帧模板拟合误差与状态切换惩罚，得到该块的最优标签序列。

$$
\begin{aligned}
\boldsymbol z_B^{\,*}
&=\underset{\boldsymbol z_B\in\{1,2,3,4\}^{|B|}}{\arg\min}L_B(\boldsymbol z_B),\\
L_B(\boldsymbol z_B)
&=\sum_{t\in B}w_t(1-c_{t,z_t}^{\,2})
+\lambda\!\!\sum_{\substack{t\in B\\t-1\in B}}
\mathbf1(z_t\ne z_{t-1}),\\
w_t&=\frac{g_t^2}
{\displaystyle\frac{1}{F}\sum_{u\in\mathcal T_{\mathrm{valid}}}g_u^2},
\qquad\lambda=0.04.
\end{aligned}
$$

**符号：** $B$ 是连续有效时间块，$z_t\in\{1,2,3,4\}$ 是候选状态标签，$c_{t,z_t}$ 为该帧与所选模板的空间相关，$w_t$ 为本扫描 GFP 平方归一化权重，$F$ 是有效帧数。指示函数 $\mathbf1(\cdot)$ 在相邻标签不同时为 1；不同有效块之间不累计切换次数。

#### 第五步　五折模板统一 M1–M4 编号

将各折的四张模板与第 0 折的参考模板做一一匹配，以绝对空间相关总和最大的映射统一状态编号。

$$
\begin{aligned}
h_{k,j}&=\operatorname{corr}
(\boldsymbol M_k^{(\mathrm{fold})},\boldsymbol M_j^{(0)}),\\
\pi^*&=\underset{\pi\in\mathfrak S_4}{\arg\max}
\sum_{k=1}^{4}|h_{k,\pi(k)}|,\\
s_t&=\pi^*(z_t).
\end{aligned}
$$

**符号：** $\mathfrak S_4$ 为四个状态的一一排列集合，$\pi^*(k)$ 为本折状态 $k$ 对应的参考编号，$s_t$ 为统一后的状态标签。本研究复用已冻结的匹配及质量门槛，不重新训练或重新匹配。

#### 第六步　从标签序列提取时间动力学

把每个状态的相邻有效帧合并为连续段，缺帧和状态改变均构成分段边界，据此计算平均持续时间、占用率、出现率与转移概率。

$$
\begin{aligned}
D_k&=\frac{F_k\,\mathrm{TR}}{R_k}
&&\text{(平均持续时间，秒)},\\
C_k&=\frac{F_k}{F}
&&\text{(占用率)},\\
O_k&=\frac{R_k}{F\,\mathrm{TR}}
&&\text{(出现率，段/秒)},\\
C_k&=D_k\,O_k
&&\text{(同一窗口下的恒等式)},\\
P_{ij}&=\frac{N_{ij}}{\sum_{j'=1}^{4}N_{ij'}}
&&\text{(包含自循环的转移概率)}.
\end{aligned}
$$

**符号：** $F_k$ 为状态 $k$ 的有效帧数，$R_k$ 为其连续段数，$F=\sum_k F_k$ 为全部有效帧数，$N_{ij}$ 是同一连续有效块内从状态 $i$ 到状态 $j$ 的相邻标签对数。无可计算分母时对应指标记为未定义。若出现率显示为“段/分钟”，需使用 $60O_k$。

### 1.3 计算口径与表格读法

**差值怎么看。** 同一患者的影像差值按 ON 减 OFF 计算，负数表示 ON 时该指标较小；运动改善按 OFF 减 ON 计算，正数表示评分下降。原始 $P$ 为单项检验结果，$q$ 为同一预设检验家族中的 BH-FDR 校正值。BH4、BH20、BH36、BH80 的检验家族不同，不应混用。

$
q_{(i)}=\min\left\{1,\ \min_{j\ge i}\frac{m}{j}p_{(j)}\right\},
\qquad p_{(1)}\le\cdots\le p_{(m)}.
$

**符号：** $m$ 为预先规定的检验总数，$i$ 为升序排列位置。报告 $q<0.05$ 时，表示该项通过对应家族的 BH-FDR 校正。

**复核 A3 时用到的细节。** 每次扫描保留原有的 210 帧时间轴，仅分析有效帧。 [输入与滤波核查](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/2d66fb12b5883aa3a81f30c5cf9bd749d6ffaaad/V3_BOLD_Microstate_Method_Optimization/reports/input_and_filter_audit.md) · [冻结 A3 方法](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/2d66fb12b5883aa3a81f30c5cf9bd749d6ffaaad/V4_Microstate_Statistical_Significance/reports/Statistical_Methods.md) · [标签核验](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/58bb1ad27964150cfa5765018967f4604804222f/BOLD_Microstate_Behavior_ON_OFF/round4/transition/results/Transition_Run_Manifest.json)

- F1 和 N0 用于处理信号。每个连续有效段先去线性趋势和均值，各脑区再在扫描内做时间标准化。比较脑图形状时，每帧减去 78 区的平均值，再缩放到单位长度。
- G1 用于学习模板。每位受试者的总训练权重为 1，患者的 ON 和 OFF 各占 0.5，每次扫描再把自身权重均分给峰值帧。
- S1 用动态规划逐段求出第四步的最小代价序列，缺帧两侧分别标记。

---

## 二、结论一｜帕金森患者 OFF 状态下 M4 持续时间显著延长

### 方法与公式

先算每个人每种状态的平均持续时间，再比较 25 名 OFF 患者与 15 名健康对照。表中报告组均值之差，分布符合预定条件时用 Welch t 检验，其余情况用 Mann–Whitney U 检验。

$$
\Delta\bar D_k^{\,\mathrm{OFF-HC}}
=\bar D_{k,\mathrm{OFF}}-\bar D_{k,\mathrm{HC}}
$$

k`$ 是状态编号，两项 # STN-DBS 帕金森病 BOLD 微状态动力学研究阶段性报告

本研究用静息态 fMRI 比较同一批帕金森病患者在脑深部刺激开启（ON）和关闭（OFF）时的脑活动。**ON 时，M2 和 M4 每次连续出现的时间平均缩短了 2.23 秒和 3.07 秒。** 患者的运动总分也平均下降了 20.68 分，但微状态变化幅度与个人运动改善幅度的关联均未通过预设的多重比较校正。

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

HC 指健康对照。本队列有 15 名 HC 提供影像参照，WEiDA 原论文报告了 16 名。项目中的 HC 评分零值是描述性约定，原始运动评估记录待核实。脑—行为关联使用患者的 ON/OFF 配对历史评分。 [临床访视审计](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/58bb1ad27964150cfa5765018967f4604804222f/BOLD_Microstate_Behavior_ON_OFF/round4/audit/Clinical_Timing_Audit_Report.md) · [WEiDA 原论文](https://doi.org/10.1038/s41531-026-01354-3)

### 1.2 微状态怎么计算

**方法流程：** 将 BOLD 信号转换为 78 个脑区的时间序列，计算 GFP 峰值，使用五折折外训练生成四张空间模板，逐帧解码并统一状态编号，最后提取时间动力学指标。

M1–M4 是四种 78 维**空间模式**；每次扫描对每帧分配一个状态标签，标签随时间的变化才是微状态序列。空间模板整体反号不影响极性不敏感的匹配结果。

#### 第一步　提取 78 个 ROI 的 BOLD 时间序列

对预处理后的 BOLD 影像按 AAL78 图谱提取各 ROI 的体素均值，之后沿用冻结流程中的 0.01–0.08 Hz 信号口径、去趋势和标准化。

$$
x_{t,r}=\frac{1}{|V_r|}\sum_{v\in V_r}b_{t,v},
\qquad X=(x_{t,r})\in\mathbb{R}^{T\times78}
$$

**符号：** $t$ 是帧号，$r\in\{1,\ldots,78\}$ 是脑区编号，$V_r$ 是该脑区的体素集合，$b_{t,v}$ 为体素信号，$x_{t,r}$ 为 ROI 均值，$T$ 为扫描时间点数。TR 为 2.1 秒。此式表示 ROI 提取，不意味着重新滤波已滤波的体素图像。

#### 第二步　计算 GFP 并选择峰值帧

对每个 ROI 在有效连续段内去趋势、在扫描内按时间标准化为 $y_{t,r}$，计算一帧的空间标准差，仅选取严格高于前后相邻有效帧的局部峰用于训练。

$$
\begin{aligned}
\bar y_t&=\frac{1}{78}\sum_{r=1}^{78}y_{t,r},\\
g_t&=\sqrt{\frac{1}{78}\sum_{r=1}^{78}(y_{t,r}-\bar y_t)^2},\\
t\in\mathcal T_{\mathrm{peak}}
&\iff g_t>g_{t-1}\ \text{且}\ g_t>g_{t+1}.
\end{aligned}
$$

**符号：** $\bar y_t$ 是该帧的 ROI 空间均值，$g_t$ 为全局场功率（GFP），$\mathcal T_{\mathrm{peak}}$ 为峰值时间点集合。前后两帧必须属于同一连续有效段。

#### 第三步　从峰值帧训练四张空间模板

对每个峰值脑图进行空间去均值与 L2 归一化，以空间相关系数平方和 GFP 峰权重衡量模板拟合，并将同一患者的 ON/OFF 放在同一留出折。

$$
\begin{aligned}
\widetilde{\boldsymbol y}_t
&=\frac{\boldsymbol y_t-\bar y_t\boldsymbol 1}
{\|\boldsymbol y_t-\bar y_t\boldsymbol 1\|_2},\\
c_{m,k}&=\operatorname{corr}
(\widetilde{\boldsymbol y}_m,\boldsymbol M_k),\\
Q&=\frac{\displaystyle\sum_{m=1}^{M}a_m\max_{1\le k\le4}c_{m,k}^{\,2}}
{\displaystyle\sum_{m=1}^{M}a_m}.
\end{aligned}
$$

**符号：** $\boldsymbol M_k\in\mathbb R^{78}$ 为第 $k$ 张空间模板，$m$ 为峰值帧编号，$M$ 为训练峰值总数，$c_{m,k}$ 为 Pearson 空间相关，$a_m$ 为训练权重。每位受试者的总训练权重为 1，同一患者的 ON/OFF 各占 0.5，再分配给峰值帧。$Q$ 是加权拟合分数，相关平方使模板整体正负号不改变得分。

#### 第四步　使用动态规划逐帧解码

对留出扫描的每个连续有效块，联合最小化逐帧模板拟合误差与状态切换惩罚，得到该块的最优标签序列。

$$
\begin{aligned}
\boldsymbol z_B^{\,*}
&=\underset{\boldsymbol z_B\in\{1,2,3,4\}^{|B|}}{\arg\min}L_B(\boldsymbol z_B),\\
L_B(\boldsymbol z_B)
&=\sum_{t\in B}w_t(1-c_{t,z_t}^{\,2})
+\lambda\!\!\sum_{\substack{t\in B\\t-1\in B}}
\mathbf1(z_t\ne z_{t-1}),\\
w_t&=\frac{g_t^2}
{\displaystyle\frac{1}{F}\sum_{u\in\mathcal T_{\mathrm{valid}}}g_u^2},
\qquad\lambda=0.04.
\end{aligned}
$$

**符号：** $B$ 是连续有效时间块，$z_t\in\{1,2,3,4\}$ 是候选状态标签，$c_{t,z_t}$ 为该帧与所选模板的空间相关，$w_t$ 为本扫描 GFP 平方归一化权重，$F$ 是有效帧数。指示函数 $\mathbf1(\cdot)$ 在相邻标签不同时为 1；不同有效块之间不累计切换次数。

#### 第五步　五折模板统一 M1–M4 编号

将各折的四张模板与第 0 折的参考模板做一一匹配，以绝对空间相关总和最大的映射统一状态编号。

$$
\begin{aligned}
h_{k,j}&=\operatorname{corr}
(\boldsymbol M_k^{(\mathrm{fold})},\boldsymbol M_j^{(0)}),\\
\pi^*&=\underset{\pi\in\mathfrak S_4}{\arg\max}
\sum_{k=1}^{4}|h_{k,\pi(k)}|,\\
s_t&=\pi^*(z_t).
\end{aligned}
$$

**符号：** $\mathfrak S_4$ 为四个状态的一一排列集合，$\pi^*(k)$ 为本折状态 $k$ 对应的参考编号，$s_t$ 为统一后的状态标签。本研究复用已冻结的匹配及质量门槛，不重新训练或重新匹配。

#### 第六步　从标签序列提取时间动力学

把每个状态的相邻有效帧合并为连续段，缺帧和状态改变均构成分段边界，据此计算平均持续时间、占用率、出现率与转移概率。

$$
\begin{aligned}
D_k&=\frac{F_k\,\mathrm{TR}}{R_k}
&&\text{(平均持续时间，秒)},\\
C_k&=\frac{F_k}{F}
&&\text{(占用率)},\\
O_k&=\frac{R_k}{F\,\mathrm{TR}}
&&\text{(出现率，段/秒)},\\
C_k&=D_k\,O_k
&&\text{(同一窗口下的恒等式)},\\
P_{ij}&=\frac{N_{ij}}{\sum_{j'=1}^{4}N_{ij'}}
&&\text{(包含自循环的转移概率)}.
\end{aligned}
$$

**符号：** $F_k$ 为状态 $k$ 的有效帧数，$R_k$ 为其连续段数，$F=\sum_k F_k$ 为全部有效帧数，$N_{ij}$ 是同一连续有效块内从状态 $i$ 到状态 $j$ 的相邻标签对数。无可计算分母时对应指标记为未定义。若出现率显示为“段/分钟”，需使用 $60O_k$。

### 1.3 计算口径与表格读法

**差值怎么看。** 同一患者的影像差值按 ON 减 OFF 计算，负数表示 ON 时该指标较小；运动改善按 OFF 减 ON 计算，正数表示评分下降。原始 $P$ 为单项检验结果，$q$ 为同一预设检验家族中的 BH-FDR 校正值。BH4、BH20、BH36、BH80 的检验家族不同，不应混用。

$
q_{(i)}=\min\left\{1,\ \min_{j\ge i}\frac{m}{j}p_{(j)}\right\},
\qquad p_{(1)}\le\cdots\le p_{(m)}.
$

**符号：** $m$ 为预先规定的检验总数，$i$ 为升序排列位置。报告 $q<0.05$ 时，表示该项通过对应家族的 BH-FDR 校正。

**复核 A3 时用到的细节。** 每次扫描保留原有的 210 帧时间轴，仅分析有效帧。 [输入与滤波核查](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/2d66fb12b5883aa3a81f30c5cf9bd749d6ffaaad/V3_BOLD_Microstate_Method_Optimization/reports/input_and_filter_audit.md) · [冻结 A3 方法](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/2d66fb12b5883aa3a81f30c5cf9bd749d6ffaaad/V4_Microstate_Statistical_Significance/reports/Statistical_Methods.md) · [标签核验](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/58bb1ad27964150cfa5765018967f4604804222f/BOLD_Microstate_Behavior_ON_OFF/round4/transition/results/Transition_Run_Manifest.json)

- F1 和 N0 用于处理信号。每个连续有效段先去线性趋势和均值，各脑区再在扫描内做时间标准化。比较脑图形状时，每帧减去 78 区的平均值，再缩放到单位长度。
- G1 用于学习模板。每位受试者的总训练权重为 1，患者的 ON 和 OFF 各占 0.5，每次扫描再把自身权重均分给峰值帧。
- S1 用动态规划逐段求出第四步的最小代价序列，缺帧两侧分别标记。

---

## 二、结论一｜帕金森患者 OFF 状态下 M4 持续时间显著延长

### 方法与公式

先算每个人每种状态的平均持续时间，再比较 25 名 OFF 患者与 15 名健康对照。表中报告组均值之差，分布符合预定条件时用 Welch t 检验，其余情况用 Mann–Whitney U 检验。

$$
\Delta\bar D_k^{\,\mathrm{OFF-HC}}
=\bar D_{k,\mathrm{OFF}}-\bar D_{k,\mathrm{HC}}
$$

\bar D`$ 分别是 OFF 患者与 HC 的组内平均持续时间；差值单位为秒，正值表示 OFF 组持续时间更长。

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

### 解释

M4 在患者 OFF 条件下表现出更长的连续驻留，说明该空间状态的时间组织与健康对照不同。

这属于疾病相关的微状态时间特征，不代表 M4 必然是帕金森病特异性状态，也不能直接将其解释为运动抑制或某个功能网络的异常激活。

**与 WEiDA 的对应**

两种分析均发现了 OFF 患者与 HC 之间的脑状态动态异常，但 WEiDA 主要报告特定状态占比的异常，本研究的主要阳性指标是 M4 持续时间。

---

## 三、结论二｜ON 条件下 M2、M4 持续时间显著缩短

### 方法与公式

分别计算每名患者四种状态的 ON/OFF 持续时间差，再根据各态配对差值的分布使用双侧配对 t 检验或 Wilcoxon 符号秩检验，对四态一起做 BH 校正。

$$
\begin{aligned}
\Delta D_{p,k}&=D_{p,k}^{\mathrm{ON}}-D_{p,k}^{\mathrm{OFF}},\\
\overline{\Delta D}_k&=\frac{1}{n}\sum_{p=1}^{n}\Delta D_{p,k},
\qquad n=25.
\end{aligned}
$$

**符号**　$`p`$ 表示患者，$`k`$ 表示状态，两项 $`D`$ 是同一患者在 ON 和 OFF 时该状态的平均持续时间。$`\Delta D_{pk}`$ 是配对变化，负值表示 ON 时缩短。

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

### 解释

ON 条件与 M2、M4 的连续驻留特征变化有关。它说明特定 BOLD 空间模式的连续停留时间发生改变，脑功能改善与灵活性需要相应的测量证据。

**与 WEiDA 的对应**

两种方法均观察到 ON/OFF 条件下的脑状态时间动力学变化。但 WEiDA 未报告持续时间的显著正常化，因此本研究的 M2、M4 结果属于互补发现，而不是对该项指标的直接复现。

---

## 四、结论三｜ON 条件下 M4 持续时间向 HC 参照靠近

### 方法与公式

15 名健康对照的 M4 平均持续时间为 7.67 秒。对每名患者，分别算 ON 和 OFF 的 M4 持续时间与此均值相差多少秒，两个距离都取绝对值。

$$
\begin{aligned}
d_p^{\mathrm{OFF}}&=\left|D_{p,4}^{\mathrm{OFF}}-\bar D_{4,\mathrm{HC}}\right|,\\
d_p^{\mathrm{ON}}&=\left|D_{p,4}^{\mathrm{ON}}-\bar D_{4,\mathrm{HC}}\right|,\\
\Delta d_p&=d_p^{\mathrm{OFF}}-d_p^{\mathrm{ON}}.
\end{aligned}
$$

**符号**　$`D_{p4}`$ 是患者 $`p`$ 的 M4 平均持续时间，上标表示刺激条件，$`\bar{D}_{4,\mathrm{HC}}`$ 是健康对照的 M4 均值。每对竖线取距离的绝对值，$`\Delta d_p`$ 为正表示 ON 时更接近健康参照。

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

### 解释

M4 的疾病相关持续时间差异在 ON 条件下有所减小。

该方向与 WEiDA 部分动态指标向健康参照靠近的现象相似。此处估计量是单个持续时间指标与 HC 均值的绝对距离，统计等效性尚未判定。 [Round 2 健康参照报告](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/58bb1ad27964150cfa5765018967f4604804222f/BOLD_Microstate_Behavior_ON_OFF/round2/reports/ON_OFF_Round2_Report.md)

---

## 五、结论四｜ON/OFF 条件下整体微状态转换组织显著改变

### 方法与公式

在同一连续有效时间段内，对每一帧都记录紧接着的下一帧去了哪个状态，段末无下一帧时停止计数。四种起点各有四种去向，形成一张 4 行 4 列的表。以 M4 到 M1 为例，下一帧仍是 M4 的情况也计入分母。

$$
P_{ij}=\frac{N_{ij}}{\sum_{k=1}^{4}N_{ik}}
$$

**符号**　$`i`$ 是当前状态，$`j`$ 是下一帧的状态，$`N_{ij}`$ 数同一有效段内这样的相邻帧对。分母让 $`k`$ 遍历四个可能去向，包含仍停在 $`i`$ 的次数。$`P_{ij}`$ 是从 $`i`$ 出发下一帧到 $`j`$ 的概率。

对每名患者计算 12 条非对角路径的 ON−OFF 概率差，对**整条 12 维向量**做配对符号翻转，并在每次置换后重新计算固定迹收缩的 Wald 统计量。

$
\begin{aligned}
\boldsymbol\delta_p
&=\left(P_{p,ij}^{\mathrm{ON}}-P_{p,ij}^{\mathrm{OFF}}\right)_{i\ne j}
\in\mathbb R^{12},\\
\bar{\boldsymbol\delta}
&=\frac{1}{n}\sum_{p=1}^{n}\boldsymbol\delta_p,\\
\widehat\Sigma_{\alpha}
&=(1-\alpha)\widehat\Sigma+
\alpha\frac{\operatorname{tr}(\widehat\Sigma)}{12}I_{12},
\qquad\alpha=0.10,\\
W_{\mathrm{obs}}
&=n\,\bar{\boldsymbol\delta}^{\,\mathsf T}
\widehat\Sigma_{\alpha}^{-1}\bar{\boldsymbol\delta},
\qquad n=25,\\
p_{\mathrm{perm}}
&=\frac{1+\sum_{b=1}^{B}\mathbf1(W_b\ge W_{\mathrm{obs}})}{B+1},
\qquad B=10\,000.
\end{aligned}
$

**符号：** $\widehat\Sigma$ 为配对差向量的样本协方差矩阵，$I_{12}$ 为单位矩阵，$W_b$ 是第 $b$ 次**整人同号翻转**后重新估计协方差得到的平方 Wald 统计量。使用其右尾置换分布检验整体双侧变化。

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

### 解释

置换检验支持联合向量在 ON/OFF 条件间发生变化。各路径的方向、幅度和校正证据见 Round 4 路径报告。

**与 WEiDA 的对应**

两项研究均观察到神经调控条件相关的脑状态转换重组。WEiDA 主要定位了特定路径，本研究则获得了多维整体转移组织变化的统计证据。

---

## 六、结论五｜M4 的维持、进入和退出表现出方向性重组

### 方法与公式

当前帧是 M4 时，可以问两个不同的问题。第一个是下一帧有多大概率仍是 M4，第二个是已经离开 M4 时有多大概率去了 M1。两者的分母不同。

$$
P_{44}=\frac{N_{44}}{N_{41}+N_{42}+N_{43}+N_{44}}
$$

**符号**　$`N_{4j}`$ 是当前帧为 M4、下一帧为状态 $`j`$ 的次数。$`P_{44}`$ 是下一帧仍为 M4 的概率，离开 M4 的概率为 $`1-P_{44}`$。

$$
P_{41}^{\mathrm{exit}}=\frac{N_{41}}{N_{41}+N_{42}+N_{43}}
$$

**符号**　上标 $\mathrm{exit}$ 表示已经离开 M4，$P_{41}^{\mathrm{exit}}$ 是这些离开事件中下一帧为 M1 的比例。

$
P_{i4}=\frac{N_{i4}}{\sum_{j=1}^{4}N_{ij}},
\quad i\in\{1,2,3\},
\qquad P_{\mathrm{leave},4}=1-P_{44}.
$

进入 M4 的三条路径各自以 M1、M2、M3 的全部有效来源邻对为分母；离开概率与 M4 自循环概率严格互补。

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

### 解释

M4 自循环下降与连续驻留缩短来自同一标签序列。自循环与总离开概率在数学上互补。退出后最常见的组均值去向从 OFF 的 M2 变为 ON 的 M1。完整行分母和退出条件分母各有一个 36 项路径家族，两家族均无 BH 或 Holm 通过项。进入和退出方向保留为候选线索。 [M4 动力学与配对效应](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/58bb1ad27964150cfa5765018967f4604804222f/BOLD_Microstate_Behavior_ON_OFF/round5/reports/Round5_M4_Mechanistic_Report.md)

---

## 七、结论六｜M4 占用率降低主要由连续驻留时间缩短构成

### 方法与公式

占用率是该状态帧数占全部有效帧的比例，出现率是该状态的连续段数除以总有效时间。把时间都换算成秒，就能区分某种状态是每次停留变短，还是出现次数变少。

$$
C_k=\frac{F_k}{F}=D_k O_k,
\qquad O_k=\frac{R_k}{F\,\mathrm{TR}}\quad(\text{段/秒})
$$

D_k`$ 的单位为秒/段，# STN-DBS 帕金森病 BOLD 微状态动力学研究阶段性报告

本研究用静息态 fMRI 比较同一批帕金森病患者在脑深部刺激开启（ON）和关闭（OFF）时的脑活动。**ON 时，M2 和 M4 每次连续出现的时间平均缩短了 2.23 秒和 3.07 秒。** 患者的运动总分也平均下降了 20.68 分，但微状态变化幅度与个人运动改善幅度的关联均未通过预设的多重比较校正。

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

HC 指健康对照。本队列有 15 名 HC 提供影像参照，WEiDA 原论文报告了 16 名。项目中的 HC 评分零值是描述性约定，原始运动评估记录待核实。脑—行为关联使用患者的 ON/OFF 配对历史评分。 [临床访视审计](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/58bb1ad27964150cfa5765018967f4604804222f/BOLD_Microstate_Behavior_ON_OFF/round4/audit/Clinical_Timing_Audit_Report.md) · [WEiDA 原论文](https://doi.org/10.1038/s41531-026-01354-3)

### 1.2 微状态怎么计算

**方法流程：** 将 BOLD 信号转换为 78 个脑区的时间序列，计算 GFP 峰值，使用五折折外训练生成四张空间模板，逐帧解码并统一状态编号，最后提取时间动力学指标。

M1–M4 是四种 78 维**空间模式**；每次扫描对每帧分配一个状态标签，标签随时间的变化才是微状态序列。空间模板整体反号不影响极性不敏感的匹配结果。

#### 第一步　提取 78 个 ROI 的 BOLD 时间序列

对预处理后的 BOLD 影像按 AAL78 图谱提取各 ROI 的体素均值，之后沿用冻结流程中的 0.01–0.08 Hz 信号口径、去趋势和标准化。

$$
x_{t,r}=\frac{1}{|V_r|}\sum_{v\in V_r}b_{t,v},
\qquad X=(x_{t,r})\in\mathbb{R}^{T\times78}
$$

**符号：** $t$ 是帧号，$r\in\{1,\ldots,78\}$ 是脑区编号，$V_r$ 是该脑区的体素集合，$b_{t,v}$ 为体素信号，$x_{t,r}$ 为 ROI 均值，$T$ 为扫描时间点数。TR 为 2.1 秒。此式表示 ROI 提取，不意味着重新滤波已滤波的体素图像。

#### 第二步　计算 GFP 并选择峰值帧

对每个 ROI 在有效连续段内去趋势、在扫描内按时间标准化为 $y_{t,r}$，计算一帧的空间标准差，仅选取严格高于前后相邻有效帧的局部峰用于训练。

$$
\begin{aligned}
\bar y_t&=\frac{1}{78}\sum_{r=1}^{78}y_{t,r},\\
g_t&=\sqrt{\frac{1}{78}\sum_{r=1}^{78}(y_{t,r}-\bar y_t)^2},\\
t\in\mathcal T_{\mathrm{peak}}
&\iff g_t>g_{t-1}\ \text{且}\ g_t>g_{t+1}.
\end{aligned}
$$

**符号：** $\bar y_t$ 是该帧的 ROI 空间均值，$g_t$ 为全局场功率（GFP），$\mathcal T_{\mathrm{peak}}$ 为峰值时间点集合。前后两帧必须属于同一连续有效段。

#### 第三步　从峰值帧训练四张空间模板

对每个峰值脑图进行空间去均值与 L2 归一化，以空间相关系数平方和 GFP 峰权重衡量模板拟合，并将同一患者的 ON/OFF 放在同一留出折。

$$
\begin{aligned}
\widetilde{\boldsymbol y}_t
&=\frac{\boldsymbol y_t-\bar y_t\boldsymbol 1}
{\|\boldsymbol y_t-\bar y_t\boldsymbol 1\|_2},\\
c_{m,k}&=\operatorname{corr}
(\widetilde{\boldsymbol y}_m,\boldsymbol M_k),\\
Q&=\frac{\displaystyle\sum_{m=1}^{M}a_m\max_{1\le k\le4}c_{m,k}^{\,2}}
{\displaystyle\sum_{m=1}^{M}a_m}.
\end{aligned}
$$

**符号：** $\boldsymbol M_k\in\mathbb R^{78}$ 为第 $k$ 张空间模板，$m$ 为峰值帧编号，$M$ 为训练峰值总数，$c_{m,k}$ 为 Pearson 空间相关，$a_m$ 为训练权重。每位受试者的总训练权重为 1，同一患者的 ON/OFF 各占 0.5，再分配给峰值帧。$Q$ 是加权拟合分数，相关平方使模板整体正负号不改变得分。

#### 第四步　使用动态规划逐帧解码

对留出扫描的每个连续有效块，联合最小化逐帧模板拟合误差与状态切换惩罚，得到该块的最优标签序列。

$$
\begin{aligned}
\boldsymbol z_B^{\,*}
&=\underset{\boldsymbol z_B\in\{1,2,3,4\}^{|B|}}{\arg\min}L_B(\boldsymbol z_B),\\
L_B(\boldsymbol z_B)
&=\sum_{t\in B}w_t(1-c_{t,z_t}^{\,2})
+\lambda\!\!\sum_{\substack{t\in B\\t-1\in B}}
\mathbf1(z_t\ne z_{t-1}),\\
w_t&=\frac{g_t^2}
{\displaystyle\frac{1}{F}\sum_{u\in\mathcal T_{\mathrm{valid}}}g_u^2},
\qquad\lambda=0.04.
\end{aligned}
$$

**符号：** $B$ 是连续有效时间块，$z_t\in\{1,2,3,4\}$ 是候选状态标签，$c_{t,z_t}$ 为该帧与所选模板的空间相关，$w_t$ 为本扫描 GFP 平方归一化权重，$F$ 是有效帧数。指示函数 $\mathbf1(\cdot)$ 在相邻标签不同时为 1；不同有效块之间不累计切换次数。

#### 第五步　五折模板统一 M1–M4 编号

将各折的四张模板与第 0 折的参考模板做一一匹配，以绝对空间相关总和最大的映射统一状态编号。

$$
\begin{aligned}
h_{k,j}&=\operatorname{corr}
(\boldsymbol M_k^{(\mathrm{fold})},\boldsymbol M_j^{(0)}),\\
\pi^*&=\underset{\pi\in\mathfrak S_4}{\arg\max}
\sum_{k=1}^{4}|h_{k,\pi(k)}|,\\
s_t&=\pi^*(z_t).
\end{aligned}
$$

**符号：** $\mathfrak S_4$ 为四个状态的一一排列集合，$\pi^*(k)$ 为本折状态 $k$ 对应的参考编号，$s_t$ 为统一后的状态标签。本研究复用已冻结的匹配及质量门槛，不重新训练或重新匹配。

#### 第六步　从标签序列提取时间动力学

把每个状态的相邻有效帧合并为连续段，缺帧和状态改变均构成分段边界，据此计算平均持续时间、占用率、出现率与转移概率。

$$
\begin{aligned}
D_k&=\frac{F_k\,\mathrm{TR}}{R_k}
&&\text{(平均持续时间，秒)},\\
C_k&=\frac{F_k}{F}
&&\text{(占用率)},\\
O_k&=\frac{R_k}{F\,\mathrm{TR}}
&&\text{(出现率，段/秒)},\\
C_k&=D_k\,O_k
&&\text{(同一窗口下的恒等式)},\\
P_{ij}&=\frac{N_{ij}}{\sum_{j'=1}^{4}N_{ij'}}
&&\text{(包含自循环的转移概率)}.
\end{aligned}
$$

**符号：** $F_k$ 为状态 $k$ 的有效帧数，$R_k$ 为其连续段数，$F=\sum_k F_k$ 为全部有效帧数，$N_{ij}$ 是同一连续有效块内从状态 $i$ 到状态 $j$ 的相邻标签对数。无可计算分母时对应指标记为未定义。若出现率显示为“段/分钟”，需使用 $60O_k$。

### 1.3 计算口径与表格读法

**差值怎么看。** 同一患者的影像差值按 ON 减 OFF 计算，负数表示 ON 时该指标较小；运动改善按 OFF 减 ON 计算，正数表示评分下降。原始 $P$ 为单项检验结果，$q$ 为同一预设检验家族中的 BH-FDR 校正值。BH4、BH20、BH36、BH80 的检验家族不同，不应混用。

$
q_{(i)}=\min\left\{1,\ \min_{j\ge i}\frac{m}{j}p_{(j)}\right\},
\qquad p_{(1)}\le\cdots\le p_{(m)}.
$

**符号：** $m$ 为预先规定的检验总数，$i$ 为升序排列位置。报告 $q<0.05$ 时，表示该项通过对应家族的 BH-FDR 校正。

**复核 A3 时用到的细节。** 每次扫描保留原有的 210 帧时间轴，仅分析有效帧。 [输入与滤波核查](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/2d66fb12b5883aa3a81f30c5cf9bd749d6ffaaad/V3_BOLD_Microstate_Method_Optimization/reports/input_and_filter_audit.md) · [冻结 A3 方法](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/2d66fb12b5883aa3a81f30c5cf9bd749d6ffaaad/V4_Microstate_Statistical_Significance/reports/Statistical_Methods.md) · [标签核验](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/58bb1ad27964150cfa5765018967f4604804222f/BOLD_Microstate_Behavior_ON_OFF/round4/transition/results/Transition_Run_Manifest.json)

- F1 和 N0 用于处理信号。每个连续有效段先去线性趋势和均值，各脑区再在扫描内做时间标准化。比较脑图形状时，每帧减去 78 区的平均值，再缩放到单位长度。
- G1 用于学习模板。每位受试者的总训练权重为 1，患者的 ON 和 OFF 各占 0.5，每次扫描再把自身权重均分给峰值帧。
- S1 用动态规划逐段求出第四步的最小代价序列，缺帧两侧分别标记。

---

## 二、结论一｜帕金森患者 OFF 状态下 M4 持续时间显著延长

### 方法与公式

先算每个人每种状态的平均持续时间，再比较 25 名 OFF 患者与 15 名健康对照。表中报告组均值之差，分布符合预定条件时用 Welch t 检验，其余情况用 Mann–Whitney U 检验。

$$
\Delta\bar D_k^{\,\mathrm{OFF-HC}}
=\bar D_{k,\mathrm{OFF}}-\bar D_{k,\mathrm{HC}}
$$

**符号**　# STN-DBS 帕金森病 BOLD 微状态动力学研究阶段性报告

本研究用静息态 fMRI 比较同一批帕金森病患者在脑深部刺激开启（ON）和关闭（OFF）时的脑活动。**ON 时，M2 和 M4 每次连续出现的时间平均缩短了 2.23 秒和 3.07 秒。** 患者的运动总分也平均下降了 20.68 分，但微状态变化幅度与个人运动改善幅度的关联均未通过预设的多重比较校正。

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

HC 指健康对照。本队列有 15 名 HC 提供影像参照，WEiDA 原论文报告了 16 名。项目中的 HC 评分零值是描述性约定，原始运动评估记录待核实。脑—行为关联使用患者的 ON/OFF 配对历史评分。 [临床访视审计](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/58bb1ad27964150cfa5765018967f4604804222f/BOLD_Microstate_Behavior_ON_OFF/round4/audit/Clinical_Timing_Audit_Report.md) · [WEiDA 原论文](https://doi.org/10.1038/s41531-026-01354-3)

### 1.2 微状态怎么计算

**方法流程：** 将 BOLD 信号转换为 78 个脑区的时间序列，计算 GFP 峰值，使用五折折外训练生成四张空间模板，逐帧解码并统一状态编号，最后提取时间动力学指标。

M1–M4 是四种 78 维**空间模式**；每次扫描对每帧分配一个状态标签，标签随时间的变化才是微状态序列。空间模板整体反号不影响极性不敏感的匹配结果。

#### 第一步　提取 78 个 ROI 的 BOLD 时间序列

对预处理后的 BOLD 影像按 AAL78 图谱提取各 ROI 的体素均值，之后沿用冻结流程中的 0.01–0.08 Hz 信号口径、去趋势和标准化。

$$
x_{t,r}=\frac{1}{|V_r|}\sum_{v\in V_r}b_{t,v},
\qquad X=(x_{t,r})\in\mathbb{R}^{T\times78}
$$

**符号：** $t$ 是帧号，$r\in\{1,\ldots,78\}$ 是脑区编号，$V_r$ 是该脑区的体素集合，$b_{t,v}$ 为体素信号，$x_{t,r}$ 为 ROI 均值，$T$ 为扫描时间点数。TR 为 2.1 秒。此式表示 ROI 提取，不意味着重新滤波已滤波的体素图像。

#### 第二步　计算 GFP 并选择峰值帧

对每个 ROI 在有效连续段内去趋势、在扫描内按时间标准化为 $y_{t,r}$，计算一帧的空间标准差，仅选取严格高于前后相邻有效帧的局部峰用于训练。

$$
\begin{aligned}
\bar y_t&=\frac{1}{78}\sum_{r=1}^{78}y_{t,r},\\
g_t&=\sqrt{\frac{1}{78}\sum_{r=1}^{78}(y_{t,r}-\bar y_t)^2},\\
t\in\mathcal T_{\mathrm{peak}}
&\iff g_t>g_{t-1}\ \text{且}\ g_t>g_{t+1}.
\end{aligned}
$$

**符号：** $\bar y_t$ 是该帧的 ROI 空间均值，$g_t$ 为全局场功率（GFP），$\mathcal T_{\mathrm{peak}}$ 为峰值时间点集合。前后两帧必须属于同一连续有效段。

#### 第三步　从峰值帧训练四张空间模板

对每个峰值脑图进行空间去均值与 L2 归一化，以空间相关系数平方和 GFP 峰权重衡量模板拟合，并将同一患者的 ON/OFF 放在同一留出折。

$$
\begin{aligned}
\widetilde{\boldsymbol y}_t
&=\frac{\boldsymbol y_t-\bar y_t\boldsymbol 1}
{\|\boldsymbol y_t-\bar y_t\boldsymbol 1\|_2},\\
c_{m,k}&=\operatorname{corr}
(\widetilde{\boldsymbol y}_m,\boldsymbol M_k),\\
Q&=\frac{\displaystyle\sum_{m=1}^{M}a_m\max_{1\le k\le4}c_{m,k}^{\,2}}
{\displaystyle\sum_{m=1}^{M}a_m}.
\end{aligned}
$$

**符号：** $\boldsymbol M_k\in\mathbb R^{78}$ 为第 $k$ 张空间模板，$m$ 为峰值帧编号，$M$ 为训练峰值总数，$c_{m,k}$ 为 Pearson 空间相关，$a_m$ 为训练权重。每位受试者的总训练权重为 1，同一患者的 ON/OFF 各占 0.5，再分配给峰值帧。$Q$ 是加权拟合分数，相关平方使模板整体正负号不改变得分。

#### 第四步　使用动态规划逐帧解码

对留出扫描的每个连续有效块，联合最小化逐帧模板拟合误差与状态切换惩罚，得到该块的最优标签序列。

$$
\begin{aligned}
\boldsymbol z_B^{\,*}
&=\underset{\boldsymbol z_B\in\{1,2,3,4\}^{|B|}}{\arg\min}L_B(\boldsymbol z_B),\\
L_B(\boldsymbol z_B)
&=\sum_{t\in B}w_t(1-c_{t,z_t}^{\,2})
+\lambda\!\!\sum_{\substack{t\in B\\t-1\in B}}
\mathbf1(z_t\ne z_{t-1}),\\
w_t&=\frac{g_t^2}
{\displaystyle\frac{1}{F}\sum_{u\in\mathcal T_{\mathrm{valid}}}g_u^2},
\qquad\lambda=0.04.
\end{aligned}
$$

**符号：** $B$ 是连续有效时间块，$z_t\in\{1,2,3,4\}$ 是候选状态标签，$c_{t,z_t}$ 为该帧与所选模板的空间相关，$w_t$ 为本扫描 GFP 平方归一化权重，$F$ 是有效帧数。指示函数 $\mathbf1(\cdot)$ 在相邻标签不同时为 1；不同有效块之间不累计切换次数。

#### 第五步　五折模板统一 M1–M4 编号

将各折的四张模板与第 0 折的参考模板做一一匹配，以绝对空间相关总和最大的映射统一状态编号。

$$
\begin{aligned}
h_{k,j}&=\operatorname{corr}
(\boldsymbol M_k^{(\mathrm{fold})},\boldsymbol M_j^{(0)}),\\
\pi^*&=\underset{\pi\in\mathfrak S_4}{\arg\max}
\sum_{k=1}^{4}|h_{k,\pi(k)}|,\\
s_t&=\pi^*(z_t).
\end{aligned}
$$

**符号：** $\mathfrak S_4$ 为四个状态的一一排列集合，$\pi^*(k)$ 为本折状态 $k$ 对应的参考编号，$s_t$ 为统一后的状态标签。本研究复用已冻结的匹配及质量门槛，不重新训练或重新匹配。

#### 第六步　从标签序列提取时间动力学

把每个状态的相邻有效帧合并为连续段，缺帧和状态改变均构成分段边界，据此计算平均持续时间、占用率、出现率与转移概率。

$$
\begin{aligned}
D_k&=\frac{F_k\,\mathrm{TR}}{R_k}
&&\text{(平均持续时间，秒)},\\
C_k&=\frac{F_k}{F}
&&\text{(占用率)},\\
O_k&=\frac{R_k}{F\,\mathrm{TR}}
&&\text{(出现率，段/秒)},\\
C_k&=D_k\,O_k
&&\text{(同一窗口下的恒等式)},\\
P_{ij}&=\frac{N_{ij}}{\sum_{j'=1}^{4}N_{ij'}}
&&\text{(包含自循环的转移概率)}.
\end{aligned}
$$

**符号：** $F_k$ 为状态 $k$ 的有效帧数，$R_k$ 为其连续段数，$F=\sum_k F_k$ 为全部有效帧数，$N_{ij}$ 是同一连续有效块内从状态 $i$ 到状态 $j$ 的相邻标签对数。无可计算分母时对应指标记为未定义。若出现率显示为“段/分钟”，需使用 $60O_k$。

### 1.3 计算口径与表格读法

**差值怎么看。** 同一患者的影像差值按 ON 减 OFF 计算，负数表示 ON 时该指标较小；运动改善按 OFF 减 ON 计算，正数表示评分下降。原始 $P$ 为单项检验结果，$q$ 为同一预设检验家族中的 BH-FDR 校正值。BH4、BH20、BH36、BH80 的检验家族不同，不应混用。

$
q_{(i)}=\min\left\{1,\ \min_{j\ge i}\frac{m}{j}p_{(j)}\right\},
\qquad p_{(1)}\le\cdots\le p_{(m)}.
$

**符号：** $m$ 为预先规定的检验总数，$i$ 为升序排列位置。报告 $q<0.05$ 时，表示该项通过对应家族的 BH-FDR 校正。

**复核 A3 时用到的细节。** 每次扫描保留原有的 210 帧时间轴，仅分析有效帧。 [输入与滤波核查](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/2d66fb12b5883aa3a81f30c5cf9bd749d6ffaaad/V3_BOLD_Microstate_Method_Optimization/reports/input_and_filter_audit.md) · [冻结 A3 方法](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/2d66fb12b5883aa3a81f30c5cf9bd749d6ffaaad/V4_Microstate_Statistical_Significance/reports/Statistical_Methods.md) · [标签核验](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/58bb1ad27964150cfa5765018967f4604804222f/BOLD_Microstate_Behavior_ON_OFF/round4/transition/results/Transition_Run_Manifest.json)

- F1 和 N0 用于处理信号。每个连续有效段先去线性趋势和均值，各脑区再在扫描内做时间标准化。比较脑图形状时，每帧减去 78 区的平均值，再缩放到单位长度。
- G1 用于学习模板。每位受试者的总训练权重为 1，患者的 ON 和 OFF 各占 0.5，每次扫描再把自身权重均分给峰值帧。
- S1 用动态规划逐段求出第四步的最小代价序列，缺帧两侧分别标记。

---

## 二、结论一｜帕金森患者 OFF 状态下 M4 持续时间显著延长

### 方法与公式

先算每个人每种状态的平均持续时间，再比较 25 名 OFF 患者与 15 名健康对照。表中报告组均值之差，分布符合预定条件时用 Welch t 检验，其余情况用 Mann–Whitney U 检验。

$$
\Delta\bar D_k^{\,\mathrm{OFF-HC}}
=\bar D_{k,\mathrm{OFF}}-\bar D_{k,\mathrm{HC}}
$$

k`$ 是状态编号，两项 # STN-DBS 帕金森病 BOLD 微状态动力学研究阶段性报告

本研究用静息态 fMRI 比较同一批帕金森病患者在脑深部刺激开启（ON）和关闭（OFF）时的脑活动。**ON 时，M2 和 M4 每次连续出现的时间平均缩短了 2.23 秒和 3.07 秒。** 患者的运动总分也平均下降了 20.68 分，但微状态变化幅度与个人运动改善幅度的关联均未通过预设的多重比较校正。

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

HC 指健康对照。本队列有 15 名 HC 提供影像参照，WEiDA 原论文报告了 16 名。项目中的 HC 评分零值是描述性约定，原始运动评估记录待核实。脑—行为关联使用患者的 ON/OFF 配对历史评分。 [临床访视审计](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/58bb1ad27964150cfa5765018967f4604804222f/BOLD_Microstate_Behavior_ON_OFF/round4/audit/Clinical_Timing_Audit_Report.md) · [WEiDA 原论文](https://doi.org/10.1038/s41531-026-01354-3)

### 1.2 微状态怎么计算

**方法流程：** 将 BOLD 信号转换为 78 个脑区的时间序列，计算 GFP 峰值，使用五折折外训练生成四张空间模板，逐帧解码并统一状态编号，最后提取时间动力学指标。

M1–M4 是四种 78 维**空间模式**；每次扫描对每帧分配一个状态标签，标签随时间的变化才是微状态序列。空间模板整体反号不影响极性不敏感的匹配结果。

#### 第一步　提取 78 个 ROI 的 BOLD 时间序列

对预处理后的 BOLD 影像按 AAL78 图谱提取各 ROI 的体素均值，之后沿用冻结流程中的 0.01–0.08 Hz 信号口径、去趋势和标准化。

$$
x_{t,r}=\frac{1}{|V_r|}\sum_{v\in V_r}b_{t,v},
\qquad X=(x_{t,r})\in\mathbb{R}^{T\times78}
$$

**符号：** $t$ 是帧号，$r\in\{1,\ldots,78\}$ 是脑区编号，$V_r$ 是该脑区的体素集合，$b_{t,v}$ 为体素信号，$x_{t,r}$ 为 ROI 均值，$T$ 为扫描时间点数。TR 为 2.1 秒。此式表示 ROI 提取，不意味着重新滤波已滤波的体素图像。

#### 第二步　计算 GFP 并选择峰值帧

对每个 ROI 在有效连续段内去趋势、在扫描内按时间标准化为 $y_{t,r}$，计算一帧的空间标准差，仅选取严格高于前后相邻有效帧的局部峰用于训练。

$$
\begin{aligned}
\bar y_t&=\frac{1}{78}\sum_{r=1}^{78}y_{t,r},\\
g_t&=\sqrt{\frac{1}{78}\sum_{r=1}^{78}(y_{t,r}-\bar y_t)^2},\\
t\in\mathcal T_{\mathrm{peak}}
&\iff g_t>g_{t-1}\ \text{且}\ g_t>g_{t+1}.
\end{aligned}
$$

**符号：** $\bar y_t$ 是该帧的 ROI 空间均值，$g_t$ 为全局场功率（GFP），$\mathcal T_{\mathrm{peak}}$ 为峰值时间点集合。前后两帧必须属于同一连续有效段。

#### 第三步　从峰值帧训练四张空间模板

对每个峰值脑图进行空间去均值与 L2 归一化，以空间相关系数平方和 GFP 峰权重衡量模板拟合，并将同一患者的 ON/OFF 放在同一留出折。

$$
\begin{aligned}
\widetilde{\boldsymbol y}_t
&=\frac{\boldsymbol y_t-\bar y_t\boldsymbol 1}
{\|\boldsymbol y_t-\bar y_t\boldsymbol 1\|_2},\\
c_{m,k}&=\operatorname{corr}
(\widetilde{\boldsymbol y}_m,\boldsymbol M_k),\\
Q&=\frac{\displaystyle\sum_{m=1}^{M}a_m\max_{1\le k\le4}c_{m,k}^{\,2}}
{\displaystyle\sum_{m=1}^{M}a_m}.
\end{aligned}
$$

**符号：** $\boldsymbol M_k\in\mathbb R^{78}$ 为第 $k$ 张空间模板，$m$ 为峰值帧编号，$M$ 为训练峰值总数，$c_{m,k}$ 为 Pearson 空间相关，$a_m$ 为训练权重。每位受试者的总训练权重为 1，同一患者的 ON/OFF 各占 0.5，再分配给峰值帧。$Q$ 是加权拟合分数，相关平方使模板整体正负号不改变得分。

#### 第四步　使用动态规划逐帧解码

对留出扫描的每个连续有效块，联合最小化逐帧模板拟合误差与状态切换惩罚，得到该块的最优标签序列。

$$
\begin{aligned}
\boldsymbol z_B^{\,*}
&=\underset{\boldsymbol z_B\in\{1,2,3,4\}^{|B|}}{\arg\min}L_B(\boldsymbol z_B),\\
L_B(\boldsymbol z_B)
&=\sum_{t\in B}w_t(1-c_{t,z_t}^{\,2})
+\lambda\!\!\sum_{\substack{t\in B\\t-1\in B}}
\mathbf1(z_t\ne z_{t-1}),\\
w_t&=\frac{g_t^2}
{\displaystyle\frac{1}{F}\sum_{u\in\mathcal T_{\mathrm{valid}}}g_u^2},
\qquad\lambda=0.04.
\end{aligned}
$$

**符号：** $B$ 是连续有效时间块，$z_t\in\{1,2,3,4\}$ 是候选状态标签，$c_{t,z_t}$ 为该帧与所选模板的空间相关，$w_t$ 为本扫描 GFP 平方归一化权重，$F$ 是有效帧数。指示函数 $\mathbf1(\cdot)$ 在相邻标签不同时为 1；不同有效块之间不累计切换次数。

#### 第五步　五折模板统一 M1–M4 编号

将各折的四张模板与第 0 折的参考模板做一一匹配，以绝对空间相关总和最大的映射统一状态编号。

$$
\begin{aligned}
h_{k,j}&=\operatorname{corr}
(\boldsymbol M_k^{(\mathrm{fold})},\boldsymbol M_j^{(0)}),\\
\pi^*&=\underset{\pi\in\mathfrak S_4}{\arg\max}
\sum_{k=1}^{4}|h_{k,\pi(k)}|,\\
s_t&=\pi^*(z_t).
\end{aligned}
$$

**符号：** $\mathfrak S_4$ 为四个状态的一一排列集合，$\pi^*(k)$ 为本折状态 $k$ 对应的参考编号，$s_t$ 为统一后的状态标签。本研究复用已冻结的匹配及质量门槛，不重新训练或重新匹配。

#### 第六步　从标签序列提取时间动力学

把每个状态的相邻有效帧合并为连续段，缺帧和状态改变均构成分段边界，据此计算平均持续时间、占用率、出现率与转移概率。

$$
\begin{aligned}
D_k&=\frac{F_k\,\mathrm{TR}}{R_k}
&&\text{(平均持续时间，秒)},\\
C_k&=\frac{F_k}{F}
&&\text{(占用率)},\\
O_k&=\frac{R_k}{F\,\mathrm{TR}}
&&\text{(出现率，段/秒)},\\
C_k&=D_k\,O_k
&&\text{(同一窗口下的恒等式)},\\
P_{ij}&=\frac{N_{ij}}{\sum_{j'=1}^{4}N_{ij'}}
&&\text{(包含自循环的转移概率)}.
\end{aligned}
$$

**符号：** $F_k$ 为状态 $k$ 的有效帧数，$R_k$ 为其连续段数，$F=\sum_k F_k$ 为全部有效帧数，$N_{ij}$ 是同一连续有效块内从状态 $i$ 到状态 $j$ 的相邻标签对数。无可计算分母时对应指标记为未定义。若出现率显示为“段/分钟”，需使用 $60O_k$。

### 1.3 计算口径与表格读法

**差值怎么看。** 同一患者的影像差值按 ON 减 OFF 计算，负数表示 ON 时该指标较小；运动改善按 OFF 减 ON 计算，正数表示评分下降。原始 $P$ 为单项检验结果，$q$ 为同一预设检验家族中的 BH-FDR 校正值。BH4、BH20、BH36、BH80 的检验家族不同，不应混用。

$
q_{(i)}=\min\left\{1,\ \min_{j\ge i}\frac{m}{j}p_{(j)}\right\},
\qquad p_{(1)}\le\cdots\le p_{(m)}.
$

**符号：** $m$ 为预先规定的检验总数，$i$ 为升序排列位置。报告 $q<0.05$ 时，表示该项通过对应家族的 BH-FDR 校正。

**复核 A3 时用到的细节。** 每次扫描保留原有的 210 帧时间轴，仅分析有效帧。 [输入与滤波核查](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/2d66fb12b5883aa3a81f30c5cf9bd749d6ffaaad/V3_BOLD_Microstate_Method_Optimization/reports/input_and_filter_audit.md) · [冻结 A3 方法](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/2d66fb12b5883aa3a81f30c5cf9bd749d6ffaaad/V4_Microstate_Statistical_Significance/reports/Statistical_Methods.md) · [标签核验](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/58bb1ad27964150cfa5765018967f4604804222f/BOLD_Microstate_Behavior_ON_OFF/round4/transition/results/Transition_Run_Manifest.json)

- F1 和 N0 用于处理信号。每个连续有效段先去线性趋势和均值，各脑区再在扫描内做时间标准化。比较脑图形状时，每帧减去 78 区的平均值，再缩放到单位长度。
- G1 用于学习模板。每位受试者的总训练权重为 1，患者的 ON 和 OFF 各占 0.5，每次扫描再把自身权重均分给峰值帧。
- S1 用动态规划逐段求出第四步的最小代价序列，缺帧两侧分别标记。

---

## 二、结论一｜帕金森患者 OFF 状态下 M4 持续时间显著延长

### 方法与公式

先算每个人每种状态的平均持续时间，再比较 25 名 OFF 患者与 15 名健康对照。表中报告组均值之差，分布符合预定条件时用 Welch t 检验，其余情况用 Mann–Whitney U 检验。

$$
\Delta\bar D_k^{\,\mathrm{OFF-HC}}
=\bar D_{k,\mathrm{OFF}}-\bar D_{k,\mathrm{HC}}
$$

\bar D`$ 分别是 OFF 患者与 HC 的组内平均持续时间；差值单位为秒，正值表示 OFF 组持续时间更长。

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

### 解释

M4 在患者 OFF 条件下表现出更长的连续驻留，说明该空间状态的时间组织与健康对照不同。

这属于疾病相关的微状态时间特征，不代表 M4 必然是帕金森病特异性状态，也不能直接将其解释为运动抑制或某个功能网络的异常激活。

**与 WEiDA 的对应**

两种分析均发现了 OFF 患者与 HC 之间的脑状态动态异常，但 WEiDA 主要报告特定状态占比的异常，本研究的主要阳性指标是 M4 持续时间。

---

## 三、结论二｜ON 条件下 M2、M4 持续时间显著缩短

### 方法与公式

分别计算每名患者四种状态的 ON/OFF 持续时间差，再根据各态配对差值的分布使用双侧配对 t 检验或 Wilcoxon 符号秩检验，对四态一起做 BH 校正。

$$
\begin{aligned}
\Delta D_{p,k}&=D_{p,k}^{\mathrm{ON}}-D_{p,k}^{\mathrm{OFF}},\\
\overline{\Delta D}_k&=\frac{1}{n}\sum_{p=1}^{n}\Delta D_{p,k},
\qquad n=25.
\end{aligned}
$$

**符号**　$`p`$ 表示患者，$`k`$ 表示状态，两项 $`D`$ 是同一患者在 ON 和 OFF 时该状态的平均持续时间。$`\Delta D_{pk}`$ 是配对变化，负值表示 ON 时缩短。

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

### 解释

ON 条件与 M2、M4 的连续驻留特征变化有关。它说明特定 BOLD 空间模式的连续停留时间发生改变，脑功能改善与灵活性需要相应的测量证据。

**与 WEiDA 的对应**

两种方法均观察到 ON/OFF 条件下的脑状态时间动力学变化。但 WEiDA 未报告持续时间的显著正常化，因此本研究的 M2、M4 结果属于互补发现，而不是对该项指标的直接复现。

---

## 四、结论三｜ON 条件下 M4 持续时间向 HC 参照靠近

### 方法与公式

15 名健康对照的 M4 平均持续时间为 7.67 秒。对每名患者，分别算 ON 和 OFF 的 M4 持续时间与此均值相差多少秒，两个距离都取绝对值。

$$
\begin{aligned}
d_p^{\mathrm{OFF}}&=\left|D_{p,4}^{\mathrm{OFF}}-\bar D_{4,\mathrm{HC}}\right|,\\
d_p^{\mathrm{ON}}&=\left|D_{p,4}^{\mathrm{ON}}-\bar D_{4,\mathrm{HC}}\right|,\\
\Delta d_p&=d_p^{\mathrm{OFF}}-d_p^{\mathrm{ON}}.
\end{aligned}
$$

**符号**　$`D_{p4}`$ 是患者 $`p`$ 的 M4 平均持续时间，上标表示刺激条件，$`\bar{D}_{4,\mathrm{HC}}`$ 是健康对照的 M4 均值。每对竖线取距离的绝对值，$`\Delta d_p`$ 为正表示 ON 时更接近健康参照。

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

### 解释

M4 的疾病相关持续时间差异在 ON 条件下有所减小。

该方向与 WEiDA 部分动态指标向健康参照靠近的现象相似。此处估计量是单个持续时间指标与 HC 均值的绝对距离，统计等效性尚未判定。 [Round 2 健康参照报告](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/58bb1ad27964150cfa5765018967f4604804222f/BOLD_Microstate_Behavior_ON_OFF/round2/reports/ON_OFF_Round2_Report.md)

---

## 五、结论四｜ON/OFF 条件下整体微状态转换组织显著改变

### 方法与公式

在同一连续有效时间段内，对每一帧都记录紧接着的下一帧去了哪个状态，段末无下一帧时停止计数。四种起点各有四种去向，形成一张 4 行 4 列的表。以 M4 到 M1 为例，下一帧仍是 M4 的情况也计入分母。

$$
P_{ij}=\frac{N_{ij}}{\sum_{k=1}^{4}N_{ik}}
$$

**符号**　$`i`$ 是当前状态，$`j`$ 是下一帧的状态，$`N_{ij}`$ 数同一有效段内这样的相邻帧对。分母让 $`k`$ 遍历四个可能去向，包含仍停在 $`i`$ 的次数。$`P_{ij}`$ 是从 $`i`$ 出发下一帧到 $`j`$ 的概率。

对每名患者计算 12 条非对角路径的 ON−OFF 概率差，对**整条 12 维向量**做配对符号翻转，并在每次置换后重新计算固定迹收缩的 Wald 统计量。

$
\begin{aligned}
\boldsymbol\delta_p
&=\left(P_{p,ij}^{\mathrm{ON}}-P_{p,ij}^{\mathrm{OFF}}\right)_{i\ne j}
\in\mathbb R^{12},\\
\bar{\boldsymbol\delta}
&=\frac{1}{n}\sum_{p=1}^{n}\boldsymbol\delta_p,\\
\widehat\Sigma_{\alpha}
&=(1-\alpha)\widehat\Sigma+
\alpha\frac{\operatorname{tr}(\widehat\Sigma)}{12}I_{12},
\qquad\alpha=0.10,\\
W_{\mathrm{obs}}
&=n\,\bar{\boldsymbol\delta}^{\,\mathsf T}
\widehat\Sigma_{\alpha}^{-1}\bar{\boldsymbol\delta},
\qquad n=25,\\
p_{\mathrm{perm}}
&=\frac{1+\sum_{b=1}^{B}\mathbf1(W_b\ge W_{\mathrm{obs}})}{B+1},
\qquad B=10\,000.
\end{aligned}
$

**符号：** $\widehat\Sigma$ 为配对差向量的样本协方差矩阵，$I_{12}$ 为单位矩阵，$W_b$ 是第 $b$ 次**整人同号翻转**后重新估计协方差得到的平方 Wald 统计量。使用其右尾置换分布检验整体双侧变化。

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

### 解释

置换检验支持联合向量在 ON/OFF 条件间发生变化。各路径的方向、幅度和校正证据见 Round 4 路径报告。

**与 WEiDA 的对应**

两项研究均观察到神经调控条件相关的脑状态转换重组。WEiDA 主要定位了特定路径，本研究则获得了多维整体转移组织变化的统计证据。

---

## 六、结论五｜M4 的维持、进入和退出表现出方向性重组

### 方法与公式

当前帧是 M4 时，可以问两个不同的问题。第一个是下一帧有多大概率仍是 M4，第二个是已经离开 M4 时有多大概率去了 M1。两者的分母不同。

$$
P_{44}=\frac{N_{44}}{N_{41}+N_{42}+N_{43}+N_{44}}
$$

**符号**　$`N_{4j}`$ 是当前帧为 M4、下一帧为状态 $`j`$ 的次数。$`P_{44}`$ 是下一帧仍为 M4 的概率，离开 M4 的概率为 $`1-P_{44}`$。

$$
P_{41}^{\mathrm{exit}}=\frac{N_{41}}{N_{41}+N_{42}+N_{43}}
$$

**符号**　上标 $\mathrm{exit}$ 表示已经离开 M4，$P_{41}^{\mathrm{exit}}$ 是这些离开事件中下一帧为 M1 的比例。

$
P_{i4}=\frac{N_{i4}}{\sum_{j=1}^{4}N_{ij}},
\quad i\in\{1,2,3\},
\qquad P_{\mathrm{leave},4}=1-P_{44}.
$

进入 M4 的三条路径各自以 M1、M2、M3 的全部有效来源邻对为分母；离开概率与 M4 自循环概率严格互补。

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

### 解释

M4 自循环下降与连续驻留缩短来自同一标签序列。自循环与总离开概率在数学上互补。退出后最常见的组均值去向从 OFF 的 M2 变为 ON 的 M1。完整行分母和退出条件分母各有一个 36 项路径家族，两家族均无 BH 或 Holm 通过项。进入和退出方向保留为候选线索。 [M4 动力学与配对效应](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/58bb1ad27964150cfa5765018967f4604804222f/BOLD_Microstate_Behavior_ON_OFF/round5/reports/Round5_M4_Mechanistic_Report.md)

---

## 七、结论六｜M4 占用率降低主要由连续驻留时间缩短构成

### 方法与公式

占用率是该状态帧数占全部有效帧的比例，出现率是该状态的连续段数除以总有效时间。把时间都换算成秒，就能区分某种状态是每次停留变短，还是出现次数变少。

$$
C_k=\frac{F_k}{F}=D_k O_k,
\qquad O_k=\frac{R_k}{F\,\mathrm{TR}}\quad(\text{段/秒})
$$

O_k`$ 为段/秒，# STN-DBS 帕金森病 BOLD 微状态动力学研究阶段性报告

本研究用静息态 fMRI 比较同一批帕金森病患者在脑深部刺激开启（ON）和关闭（OFF）时的脑活动。**ON 时，M2 和 M4 每次连续出现的时间平均缩短了 2.23 秒和 3.07 秒。** 患者的运动总分也平均下降了 20.68 分，但微状态变化幅度与个人运动改善幅度的关联均未通过预设的多重比较校正。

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

HC 指健康对照。本队列有 15 名 HC 提供影像参照，WEiDA 原论文报告了 16 名。项目中的 HC 评分零值是描述性约定，原始运动评估记录待核实。脑—行为关联使用患者的 ON/OFF 配对历史评分。 [临床访视审计](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/58bb1ad27964150cfa5765018967f4604804222f/BOLD_Microstate_Behavior_ON_OFF/round4/audit/Clinical_Timing_Audit_Report.md) · [WEiDA 原论文](https://doi.org/10.1038/s41531-026-01354-3)

### 1.2 微状态怎么计算

**方法流程：** 将 BOLD 信号转换为 78 个脑区的时间序列，计算 GFP 峰值，使用五折折外训练生成四张空间模板，逐帧解码并统一状态编号，最后提取时间动力学指标。

M1–M4 是四种 78 维**空间模式**；每次扫描对每帧分配一个状态标签，标签随时间的变化才是微状态序列。空间模板整体反号不影响极性不敏感的匹配结果。

#### 第一步　提取 78 个 ROI 的 BOLD 时间序列

对预处理后的 BOLD 影像按 AAL78 图谱提取各 ROI 的体素均值，之后沿用冻结流程中的 0.01–0.08 Hz 信号口径、去趋势和标准化。

$$
x_{t,r}=\frac{1}{|V_r|}\sum_{v\in V_r}b_{t,v},
\qquad X=(x_{t,r})\in\mathbb{R}^{T\times78}
$$

**符号：** $t$ 是帧号，$r\in\{1,\ldots,78\}$ 是脑区编号，$V_r$ 是该脑区的体素集合，$b_{t,v}$ 为体素信号，$x_{t,r}$ 为 ROI 均值，$T$ 为扫描时间点数。TR 为 2.1 秒。此式表示 ROI 提取，不意味着重新滤波已滤波的体素图像。

#### 第二步　计算 GFP 并选择峰值帧

对每个 ROI 在有效连续段内去趋势、在扫描内按时间标准化为 $y_{t,r}$，计算一帧的空间标准差，仅选取严格高于前后相邻有效帧的局部峰用于训练。

$$
\begin{aligned}
\bar y_t&=\frac{1}{78}\sum_{r=1}^{78}y_{t,r},\\
g_t&=\sqrt{\frac{1}{78}\sum_{r=1}^{78}(y_{t,r}-\bar y_t)^2},\\
t\in\mathcal T_{\mathrm{peak}}
&\iff g_t>g_{t-1}\ \text{且}\ g_t>g_{t+1}.
\end{aligned}
$$

**符号：** $\bar y_t$ 是该帧的 ROI 空间均值，$g_t$ 为全局场功率（GFP），$\mathcal T_{\mathrm{peak}}$ 为峰值时间点集合。前后两帧必须属于同一连续有效段。

#### 第三步　从峰值帧训练四张空间模板

对每个峰值脑图进行空间去均值与 L2 归一化，以空间相关系数平方和 GFP 峰权重衡量模板拟合，并将同一患者的 ON/OFF 放在同一留出折。

$$
\begin{aligned}
\widetilde{\boldsymbol y}_t
&=\frac{\boldsymbol y_t-\bar y_t\boldsymbol 1}
{\|\boldsymbol y_t-\bar y_t\boldsymbol 1\|_2},\\
c_{m,k}&=\operatorname{corr}
(\widetilde{\boldsymbol y}_m,\boldsymbol M_k),\\
Q&=\frac{\displaystyle\sum_{m=1}^{M}a_m\max_{1\le k\le4}c_{m,k}^{\,2}}
{\displaystyle\sum_{m=1}^{M}a_m}.
\end{aligned}
$$

**符号：** $\boldsymbol M_k\in\mathbb R^{78}$ 为第 $k$ 张空间模板，$m$ 为峰值帧编号，$M$ 为训练峰值总数，$c_{m,k}$ 为 Pearson 空间相关，$a_m$ 为训练权重。每位受试者的总训练权重为 1，同一患者的 ON/OFF 各占 0.5，再分配给峰值帧。$Q$ 是加权拟合分数，相关平方使模板整体正负号不改变得分。

#### 第四步　使用动态规划逐帧解码

对留出扫描的每个连续有效块，联合最小化逐帧模板拟合误差与状态切换惩罚，得到该块的最优标签序列。

$$
\begin{aligned}
\boldsymbol z_B^{\,*}
&=\underset{\boldsymbol z_B\in\{1,2,3,4\}^{|B|}}{\arg\min}L_B(\boldsymbol z_B),\\
L_B(\boldsymbol z_B)
&=\sum_{t\in B}w_t(1-c_{t,z_t}^{\,2})
+\lambda\!\!\sum_{\substack{t\in B\\t-1\in B}}
\mathbf1(z_t\ne z_{t-1}),\\
w_t&=\frac{g_t^2}
{\displaystyle\frac{1}{F}\sum_{u\in\mathcal T_{\mathrm{valid}}}g_u^2},
\qquad\lambda=0.04.
\end{aligned}
$$

**符号：** $B$ 是连续有效时间块，$z_t\in\{1,2,3,4\}$ 是候选状态标签，$c_{t,z_t}$ 为该帧与所选模板的空间相关，$w_t$ 为本扫描 GFP 平方归一化权重，$F$ 是有效帧数。指示函数 $\mathbf1(\cdot)$ 在相邻标签不同时为 1；不同有效块之间不累计切换次数。

#### 第五步　五折模板统一 M1–M4 编号

将各折的四张模板与第 0 折的参考模板做一一匹配，以绝对空间相关总和最大的映射统一状态编号。

$$
\begin{aligned}
h_{k,j}&=\operatorname{corr}
(\boldsymbol M_k^{(\mathrm{fold})},\boldsymbol M_j^{(0)}),\\
\pi^*&=\underset{\pi\in\mathfrak S_4}{\arg\max}
\sum_{k=1}^{4}|h_{k,\pi(k)}|,\\
s_t&=\pi^*(z_t).
\end{aligned}
$$

**符号：** $\mathfrak S_4$ 为四个状态的一一排列集合，$\pi^*(k)$ 为本折状态 $k$ 对应的参考编号，$s_t$ 为统一后的状态标签。本研究复用已冻结的匹配及质量门槛，不重新训练或重新匹配。

#### 第六步　从标签序列提取时间动力学

把每个状态的相邻有效帧合并为连续段，缺帧和状态改变均构成分段边界，据此计算平均持续时间、占用率、出现率与转移概率。

$$
\begin{aligned}
D_k&=\frac{F_k\,\mathrm{TR}}{R_k}
&&\text{(平均持续时间，秒)},\\
C_k&=\frac{F_k}{F}
&&\text{(占用率)},\\
O_k&=\frac{R_k}{F\,\mathrm{TR}}
&&\text{(出现率，段/秒)},\\
C_k&=D_k\,O_k
&&\text{(同一窗口下的恒等式)},\\
P_{ij}&=\frac{N_{ij}}{\sum_{j'=1}^{4}N_{ij'}}
&&\text{(包含自循环的转移概率)}.
\end{aligned}
$$

**符号：** $F_k$ 为状态 $k$ 的有效帧数，$R_k$ 为其连续段数，$F=\sum_k F_k$ 为全部有效帧数，$N_{ij}$ 是同一连续有效块内从状态 $i$ 到状态 $j$ 的相邻标签对数。无可计算分母时对应指标记为未定义。若出现率显示为“段/分钟”，需使用 $60O_k$。

### 1.3 计算口径与表格读法

**差值怎么看。** 同一患者的影像差值按 ON 减 OFF 计算，负数表示 ON 时该指标较小；运动改善按 OFF 减 ON 计算，正数表示评分下降。原始 $P$ 为单项检验结果，$q$ 为同一预设检验家族中的 BH-FDR 校正值。BH4、BH20、BH36、BH80 的检验家族不同，不应混用。

$
q_{(i)}=\min\left\{1,\ \min_{j\ge i}\frac{m}{j}p_{(j)}\right\},
\qquad p_{(1)}\le\cdots\le p_{(m)}.
$

**符号：** $m$ 为预先规定的检验总数，$i$ 为升序排列位置。报告 $q<0.05$ 时，表示该项通过对应家族的 BH-FDR 校正。

**复核 A3 时用到的细节。** 每次扫描保留原有的 210 帧时间轴，仅分析有效帧。 [输入与滤波核查](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/2d66fb12b5883aa3a81f30c5cf9bd749d6ffaaad/V3_BOLD_Microstate_Method_Optimization/reports/input_and_filter_audit.md) · [冻结 A3 方法](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/2d66fb12b5883aa3a81f30c5cf9bd749d6ffaaad/V4_Microstate_Statistical_Significance/reports/Statistical_Methods.md) · [标签核验](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/58bb1ad27964150cfa5765018967f4604804222f/BOLD_Microstate_Behavior_ON_OFF/round4/transition/results/Transition_Run_Manifest.json)

- F1 和 N0 用于处理信号。每个连续有效段先去线性趋势和均值，各脑区再在扫描内做时间标准化。比较脑图形状时，每帧减去 78 区的平均值，再缩放到单位长度。
- G1 用于学习模板。每位受试者的总训练权重为 1，患者的 ON 和 OFF 各占 0.5，每次扫描再把自身权重均分给峰值帧。
- S1 用动态规划逐段求出第四步的最小代价序列，缺帧两侧分别标记。

---

## 二、结论一｜帕金森患者 OFF 状态下 M4 持续时间显著延长

### 方法与公式

先算每个人每种状态的平均持续时间，再比较 25 名 OFF 患者与 15 名健康对照。表中报告组均值之差，分布符合预定条件时用 Welch t 检验，其余情况用 Mann–Whitney U 检验。

$$
\Delta\bar D_k^{\,\mathrm{OFF-HC}}
=\bar D_{k,\mathrm{OFF}}-\bar D_{k,\mathrm{HC}}
$$

**符号**　# STN-DBS 帕金森病 BOLD 微状态动力学研究阶段性报告

本研究用静息态 fMRI 比较同一批帕金森病患者在脑深部刺激开启（ON）和关闭（OFF）时的脑活动。**ON 时，M2 和 M4 每次连续出现的时间平均缩短了 2.23 秒和 3.07 秒。** 患者的运动总分也平均下降了 20.68 分，但微状态变化幅度与个人运动改善幅度的关联均未通过预设的多重比较校正。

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

HC 指健康对照。本队列有 15 名 HC 提供影像参照，WEiDA 原论文报告了 16 名。项目中的 HC 评分零值是描述性约定，原始运动评估记录待核实。脑—行为关联使用患者的 ON/OFF 配对历史评分。 [临床访视审计](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/58bb1ad27964150cfa5765018967f4604804222f/BOLD_Microstate_Behavior_ON_OFF/round4/audit/Clinical_Timing_Audit_Report.md) · [WEiDA 原论文](https://doi.org/10.1038/s41531-026-01354-3)

### 1.2 微状态怎么计算

**方法流程：** 将 BOLD 信号转换为 78 个脑区的时间序列，计算 GFP 峰值，使用五折折外训练生成四张空间模板，逐帧解码并统一状态编号，最后提取时间动力学指标。

M1–M4 是四种 78 维**空间模式**；每次扫描对每帧分配一个状态标签，标签随时间的变化才是微状态序列。空间模板整体反号不影响极性不敏感的匹配结果。

#### 第一步　提取 78 个 ROI 的 BOLD 时间序列

对预处理后的 BOLD 影像按 AAL78 图谱提取各 ROI 的体素均值，之后沿用冻结流程中的 0.01–0.08 Hz 信号口径、去趋势和标准化。

$$
x_{t,r}=\frac{1}{|V_r|}\sum_{v\in V_r}b_{t,v},
\qquad X=(x_{t,r})\in\mathbb{R}^{T\times78}
$$

**符号：** $t$ 是帧号，$r\in\{1,\ldots,78\}$ 是脑区编号，$V_r$ 是该脑区的体素集合，$b_{t,v}$ 为体素信号，$x_{t,r}$ 为 ROI 均值，$T$ 为扫描时间点数。TR 为 2.1 秒。此式表示 ROI 提取，不意味着重新滤波已滤波的体素图像。

#### 第二步　计算 GFP 并选择峰值帧

对每个 ROI 在有效连续段内去趋势、在扫描内按时间标准化为 $y_{t,r}$，计算一帧的空间标准差，仅选取严格高于前后相邻有效帧的局部峰用于训练。

$$
\begin{aligned}
\bar y_t&=\frac{1}{78}\sum_{r=1}^{78}y_{t,r},\\
g_t&=\sqrt{\frac{1}{78}\sum_{r=1}^{78}(y_{t,r}-\bar y_t)^2},\\
t\in\mathcal T_{\mathrm{peak}}
&\iff g_t>g_{t-1}\ \text{且}\ g_t>g_{t+1}.
\end{aligned}
$$

**符号：** $\bar y_t$ 是该帧的 ROI 空间均值，$g_t$ 为全局场功率（GFP），$\mathcal T_{\mathrm{peak}}$ 为峰值时间点集合。前后两帧必须属于同一连续有效段。

#### 第三步　从峰值帧训练四张空间模板

对每个峰值脑图进行空间去均值与 L2 归一化，以空间相关系数平方和 GFP 峰权重衡量模板拟合，并将同一患者的 ON/OFF 放在同一留出折。

$$
\begin{aligned}
\widetilde{\boldsymbol y}_t
&=\frac{\boldsymbol y_t-\bar y_t\boldsymbol 1}
{\|\boldsymbol y_t-\bar y_t\boldsymbol 1\|_2},\\
c_{m,k}&=\operatorname{corr}
(\widetilde{\boldsymbol y}_m,\boldsymbol M_k),\\
Q&=\frac{\displaystyle\sum_{m=1}^{M}a_m\max_{1\le k\le4}c_{m,k}^{\,2}}
{\displaystyle\sum_{m=1}^{M}a_m}.
\end{aligned}
$$

**符号：** $\boldsymbol M_k\in\mathbb R^{78}$ 为第 $k$ 张空间模板，$m$ 为峰值帧编号，$M$ 为训练峰值总数，$c_{m,k}$ 为 Pearson 空间相关，$a_m$ 为训练权重。每位受试者的总训练权重为 1，同一患者的 ON/OFF 各占 0.5，再分配给峰值帧。$Q$ 是加权拟合分数，相关平方使模板整体正负号不改变得分。

#### 第四步　使用动态规划逐帧解码

对留出扫描的每个连续有效块，联合最小化逐帧模板拟合误差与状态切换惩罚，得到该块的最优标签序列。

$$
\begin{aligned}
\boldsymbol z_B^{\,*}
&=\underset{\boldsymbol z_B\in\{1,2,3,4\}^{|B|}}{\arg\min}L_B(\boldsymbol z_B),\\
L_B(\boldsymbol z_B)
&=\sum_{t\in B}w_t(1-c_{t,z_t}^{\,2})
+\lambda\!\!\sum_{\substack{t\in B\\t-1\in B}}
\mathbf1(z_t\ne z_{t-1}),\\
w_t&=\frac{g_t^2}
{\displaystyle\frac{1}{F}\sum_{u\in\mathcal T_{\mathrm{valid}}}g_u^2},
\qquad\lambda=0.04.
\end{aligned}
$$

**符号：** $B$ 是连续有效时间块，$z_t\in\{1,2,3,4\}$ 是候选状态标签，$c_{t,z_t}$ 为该帧与所选模板的空间相关，$w_t$ 为本扫描 GFP 平方归一化权重，$F$ 是有效帧数。指示函数 $\mathbf1(\cdot)$ 在相邻标签不同时为 1；不同有效块之间不累计切换次数。

#### 第五步　五折模板统一 M1–M4 编号

将各折的四张模板与第 0 折的参考模板做一一匹配，以绝对空间相关总和最大的映射统一状态编号。

$$
\begin{aligned}
h_{k,j}&=\operatorname{corr}
(\boldsymbol M_k^{(\mathrm{fold})},\boldsymbol M_j^{(0)}),\\
\pi^*&=\underset{\pi\in\mathfrak S_4}{\arg\max}
\sum_{k=1}^{4}|h_{k,\pi(k)}|,\\
s_t&=\pi^*(z_t).
\end{aligned}
$$

**符号：** $\mathfrak S_4$ 为四个状态的一一排列集合，$\pi^*(k)$ 为本折状态 $k$ 对应的参考编号，$s_t$ 为统一后的状态标签。本研究复用已冻结的匹配及质量门槛，不重新训练或重新匹配。

#### 第六步　从标签序列提取时间动力学

把每个状态的相邻有效帧合并为连续段，缺帧和状态改变均构成分段边界，据此计算平均持续时间、占用率、出现率与转移概率。

$$
\begin{aligned}
D_k&=\frac{F_k\,\mathrm{TR}}{R_k}
&&\text{(平均持续时间，秒)},\\
C_k&=\frac{F_k}{F}
&&\text{(占用率)},\\
O_k&=\frac{R_k}{F\,\mathrm{TR}}
&&\text{(出现率，段/秒)},\\
C_k&=D_k\,O_k
&&\text{(同一窗口下的恒等式)},\\
P_{ij}&=\frac{N_{ij}}{\sum_{j'=1}^{4}N_{ij'}}
&&\text{(包含自循环的转移概率)}.
\end{aligned}
$$

**符号：** $F_k$ 为状态 $k$ 的有效帧数，$R_k$ 为其连续段数，$F=\sum_k F_k$ 为全部有效帧数，$N_{ij}$ 是同一连续有效块内从状态 $i$ 到状态 $j$ 的相邻标签对数。无可计算分母时对应指标记为未定义。若出现率显示为“段/分钟”，需使用 $60O_k$。

### 1.3 计算口径与表格读法

**差值怎么看。** 同一患者的影像差值按 ON 减 OFF 计算，负数表示 ON 时该指标较小；运动改善按 OFF 减 ON 计算，正数表示评分下降。原始 $P$ 为单项检验结果，$q$ 为同一预设检验家族中的 BH-FDR 校正值。BH4、BH20、BH36、BH80 的检验家族不同，不应混用。

$
q_{(i)}=\min\left\{1,\ \min_{j\ge i}\frac{m}{j}p_{(j)}\right\},
\qquad p_{(1)}\le\cdots\le p_{(m)}.
$

**符号：** $m$ 为预先规定的检验总数，$i$ 为升序排列位置。报告 $q<0.05$ 时，表示该项通过对应家族的 BH-FDR 校正。

**复核 A3 时用到的细节。** 每次扫描保留原有的 210 帧时间轴，仅分析有效帧。 [输入与滤波核查](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/2d66fb12b5883aa3a81f30c5cf9bd749d6ffaaad/V3_BOLD_Microstate_Method_Optimization/reports/input_and_filter_audit.md) · [冻结 A3 方法](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/2d66fb12b5883aa3a81f30c5cf9bd749d6ffaaad/V4_Microstate_Statistical_Significance/reports/Statistical_Methods.md) · [标签核验](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/58bb1ad27964150cfa5765018967f4604804222f/BOLD_Microstate_Behavior_ON_OFF/round4/transition/results/Transition_Run_Manifest.json)

- F1 和 N0 用于处理信号。每个连续有效段先去线性趋势和均值，各脑区再在扫描内做时间标准化。比较脑图形状时，每帧减去 78 区的平均值，再缩放到单位长度。
- G1 用于学习模板。每位受试者的总训练权重为 1，患者的 ON 和 OFF 各占 0.5，每次扫描再把自身权重均分给峰值帧。
- S1 用动态规划逐段求出第四步的最小代价序列，缺帧两侧分别标记。

---

## 二、结论一｜帕金森患者 OFF 状态下 M4 持续时间显著延长

### 方法与公式

先算每个人每种状态的平均持续时间，再比较 25 名 OFF 患者与 15 名健康对照。表中报告组均值之差，分布符合预定条件时用 Welch t 检验，其余情况用 Mann–Whitney U 检验。

$$
\Delta\bar D_k^{\,\mathrm{OFF-HC}}
=\bar D_{k,\mathrm{OFF}}-\bar D_{k,\mathrm{HC}}
$$

k`$ 是状态编号，两项 # STN-DBS 帕金森病 BOLD 微状态动力学研究阶段性报告

本研究用静息态 fMRI 比较同一批帕金森病患者在脑深部刺激开启（ON）和关闭（OFF）时的脑活动。**ON 时，M2 和 M4 每次连续出现的时间平均缩短了 2.23 秒和 3.07 秒。** 患者的运动总分也平均下降了 20.68 分，但微状态变化幅度与个人运动改善幅度的关联均未通过预设的多重比较校正。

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

HC 指健康对照。本队列有 15 名 HC 提供影像参照，WEiDA 原论文报告了 16 名。项目中的 HC 评分零值是描述性约定，原始运动评估记录待核实。脑—行为关联使用患者的 ON/OFF 配对历史评分。 [临床访视审计](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/58bb1ad27964150cfa5765018967f4604804222f/BOLD_Microstate_Behavior_ON_OFF/round4/audit/Clinical_Timing_Audit_Report.md) · [WEiDA 原论文](https://doi.org/10.1038/s41531-026-01354-3)

### 1.2 微状态怎么计算

**方法流程：** 将 BOLD 信号转换为 78 个脑区的时间序列，计算 GFP 峰值，使用五折折外训练生成四张空间模板，逐帧解码并统一状态编号，最后提取时间动力学指标。

M1–M4 是四种 78 维**空间模式**；每次扫描对每帧分配一个状态标签，标签随时间的变化才是微状态序列。空间模板整体反号不影响极性不敏感的匹配结果。

#### 第一步　提取 78 个 ROI 的 BOLD 时间序列

对预处理后的 BOLD 影像按 AAL78 图谱提取各 ROI 的体素均值，之后沿用冻结流程中的 0.01–0.08 Hz 信号口径、去趋势和标准化。

$$
x_{t,r}=\frac{1}{|V_r|}\sum_{v\in V_r}b_{t,v},
\qquad X=(x_{t,r})\in\mathbb{R}^{T\times78}
$$

**符号：** $t$ 是帧号，$r\in\{1,\ldots,78\}$ 是脑区编号，$V_r$ 是该脑区的体素集合，$b_{t,v}$ 为体素信号，$x_{t,r}$ 为 ROI 均值，$T$ 为扫描时间点数。TR 为 2.1 秒。此式表示 ROI 提取，不意味着重新滤波已滤波的体素图像。

#### 第二步　计算 GFP 并选择峰值帧

对每个 ROI 在有效连续段内去趋势、在扫描内按时间标准化为 $y_{t,r}$，计算一帧的空间标准差，仅选取严格高于前后相邻有效帧的局部峰用于训练。

$$
\begin{aligned}
\bar y_t&=\frac{1}{78}\sum_{r=1}^{78}y_{t,r},\\
g_t&=\sqrt{\frac{1}{78}\sum_{r=1}^{78}(y_{t,r}-\bar y_t)^2},\\
t\in\mathcal T_{\mathrm{peak}}
&\iff g_t>g_{t-1}\ \text{且}\ g_t>g_{t+1}.
\end{aligned}
$$

**符号：** $\bar y_t$ 是该帧的 ROI 空间均值，$g_t$ 为全局场功率（GFP），$\mathcal T_{\mathrm{peak}}$ 为峰值时间点集合。前后两帧必须属于同一连续有效段。

#### 第三步　从峰值帧训练四张空间模板

对每个峰值脑图进行空间去均值与 L2 归一化，以空间相关系数平方和 GFP 峰权重衡量模板拟合，并将同一患者的 ON/OFF 放在同一留出折。

$$
\begin{aligned}
\widetilde{\boldsymbol y}_t
&=\frac{\boldsymbol y_t-\bar y_t\boldsymbol 1}
{\|\boldsymbol y_t-\bar y_t\boldsymbol 1\|_2},\\
c_{m,k}&=\operatorname{corr}
(\widetilde{\boldsymbol y}_m,\boldsymbol M_k),\\
Q&=\frac{\displaystyle\sum_{m=1}^{M}a_m\max_{1\le k\le4}c_{m,k}^{\,2}}
{\displaystyle\sum_{m=1}^{M}a_m}.
\end{aligned}
$$

**符号：** $\boldsymbol M_k\in\mathbb R^{78}$ 为第 $k$ 张空间模板，$m$ 为峰值帧编号，$M$ 为训练峰值总数，$c_{m,k}$ 为 Pearson 空间相关，$a_m$ 为训练权重。每位受试者的总训练权重为 1，同一患者的 ON/OFF 各占 0.5，再分配给峰值帧。$Q$ 是加权拟合分数，相关平方使模板整体正负号不改变得分。

#### 第四步　使用动态规划逐帧解码

对留出扫描的每个连续有效块，联合最小化逐帧模板拟合误差与状态切换惩罚，得到该块的最优标签序列。

$$
\begin{aligned}
\boldsymbol z_B^{\,*}
&=\underset{\boldsymbol z_B\in\{1,2,3,4\}^{|B|}}{\arg\min}L_B(\boldsymbol z_B),\\
L_B(\boldsymbol z_B)
&=\sum_{t\in B}w_t(1-c_{t,z_t}^{\,2})
+\lambda\!\!\sum_{\substack{t\in B\\t-1\in B}}
\mathbf1(z_t\ne z_{t-1}),\\
w_t&=\frac{g_t^2}
{\displaystyle\frac{1}{F}\sum_{u\in\mathcal T_{\mathrm{valid}}}g_u^2},
\qquad\lambda=0.04.
\end{aligned}
$$

**符号：** $B$ 是连续有效时间块，$z_t\in\{1,2,3,4\}$ 是候选状态标签，$c_{t,z_t}$ 为该帧与所选模板的空间相关，$w_t$ 为本扫描 GFP 平方归一化权重，$F$ 是有效帧数。指示函数 $\mathbf1(\cdot)$ 在相邻标签不同时为 1；不同有效块之间不累计切换次数。

#### 第五步　五折模板统一 M1–M4 编号

将各折的四张模板与第 0 折的参考模板做一一匹配，以绝对空间相关总和最大的映射统一状态编号。

$$
\begin{aligned}
h_{k,j}&=\operatorname{corr}
(\boldsymbol M_k^{(\mathrm{fold})},\boldsymbol M_j^{(0)}),\\
\pi^*&=\underset{\pi\in\mathfrak S_4}{\arg\max}
\sum_{k=1}^{4}|h_{k,\pi(k)}|,\\
s_t&=\pi^*(z_t).
\end{aligned}
$$

**符号：** $\mathfrak S_4$ 为四个状态的一一排列集合，$\pi^*(k)$ 为本折状态 $k$ 对应的参考编号，$s_t$ 为统一后的状态标签。本研究复用已冻结的匹配及质量门槛，不重新训练或重新匹配。

#### 第六步　从标签序列提取时间动力学

把每个状态的相邻有效帧合并为连续段，缺帧和状态改变均构成分段边界，据此计算平均持续时间、占用率、出现率与转移概率。

$$
\begin{aligned}
D_k&=\frac{F_k\,\mathrm{TR}}{R_k}
&&\text{(平均持续时间，秒)},\\
C_k&=\frac{F_k}{F}
&&\text{(占用率)},\\
O_k&=\frac{R_k}{F\,\mathrm{TR}}
&&\text{(出现率，段/秒)},\\
C_k&=D_k\,O_k
&&\text{(同一窗口下的恒等式)},\\
P_{ij}&=\frac{N_{ij}}{\sum_{j'=1}^{4}N_{ij'}}
&&\text{(包含自循环的转移概率)}.
\end{aligned}
$$

**符号：** $F_k$ 为状态 $k$ 的有效帧数，$R_k$ 为其连续段数，$F=\sum_k F_k$ 为全部有效帧数，$N_{ij}$ 是同一连续有效块内从状态 $i$ 到状态 $j$ 的相邻标签对数。无可计算分母时对应指标记为未定义。若出现率显示为“段/分钟”，需使用 $60O_k$。

### 1.3 计算口径与表格读法

**差值怎么看。** 同一患者的影像差值按 ON 减 OFF 计算，负数表示 ON 时该指标较小；运动改善按 OFF 减 ON 计算，正数表示评分下降。原始 $P$ 为单项检验结果，$q$ 为同一预设检验家族中的 BH-FDR 校正值。BH4、BH20、BH36、BH80 的检验家族不同，不应混用。

$
q_{(i)}=\min\left\{1,\ \min_{j\ge i}\frac{m}{j}p_{(j)}\right\},
\qquad p_{(1)}\le\cdots\le p_{(m)}.
$

**符号：** $m$ 为预先规定的检验总数，$i$ 为升序排列位置。报告 $q<0.05$ 时，表示该项通过对应家族的 BH-FDR 校正。

**复核 A3 时用到的细节。** 每次扫描保留原有的 210 帧时间轴，仅分析有效帧。 [输入与滤波核查](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/2d66fb12b5883aa3a81f30c5cf9bd749d6ffaaad/V3_BOLD_Microstate_Method_Optimization/reports/input_and_filter_audit.md) · [冻结 A3 方法](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/2d66fb12b5883aa3a81f30c5cf9bd749d6ffaaad/V4_Microstate_Statistical_Significance/reports/Statistical_Methods.md) · [标签核验](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/58bb1ad27964150cfa5765018967f4604804222f/BOLD_Microstate_Behavior_ON_OFF/round4/transition/results/Transition_Run_Manifest.json)

- F1 和 N0 用于处理信号。每个连续有效段先去线性趋势和均值，各脑区再在扫描内做时间标准化。比较脑图形状时，每帧减去 78 区的平均值，再缩放到单位长度。
- G1 用于学习模板。每位受试者的总训练权重为 1，患者的 ON 和 OFF 各占 0.5，每次扫描再把自身权重均分给峰值帧。
- S1 用动态规划逐段求出第四步的最小代价序列，缺帧两侧分别标记。

---

## 二、结论一｜帕金森患者 OFF 状态下 M4 持续时间显著延长

### 方法与公式

先算每个人每种状态的平均持续时间，再比较 25 名 OFF 患者与 15 名健康对照。表中报告组均值之差，分布符合预定条件时用 Welch t 检验，其余情况用 Mann–Whitney U 检验。

$$
\Delta\bar D_k^{\,\mathrm{OFF-HC}}
=\bar D_{k,\mathrm{OFF}}-\bar D_{k,\mathrm{HC}}
$$

\bar D`$ 分别是 OFF 患者与 HC 的组内平均持续时间；差值单位为秒，正值表示 OFF 组持续时间更长。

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

### 解释

M4 在患者 OFF 条件下表现出更长的连续驻留，说明该空间状态的时间组织与健康对照不同。

这属于疾病相关的微状态时间特征，不代表 M4 必然是帕金森病特异性状态，也不能直接将其解释为运动抑制或某个功能网络的异常激活。

**与 WEiDA 的对应**

两种分析均发现了 OFF 患者与 HC 之间的脑状态动态异常，但 WEiDA 主要报告特定状态占比的异常，本研究的主要阳性指标是 M4 持续时间。

---

## 三、结论二｜ON 条件下 M2、M4 持续时间显著缩短

### 方法与公式

分别计算每名患者四种状态的 ON/OFF 持续时间差，再根据各态配对差值的分布使用双侧配对 t 检验或 Wilcoxon 符号秩检验，对四态一起做 BH 校正。

$$
\begin{aligned}
\Delta D_{p,k}&=D_{p,k}^{\mathrm{ON}}-D_{p,k}^{\mathrm{OFF}},\\
\overline{\Delta D}_k&=\frac{1}{n}\sum_{p=1}^{n}\Delta D_{p,k},
\qquad n=25.
\end{aligned}
$$

**符号**　$`p`$ 表示患者，$`k`$ 表示状态，两项 $`D`$ 是同一患者在 ON 和 OFF 时该状态的平均持续时间。$`\Delta D_{pk}`$ 是配对变化，负值表示 ON 时缩短。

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

### 解释

ON 条件与 M2、M4 的连续驻留特征变化有关。它说明特定 BOLD 空间模式的连续停留时间发生改变，脑功能改善与灵活性需要相应的测量证据。

**与 WEiDA 的对应**

两种方法均观察到 ON/OFF 条件下的脑状态时间动力学变化。但 WEiDA 未报告持续时间的显著正常化，因此本研究的 M2、M4 结果属于互补发现，而不是对该项指标的直接复现。

---

## 四、结论三｜ON 条件下 M4 持续时间向 HC 参照靠近

### 方法与公式

15 名健康对照的 M4 平均持续时间为 7.67 秒。对每名患者，分别算 ON 和 OFF 的 M4 持续时间与此均值相差多少秒，两个距离都取绝对值。

$$
\begin{aligned}
d_p^{\mathrm{OFF}}&=\left|D_{p,4}^{\mathrm{OFF}}-\bar D_{4,\mathrm{HC}}\right|,\\
d_p^{\mathrm{ON}}&=\left|D_{p,4}^{\mathrm{ON}}-\bar D_{4,\mathrm{HC}}\right|,\\
\Delta d_p&=d_p^{\mathrm{OFF}}-d_p^{\mathrm{ON}}.
\end{aligned}
$$

**符号**　$`D_{p4}`$ 是患者 $`p`$ 的 M4 平均持续时间，上标表示刺激条件，$`\bar{D}_{4,\mathrm{HC}}`$ 是健康对照的 M4 均值。每对竖线取距离的绝对值，$`\Delta d_p`$ 为正表示 ON 时更接近健康参照。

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

### 解释

M4 的疾病相关持续时间差异在 ON 条件下有所减小。

该方向与 WEiDA 部分动态指标向健康参照靠近的现象相似。此处估计量是单个持续时间指标与 HC 均值的绝对距离，统计等效性尚未判定。 [Round 2 健康参照报告](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/58bb1ad27964150cfa5765018967f4604804222f/BOLD_Microstate_Behavior_ON_OFF/round2/reports/ON_OFF_Round2_Report.md)

---

## 五、结论四｜ON/OFF 条件下整体微状态转换组织显著改变

### 方法与公式

在同一连续有效时间段内，对每一帧都记录紧接着的下一帧去了哪个状态，段末无下一帧时停止计数。四种起点各有四种去向，形成一张 4 行 4 列的表。以 M4 到 M1 为例，下一帧仍是 M4 的情况也计入分母。

$$
P_{ij}=\frac{N_{ij}}{\sum_{k=1}^{4}N_{ik}}
$$

**符号**　$`i`$ 是当前状态，$`j`$ 是下一帧的状态，$`N_{ij}`$ 数同一有效段内这样的相邻帧对。分母让 $`k`$ 遍历四个可能去向，包含仍停在 $`i`$ 的次数。$`P_{ij}`$ 是从 $`i`$ 出发下一帧到 $`j`$ 的概率。

对每名患者计算 12 条非对角路径的 ON−OFF 概率差，对**整条 12 维向量**做配对符号翻转，并在每次置换后重新计算固定迹收缩的 Wald 统计量。

$
\begin{aligned}
\boldsymbol\delta_p
&=\left(P_{p,ij}^{\mathrm{ON}}-P_{p,ij}^{\mathrm{OFF}}\right)_{i\ne j}
\in\mathbb R^{12},\\
\bar{\boldsymbol\delta}
&=\frac{1}{n}\sum_{p=1}^{n}\boldsymbol\delta_p,\\
\widehat\Sigma_{\alpha}
&=(1-\alpha)\widehat\Sigma+
\alpha\frac{\operatorname{tr}(\widehat\Sigma)}{12}I_{12},
\qquad\alpha=0.10,\\
W_{\mathrm{obs}}
&=n\,\bar{\boldsymbol\delta}^{\,\mathsf T}
\widehat\Sigma_{\alpha}^{-1}\bar{\boldsymbol\delta},
\qquad n=25,\\
p_{\mathrm{perm}}
&=\frac{1+\sum_{b=1}^{B}\mathbf1(W_b\ge W_{\mathrm{obs}})}{B+1},
\qquad B=10\,000.
\end{aligned}
$

**符号：** $\widehat\Sigma$ 为配对差向量的样本协方差矩阵，$I_{12}$ 为单位矩阵，$W_b$ 是第 $b$ 次**整人同号翻转**后重新估计协方差得到的平方 Wald 统计量。使用其右尾置换分布检验整体双侧变化。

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

### 解释

置换检验支持联合向量在 ON/OFF 条件间发生变化。各路径的方向、幅度和校正证据见 Round 4 路径报告。

**与 WEiDA 的对应**

两项研究均观察到神经调控条件相关的脑状态转换重组。WEiDA 主要定位了特定路径，本研究则获得了多维整体转移组织变化的统计证据。

---

## 六、结论五｜M4 的维持、进入和退出表现出方向性重组

### 方法与公式

当前帧是 M4 时，可以问两个不同的问题。第一个是下一帧有多大概率仍是 M4，第二个是已经离开 M4 时有多大概率去了 M1。两者的分母不同。

$$
P_{44}=\frac{N_{44}}{N_{41}+N_{42}+N_{43}+N_{44}}
$$

**符号**　$`N_{4j}`$ 是当前帧为 M4、下一帧为状态 $`j`$ 的次数。$`P_{44}`$ 是下一帧仍为 M4 的概率，离开 M4 的概率为 $`1-P_{44}`$。

$$
P_{41}^{\mathrm{exit}}=\frac{N_{41}}{N_{41}+N_{42}+N_{43}}
$$

**符号**　上标 $\mathrm{exit}$ 表示已经离开 M4，$P_{41}^{\mathrm{exit}}$ 是这些离开事件中下一帧为 M1 的比例。

$
P_{i4}=\frac{N_{i4}}{\sum_{j=1}^{4}N_{ij}},
\quad i\in\{1,2,3\},
\qquad P_{\mathrm{leave},4}=1-P_{44}.
$

进入 M4 的三条路径各自以 M1、M2、M3 的全部有效来源邻对为分母；离开概率与 M4 自循环概率严格互补。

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

### 解释

M4 自循环下降与连续驻留缩短来自同一标签序列。自循环与总离开概率在数学上互补。退出后最常见的组均值去向从 OFF 的 M2 变为 ON 的 M1。完整行分母和退出条件分母各有一个 36 项路径家族，两家族均无 BH 或 Holm 通过项。进入和退出方向保留为候选线索。 [M4 动力学与配对效应](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/58bb1ad27964150cfa5765018967f4604804222f/BOLD_Microstate_Behavior_ON_OFF/round5/reports/Round5_M4_Mechanistic_Report.md)

---

## 七、结论六｜M4 占用率降低主要由连续驻留时间缩短构成

### 方法与公式

占用率是该状态帧数占全部有效帧的比例，出现率是该状态的连续段数除以总有效时间。把时间都换算成秒，就能区分某种状态是每次停留变短，还是出现次数变少。

$$
C_k=\frac{F_k}{F}=D_k O_k,
\qquad O_k=\frac{R_k}{F\,\mathrm{TR}}\quad(\text{段/秒})
$$

C_k`$ 为无量纲占用比例。表中按段/分钟展示出现率时，代入上式前应除以 60。

对每个人，先算 ON 与 OFF 两个条件的平均出现率和平均持续时间，再把占用率变化拆成两部分。下表的贡献是逐人计算后再取平均，换算为百分点。

$$
\begin{aligned}
\Delta C_k&=\bar O_k\,\Delta D_k+\bar D_k\,\Delta O_k,\\
\bar O_k&=\frac{O_k^{\mathrm{ON}}+O_k^{\mathrm{OFF}}}{2},
&\bar D_k&=\frac{D_k^{\mathrm{ON}}+D_k^{\mathrm{OFF}}}{2},\\
\Delta D_k&=D_k^{\mathrm{ON}}-D_k^{\mathrm{OFF}},
&\Delta O_k&=O_k^{\mathrm{ON}}-O_k^{\mathrm{OFF}}.
\end{aligned}
$$

O_k`$ 统一按段/秒计算。右侧两项分别表示持续时间与出现率的算术贡献；先逐患者分解再对 25 对求平均。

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

### 解释

本分解适用于同一冻结标签序列，反映持续时间和出现率如何共同构成占用变化。生理机制需要独立验证。 [Round 5 M4 分解](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/58bb1ad27964150cfa5765018967f4604804222f/BOLD_Microstate_Behavior_ON_OFF/round5/reports/Round5_M4_Mechanistic_Report.md)

---

## 八、结论七｜微状态整体转移差异在头动调整后仍然存在

### 方法与公式

在 25 名患者中，分别用两次扫描的平均帧间头部位移（FD）差值和标准化帧间信号变化（DVARS）差值做调整。每次只放入一种指标，估计两次扫描在该指标上没有差别时的转移变化。对单条路径和全部 12 条路径使用同一思路。

$$
\Delta P_p=\beta_0+\beta_1\cdot\Delta H_p+\varepsilon_p
$$

**符号**　对某条路径，$`\Delta P_p`$ 是患者 $`p`$ 的 ON 减 OFF 概率差，$`\Delta H_p`$ 是同一人的 FD 或 DVARS 差值。$`\beta_0`$ 是头动差为零时估计的条件差，$`\beta_1`$ 是头动项系数，$`\varepsilon_p`$ 是残差。整体模型同时估计 12 条路径。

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

从同一状态出发，四个去向的概率加起来是 1。为比较去向之间的相对比例，先给四格计数各加 0.5，再用等距对数比变换（ILR）把每一行的四个比例转成三个坐标，检验四行整体和每一行的 ON/OFF 变化。

$$
\widetilde{P}_{ij}=\frac{N_{ij}+0.5}{\sum_{k=1}^{4}N_{ik}+2}
$$

**符号**　$`N_{ij}`$ 是从状态 $`i`$ 到 $`j`$ 的次数，$`k`$ 遍历四个去向。每格加 0.5 后，一行总数增加 2，$`\widetilde{P}_{ij}`$ 是由此得到的平滑概率。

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

按 33 项人工评分重算运动总分及预设症状分项，再比较每名患者自己的 ON 和 OFF 评分。分数越高表示运动症状越重，正式量表版本待核实。

$$
I_p=S_p^{\mathrm{OFF}}-S_p^{\mathrm{ON}}
$$

**符号**　$`S_p^{\mathrm{OFF}}`$ 和 $`S_p^{\mathrm{ON}}`$ 是患者 $`p`$ 同一指标的两次评分。$`I_p`$ 是绝对改善量，单位为分，正值表示 ON 时症状得分下降。

$$
R_p=100\cdot\frac{I_p}{S_p^{\mathrm{OFF}}}
$$

**符号**　$`R_p`$ 是相对于 OFF 评分的改善率，以百分数表示，例如数值 25 表示改善 25%。该项 OFF 评分为零时，其改善率记为缺失，绝对减分仍可计算。

### 实验结果

| 指标 | OFF | ON | 平均减分 | BH5 q |
|---|---:|---:|---:|---:|
| 运动总分 | 53.32 | 32.64 | 20.68 | 0.000000103 |
| 强直 | 10.48 | 5.92 | 4.56 | 0.000000211 |
| 运动徐缓 | 24.00 | 16.00 | 8.00 | 0.00000843 |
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

每名患者贡献一个影像变化值（ON 减 OFF）和一个临床改善值。持续时间和转移概率配绝对减分，占用率配相对改善率。Spearman 检验比较两列数值的排名是否同向或反向变化，再按原先规定的比较范围做 BH 校正。

$$
\rho_s=\mathrm{corr}\left(\mathrm{rank}(\Delta X),\mathrm{rank}(Y)\right)
$$

**符号**　$`\Delta X`$ 是各患者某一影像指标的 ON 减 OFF 差值，$`Y`$ 是同一批患者逐人对应的绝对减分或改善率。$`\mathrm{rank}`$ 表示分别给两列数值排名，并列值取平均名次。$`\mathrm{corr}`$ 是两列名次的 Pearson 相关，所得 $`\rho_s`$ 就是 Spearman 相关系数。

### 实验结果

| 分析 | 校正家族 | 显著项 |
|---|---|---:|
| 持续时间变化与绝对减分 | BH20 | 0 |
| 占用率变化与改善率 | BH20 | 0 |
| 转移概率变化与绝对减分 | BH80 | 0 |
| M4 三路径联合关联 | 置换 P=0.09429 | 未显著 |
| 基线调整模型 | BH7、Holm7 | 均为 0 |

下表列出三项候选关联，同时保留每项的原始 P 和 80 项一起校正后的 q。

| 转移指标 | 临床指标 | Spearman 相关系数 | 原始 P | BH80 q |
|---|---|---:|---:|---:|
| M4→M1 | 运动总分改善 | +0.486 | 0.01383 | 0.41432 |
| M4→M4 | 运动总分改善 | −0.448 | 0.02470 | 0.41432 |
| M4→M4 | 运动徐缓改善 | −0.488 | 0.01338 | 0.41432 |

把 M4→M4、M4→M1 和 M3→M4 三条路径的概率变化同时放进线性模型，估计它们与运动总分改善量的关系。模型在这 25 人中解释了 25.9% 的改善量变异（样本内决定系数为 0.259），置换 P = 0.09429。 [Round 5 历史评分关联](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/58bb1ad27964150cfa5765018967f4604804222f/BOLD_Microstate_Behavior_ON_OFF/round5/reports/M4_Clinical_Interpretation.md)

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
| STN-DBS 使部分脑状态指标向 HC 靠近 | M4 持续时间在 ON 时向 HC 靠近 | 部分一致，指标不同 |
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
