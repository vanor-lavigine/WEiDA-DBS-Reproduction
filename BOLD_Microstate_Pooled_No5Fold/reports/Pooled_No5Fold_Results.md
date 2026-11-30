# 全队列共享模板下的 A3 结果

使用 15 次 HC、25 次 PD-ON 与 25 次 PD-OFF 扫描联合训练一套模板，再评价全部 65 次扫描。所有接受评估的受试者及扫描均进入模板训练。这是同队列方法敏感性分析。图表为组层级或模板空间汇总，原始 210 TR 时间轴的序列及个体特征留在本地。 [非五折方法](Pooled_No5Fold_Methods.md) · [冻结五折总报告](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/0504f7e844b22db1bf0ea565b902a9b732013abb/BOLD_Microstate_Behavior_ON_OFF/round5/reports/Round1_Round5_BOLD_Microstate_Summary.md)

## Round 1 四态持续时间、占用率和出现率

在每次扫描计算三类指标，比较 OFF 与 HC 的组均值及同一患者的 ON−OFF 配对差。

$$D_k=\tau F_k/R_k,\qquad C_k=F_k/F,\qquad O_k=R_k/(\tau F),\qquad \Delta X_k=\overline{X}_{A,k}-\overline{X}_{B,k}.$$

有效帧数为 $F$，状态帧数为 $F_k$，状态连续段数为 $R_k$。出现率结果换算为每有效分钟。均值列按对比组顺序排列，区间对应自然单位均值差，标准化效应沿用各分析的 Hedges g 类型。V4 的 Coverage 先检查组成父检验。OFF−HC 的 Coverage 和 Occurrence 按冻结定义与 ON−HC 共用 BH8。

| 指标 | 对比 | 均值 A / B | 差值与 95% CI | 标准化效应 | 原始 P | BH q（槽） |
| --- | --- | --- | --- | --- | --- | --- |
| Duration M1 | OFF-HC（独立组） | 7.86 / 8.77 | −0.91 秒 [−2.48, 0.62] | −0.376 | 0.111173 | 0.222211（4） |
| Duration M2 | OFF-HC（独立组） | 9.65 / 7.98 | +1.67 秒 [−0.39, 3.80] | +0.465 | 0.166658 | 0.222211（4） |
| Duration M3 | OFF-HC（独立组） | 6.93 / 7.66 | −0.72 秒 [−1.96, 0.57] | −0.346 | 0.251833 | 0.251833（4） |
| Duration M4 | OFF-HC（独立组） | 12.12 / 7.50 | +4.63 秒 [2.57, 6.78] | +1.137 | 0.000761032 | 0.00304413（4） |
| Coverage M1 | OFF-HC（独立组） | 18.17 / 29.13 | −10.96 百分点 [−17.44, −4.18] | −1.106 | 0.00592426 | 0.015798（8） |
| Coverage M2 | OFF-HC（独立组） | 27.85 / 23.52 | +4.33 百分点 [−3.37, 12.05] | +0.331 | 0.298302 | 0.340917（8） |
| Coverage M3 | OFF-HC（独立组） | 15.80 / 23.90 | −8.09 百分点 [−13.03, −2.99] | −0.963 | 0.00175422 | 0.00701686（8） |
| Coverage M4 | OFF-HC（独立组） | 38.17 / 23.45 | +14.73 百分点 [7.21, 22.16] | +1.004 | 0.000642014 | 0.00513611（8） |
| Occurrence M1 | OFF-HC（独立组） | 1.39 / 2.07 | −0.68 段/有效分钟 [−1.09, −0.25] | −1.116 | 0.00561804 | 0.0224722（8） |
| Occurrence M2 | OFF-HC（独立组） | 1.70 / 1.76 | −0.06 段/有效分钟 [−0.36, 0.24] | −0.129 | 0.696633 | 0.888904（8） |
| Occurrence M3 | OFF-HC（独立组） | 1.34 / 1.86 | −0.52 段/有效分钟 [−0.81, −0.23] | −1.118 | 0.000928516 | 0.00742812（8） |
| Occurrence M4 | OFF-HC（独立组） | 1.90 / 1.88 | +0.02 段/有效分钟 [−0.27, 0.32] | +0.041 | 0.888904 | 0.888904（8） |
| Duration M1 | ON-OFF（同人配对） | 7.93 / 7.86 | +0.07 秒 [−0.97, 1.12] | +0.026 | 0.893908 | 0.893908（4） |
| Duration M2 | ON-OFF（同人配对） | 7.93 / 9.65 | −1.71 秒 [−3.19, −0.34] | −0.443 | 0.0314432 | 0.0628863（4） |
| Duration M3 | ON-OFF（同人配对） | 7.71 / 6.93 | +0.77 秒 [−0.30, 1.89] | +0.271 | 0.174984 | 0.233312（4） |
| Duration M4 | ON-OFF（同人配对） | 8.79 / 12.12 | −3.33 秒 [−5.22, −1.53] | −0.667 | 0.00211347 | 0.00845389（4） |
| Coverage M1 | ON-OFF（同人配对） | 24.89 / 18.17 | +6.72 百分点 [3.06, 10.42] | +0.679 | 0.0018057 | 0.00722281（4） |
| Coverage M2 | ON-OFF（同人配对） | 25.05 / 27.85 | −2.80 百分点 [−8.30, 2.52] | −0.193 | 0.329685 | 0.329685（4） |
| Coverage M3 | ON-OFF（同人配对） | 20.57 / 15.80 | +4.76 百分点 [0.01, 10.08] | +0.353 | 0.0806607 | 0.107548（4） |
| Coverage M4 | ON-OFF（同人配对） | 29.49 / 38.17 | −8.68 百分点 [−14.53, −3.02] | −0.553 | 0.00870942 | 0.0174188（4） |
| Occurrence M1 | ON-OFF（同人配对） | 1.87 / 1.39 | +0.48 段/有效分钟 [0.25, 0.70] | +0.777 | 0.000513137 | 0.00205255（4） |
| Occurrence M2 | ON-OFF（同人配对） | 1.89 / 1.70 | +0.19 段/有效分钟 [−0.10, 0.47] | +0.245 | 0.218362 | 0.436725（4） |
| Occurrence M3 | ON-OFF（同人配对） | 1.48 / 1.34 | +0.14 段/有效分钟 [−0.12, 0.41] | +0.191 | 0.332757 | 0.443676（4） |
| Occurrence M4 | ON-OFF（同人配对） | 1.93 / 1.90 | +0.03 段/有效分钟 [−0.30, 0.33] | +0.032 | 0.657069 | 0.657069（4） |

固定 FD 质控窗内 M4 OFF−HC 的差值为 +4.10 秒，95% CI [2.05, 6.28]，q=0.0101899。共同窗的时长结果中，M4 OFF−HC 通过、M2 ON−OFF 未通过、M4 ON−OFF 通过各自的 BH4。FD 协变量调整置换、聚类 CR1 和四态质控窗结果分别保留。 [V4 全家族](../results/Scalar_Group_Comparisons.csv) · [单独 BH4 / FD 删帧](../results/OFF_HC_Scalar_Comparisons.csv) · [图 3](../figures/Figure_03_Duration_Conditions_and_Contrasts.png)

用冻结条目分别计算 OFF−ON 运动减分，并用 Spearman 检验持续时间 ON−OFF 与减分之间的相关。

$$I_{p,e}=S^{OFF}_{p,e}-S^{ON}_{p,e},\qquad \rho_{k,e}=\mathrm{corr}(\mathrm{rank}(\Delta D_{p,k}),\mathrm{rank}(I_{p,e})).$$

| 历史评分 | OFF 均值 | ON 均值 | 改善（分） | 95% CI | P | BH5 q |
| --- | --- | --- | --- | --- | --- | --- |
| total | 53.32 | 32.64 | 20.68 | [15.92, 25.60] | 2.068e-08 | 1.034e-07 |
| rigidity | 10.48 | 5.92 | 4.56 | [3.40, 5.76] | 8.41905e-08 | 2.10476e-07 |
| bradykinesia | 24.00 | 16.00 | 8.00 | [5.44, 10.68] | 5.05901e-06 | 8.43168e-06 |
| tremor | 6.84 | 1.04 | 5.80 | [3.60, 8.20] | 0.000188984 | 0.00023623 |
| gait_balance | 5.28 | 4.32 | 0.96 | [0.52, 1.44] | 0.00106678 | 0.00106678 |

持续时间临床关联 BH20 通过 0/20，最小校正值 0.713817。敏感性家族各自校正，date_verified 0/20，最小校正值 0.830827、fd_censor_s1 0/20，最小校正值 0.70452。历史评分归属于既有患者与 DBS 条件，评分与扫描的同步性仍待验证。 [持续时间临床关联](../results/round1/Duration_Motor_Associations.csv) · [日期与 FD 敏感性](../results/round1/Association_Sensitivities.csv)

## Round 2 M2/M4 配对方向和 M4 健康参照

用 15 名 HC 的 M4 算术均值为参照，求每一名患者两次扫描到参照的绝对距离，并联合重采样 HC 和患者对。

$$h=\bar D^{HC}_4,\quad d^{OFF}_p=|D^{OFF}_{4,p}-h|,\quad d^{ON}_p=|D^{ON}_{4,p}-h|,\quad \Delta d_p=d^{OFF}_p-d^{ON}_p.$$

| 状态 | ON 缩短 | 持平 | ON 延长 | ON−OFF 均值（秒） |
| --- | --- | --- | --- | --- |
| M2 | 14 | 0 | 11 | −1.71 |
| M4 | 17 | 0 | 8 | −3.33 |

HC 中心 7.50 秒。OFF 和 ON 的平均个体距离分别为 4.99 和 2.06 秒。平均距离减少 2.93 秒（95% CI [1.11, 4.76]），18/25 名患者靠近，0 名持平，7 名远离。共有 9/25 人在 ON 时 M2 与 M4 均缩短。距离变化在个体之间存在差异。 [HC 参照全表](../results/round2/M4_HC_Reference_Summary.csv) · [M2/M4 联合方向](../results/round2/M2_M4_Response_Patterns.csv) · [临床反应分布](../results/round2/Clinical_Response_Profile.csv) · [改善构成](../results/round2/Clinical_Improvement_Composition.csv) · [图 4](../figures/Figure_04_M4_HC_Distance.png)

## Round 3 Coverage 与运动改善率

每一态的占用率差与冻结改善率作双侧 Spearman 相关，OFF 评分为零时只从改善率相关排除。

$$\Delta C_{p,k}=C_{p,k}^{ON}-C_{p,k}^{OFF},\qquad I^{rate}_{p,e}=(S^{OFF}_{p,e}-S^{ON}_{p,e})/S^{OFF}_{p,e},\qquad \rho=\rho_S(\Delta C_{p,k},I^{rate}_{p,e}).$$

| 历史评分 | 可估计改善率 | OFF 为零 | 可估计绝对改善 |
| --- | --- | --- | --- |
| total | 25 | 0 | 25 |
| rigidity | 25 | 0 | 25 |
| bradykinesia | 25 | 0 | 25 |
| tremor | 19 | 6 | 25 |
| gait_balance | 25 | 0 | 25 |

M4 占用率平均改变 −8.68 个百分点。改善率 BH20 通过 0/20，最小校正值 0.959253，同样本绝对改善 BH20 通过 0/20，最小校正值 0.891081，可比较的 20 个关联中 17 个同向。两种评分变化定义须分别解释。 [四态占用率](../results/round3/Coverage_Change_Summary.csv) · [改善率关联](../results/round3/Coverage_Clinical_Rate_Associations.csv) · [同样本绝对改善](../results/round3/Coverage_Clinical_Absolute_Associations.csv)

## Round 4 逐扫描转移矩阵、路径与历史评分

用共同有效窗的相邻帧计数，各自比较含自环与仅退出两种分母下的三组对比。

$$P_{ij}={N_{ij}}/{\sum_kN_{ik}},\qquad P^{exit}_{ij}={N_{ij}}/{\sum_{k\ne i}N_{ik}}\quad(i\ne j).$$

每种分母都校正 12 条非对角路径 × 3 个对比。结果为 WEiDA BH36 1/36、Holm36 1/36，ExitConditional BH36 0/36、Holm36 0/36。WEiDA M4→M1 OFF-HC −4.96 个百分点，95% CI [−7.95, −1.70]，BH36 q=0.0496009，Holm36 P=0.0496009。含自环转移与历史 5 项绝对改善的 Spearman 家族通过 0/80，最小校正值 0.432231。自环作为各组描述并在 M4 分解列出区间。路径级证据取决于对比和归一化分母。 [完整含自环矩阵](../results/round4/Transition_Probability_WEiDA.csv) · [退出条件矩阵](../results/round4/Transition_Probability_ExitConditional.csv) · [全部对比](../results/round4/Transition_Group_Comparisons.csv) · [转移临床关联](../results/round4/Transition_Clinical_Associations.csv) · [图 5](../figures/Figure_05_Transition_Matrices.png)

## Round 5 整体转移、M4 动力学与临床模型

对 25 名患者的 12 条非对角路径计算 ON−OFF 向量，用整人向量符号置换和固定收缩协方差作 Wald 检验。

$$W_\gamma=n\bar{\boldsymbol d}^{\top}\Sigma_\gamma^{-1}\bar{\boldsymbol d},\quad \Sigma_\gamma=(1-\gamma)\Sigma+\gamma\,\mathrm{tr}(\Sigma)I/12,\quad p=(b+1)/(B+1).$$

预设收缩 0.10 的 $W$ 为 26.09，P=0.162684。原坐标的差值范数为 0.0787（95% CI [0.0587, 0.1485]），标准化距离 1.022（95% CI [0.985, 2.213]）。固定收缩网格给出以下结果。

| 收缩 | Wald W | 原始 P |
| --- | --- | --- |
| 0.00 | 38.14 | 0.151785 |
| 0.05 | 30.55 | 0.152585 |
| 0.10 | 26.09 | 0.162684 |
| 0.20 | 21.10 | 0.184082 |

主检验未通过预设阈值。整体检验依赖 12 个分量的联合方向、幅度和协方差。 [逐坐标及区间](../results/round5/Omnibus_Transition_Vector.csv) · [固定收缩敏感性](../results/round5/Omnibus_Transition_Sensitivity.csv) · [图 6](../figures/Figure_06_Transition_Omnibus_Vector.png)

按每行平滑计数，使用固定 Helmert 基将四部分转为三个 ILR 坐标，再检验四行合并及各行的配对向量。

$$\widetilde P_{ij}=(N_{ij}+0.5)/(\sum_j N_{ij}+2),\qquad \operatorname{ilr}(\widetilde{\boldsymbol P}_i)=H^\top\log\widetilde{\boldsymbol P}_i.$$

| 范围 | Wald W | 原始 P | BH5 q | Holm5 P |
| --- | --- | --- | --- | --- |
| all_rows | 27.44 | 0.138886 | 0.231477 | 0.511549 |
| M1 | 0.66 | 0.885611 | 0.885611 | 0.893111 |
| M2 | 2.83 | 0.446555 | 0.558194 | 0.893111 |
| M3 | 6.47 | 0.127887 | 0.231477 | 0.511549 |
| M4 | 13.91 | 0.00729927 | 0.0364964 | 0.0364964 |

1/5 个组成检验通过 BH5，1/5 个通过 Holm5。组成分析涵盖每行四部分的相对比例，包括自环和零计数平滑，因此与原始 12 条非对角路径的 P0 检验涵盖的量不同。 [ILR 全表](../results/round5/Transition_ILR_Results.csv) · [个体均值、Jeffreys 和 Aitchison 中心](../results/round5/Transition_ILR_Sensitivity.csv)

在预设敏感性中分别以配对 FD、标准 DVARS 的差为协变量，报告固定质量窗和可核实扫描顺序的子集。

$$\boldsymbol d_p=\boldsymbol\alpha+\boldsymbol\beta\,\Delta m_p+\boldsymbol\varepsilon_p,\quad m\in\{\mathrm{FD},\mathrm{stdDVARS}\}.$$

| 协变量 | 端点 | 参数 | 估计 | 95% CI | P | BH8 q | Holm8 P |
| --- | --- | --- | --- | --- | --- | --- | --- |
| FD | omnibus_12 | adjusted_intercept | +0.0838 | [0.0665, 0.1521] | 0.0775922 | 0.124148 | 0.310369 |
| FD | omnibus_12 | covariate_association | +0.0625 | [0.0610, 0.1651] | 0.159684 | 0.182496 | 0.471253 |
| FD | P41 | adjusted_intercept | +0.0653 | [0.0201, 0.1076] | 0.00959904 | 0.0223978 | 0.0671933 |
| FD | P44 | adjusted_intercept | −0.0648 | [−0.1110, −0.0174] | 0.0107989 | 0.0223978 | 0.0671933 |
| std_DVARS | omnibus_12 | adjusted_intercept | +0.0757 | [0.0591, 0.1430] | 0.157084 | 0.182496 | 0.471253 |
| std_DVARS | omnibus_12 | covariate_association | +0.0766 | [0.0645, 0.1989] | 0.279172 | 0.279172 | 0.471253 |
| std_DVARS | P41 | adjusted_intercept | +0.0555 | [0.0153, 0.0969] | 0.0111989 | 0.0223978 | 0.0671933 |
| std_DVARS | P44 | adjusted_intercept | −0.0644 | [−0.1055, −0.0239] | 0.00289971 | 0.0223978 | 0.0231977 |

两个协变量校正的 12 维截距中，0/2 个通过运动敏感性 BH8。顺序核实子集 24 对均为 ON 在先，向量范数 0.0797。已知扫描间隔平均 1.83 小时。原有设计中刺激条件与已核实扫描顺序共线，顺序子集反映限制样本后的描述性变化，刺激与顺序的独立影响不可估计。 [FD/DVARS 全表](../results/round5/Transition_Motion_Sensitivity.csv) · [扫描顺序与间隔](../results/round5/Transition_Order_Sensitivity.csv)

按原定义分解 M4 的持续时间、占用率、出现率，以及自环、进入、退出和退出后去向。

$$\Delta C=\frac{O^{ON}+O^{OFF}}2\Delta D+\frac{D^{ON}+D^{OFF}}2\Delta O,\quad P_{\mathrm{exit}}=1-P_{44},\quad P^{exit}_{4j}=\frac{P_{4j}}{1-P_{44}}.$$

| M4 指标 | 单位 | ON−OFF 均值差 | 95% CI | 引用 Round 4 q |
| --- | --- | --- | --- | --- |
| duration_seconds | seconds | −3.329 | [−5.233, −1.528] | NA |
| coverage | 百分点 | −8.683 | [−14.458, −2.971] | NA |
| occurrence_per_minute | runs_per_valid_minute | +0.027 | [−0.291, 0.331] | NA |
| P44 | 百分点 | −6.006 | [−10.165, −1.960] | NA |
| exit_rate | 百分点 | +6.006 | [1.960, 10.165] | NA |
| pooled_entry | 百分点 | −1.825 | [−4.273, 0.457] | NA |
| P41 | 百分点 | +5.823 | [1.965, 9.725] | 0.0834347 |
| P42 | 百分点 | −0.555 | [−3.398, 2.342] | 0.786736 |
| P43 | 百分点 | +0.739 | [−1.957, 3.303] | 0.734764 |
| P41_exit | 百分点 | +12.556 | [1.647, 23.893] | 0.197517 |
| P42_exit | 百分点 | −9.914 | [−19.538, −0.755] | 0.217971 |
| P43_exit | 百分点 | −2.642 | [−12.481, 6.530] | 0.82941 |
| P14 | 百分点 | −1.628 | [−5.292, 1.865] | 0.690458 |
| P24 | 百分点 | +0.620 | [−2.738, 3.874] | 0.786736 |
| P34 | 百分点 | −3.264 | [−8.087, 1.581] | 0.506978 |
| enter_count | transitions | +0.040 | [−2.200, 2.120] | NA |
| exit_count | transitions | +0.080 | [−2.200, 2.240] | NA |
| episode_count | runs | +0.160 | [−2.120, 2.280] | NA |
| coverage_duration_component | 百分点 | −11.023 | [−17.528, −4.950] | NA |
| coverage_occurrence_component | 百分点 | +2.339 | [−2.779, 7.635] | NA |

覆盖率的对称分解在每名患者先计算两个乘积项，再对配对样本取均值。两项共同表征覆盖率差，单位换算使用每有效秒出现率。自环和区间可描述变化方向，逐路径家族校正依据 Round 4。 [组均值](../results/round5/M4_Dynamics_Decomposition.csv) · [配对分解](../results/round5/M4_Dynamics_Paired_Effects.csv) · [三组进入退出对比](../results/round5/M4_Entry_Exit_Analysis.csv)

把 M4 的 P44、P41 和 P34 变化同时回归历史运动总分绝对改善，并按冻结模型另以 ON 总分为因变量调整 OFF 基线。

$$I_p=\alpha+\beta_{44}\Delta P_{44,p}+\beta_{41}\Delta P_{41,p}+\beta_{34}\Delta P_{34,p}+\epsilon_p,\quad S^{ON}_p=\alpha+\eta S^{OFF}_p+\boldsymbol\beta^\top\Delta\boldsymbol P_p+\epsilon_p.$$

三路径联合模型 $R^2=0.321$，95% CI [0.069, 0.732]，整人结局置换 P=0.039696。调整基线后 0/7 个项通过 BH7。该模型为既往评分的探索性队列内分析，评分和影像的同期对应仍待核实。

| 模型 | 待检项 | 估计 | 95% CI | P | BH7 q | Holm7 P |
| --- | --- | --- | --- | --- | --- | --- |
| single_delta_P44 | delta_P44 | +0.2122 | [−0.3585, 0.7828] | 0.448842 | 0.664448 | 1 |
| single_delta_P41 | delta_P41 | −0.3243 | [−0.9425, 0.2940] | 0.288466 | 0.664448 | 1 |
| single_delta_P34 | delta_P34 | −0.1618 | [−0.4932, 0.1695] | 0.322107 | 0.664448 | 1 |
| joint_three_M4_paths | delta_P44 | +0.0274 | [−1.0450, 1.0998] | 0.958005 | 0.958005 | 1 |
| joint_three_M4_paths | delta_P41 | −0.3282 | [−1.5122, 0.8558] | 0.569527 | 0.664448 | 1 |
| joint_three_M4_paths | delta_P34 | −0.1799 | [−0.5685, 0.2087] | 0.345822 | 0.664448 | 1 |
| joint_three_M4_paths | all_three_paths_block | +0.1095 | [0.0281, 0.5033] | 0.501383 | 0.664448 | 1 |

[联合模型](../results/round5/M4_Joint_Response_Analysis.csv) · [基线调整](../results/round5/M4_Baseline_Adjusted_Models.csv) · [图 7](../figures/Figure_07_Clinical_Associations.png)

## 功能网络空间注释

复用 V7 的 AAL78–Yeo7 体素比例矩阵，把每个 ROI 的绝对与平方权重分别分配到网络。

$$w_n^{(p)}=\sum_{r=1}^{78}a_{rn}|T_r|^p,\quad s_n^{(p)}=w_n^{(p)}/\sum_{r=1}^{78}|T_r|^p,\quad p\in\{1,2\}.$$

| 状态 | 对折 0 的空间 \|r\| | 双向差值 | 门槛 | 对折 0 的 Yeo7 r | 对各折的 Yeo7 r 范围 | 折 0 主要 ROI | 非五折主要 ROI | 非五折网络占比前两位 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| M1 | 0.9942 | 0.5270 | 通过 | 0.9990 | 0.9786–0.9994 | Occipital_Sup_L、Lingual_R、Occipital_Sup_R | Lingual_R、Lingual_L、Occipital_Sup_R | Visual 39.6%、Default 18.2% |
| M2 | 0.9988 | 0.4119 | 通过 | 0.9999 | 0.9817–0.9999 | Frontal_Med_Orb_L、Cingulum_Post_L、Frontal_Inf_Oper_R | Frontal_Med_Orb_L、Cingulum_Post_L、Frontal_Inf_Oper_R | Default 33.0%、Ventral Attention 14.8% |
| M3 | 0.9954 | 0.7629 | 通过 | 0.9887 | 0.7016–0.9887 | Frontal_Mid_L、Frontal_Sup_R、Frontal_Sup_L | Frontal_Mid_L、Frontal_Sup_R、Frontal_Mid_R | Default 24.6%、Frontoparietal 15.8% |
| M4 | 0.9984 | 0.4116 | 通过 | 0.9993 | 0.9233–0.9993 | Angular_L、Frontal_Sup_Medial_L、Postcentral_R | Angular_L、Frontal_Sup_Medial_L、Postcentral_R | Default 31.1%、Somatomotor 18.1% |

Yeo7 r 使用 Yeo 覆盖皮层内的平方权重组分。网络占比前两位按该覆盖域排序，跨模板比较同时保留全模板占比、未映射皮层和原各折范围。空间相关与网络权重均为描述性注释。 [逐 ROI 及网络表](../results/Pooled_Network_Annotation.csv) · [网络跨方法对照](../results/Pooled_Network_Profile_Comparison.csv) · [逐折空间相关](../results/Pooled_Template_Spatial_Comparison.csv) · [图 1](../figures/Figure_01_Template_Spatial_Comparison.png) · [图 2](../figures/Figure_02_Yeo7_Network_Profile.png)
