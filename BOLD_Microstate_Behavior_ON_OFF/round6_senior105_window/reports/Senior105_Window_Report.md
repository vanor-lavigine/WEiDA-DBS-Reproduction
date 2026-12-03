# 师姐 105 中间区间的 BOLD 微状态复跑结果

使用工作表中 65 条原始帧区间，从 105 的 ROI 时序重新选峰、训练五折模板、标记每个有效时间点，再分别比较 ON−OFF 和 OFF−HC。**最稳健的原结论是 OFF 患者的 M4 驻留长于 HC。原报告中的 ON 时 M2、M4 显著缩短，在新的主窗口保留了方向，两项均未通过四态 BH 校正。**

| 关键结果 | 原冻结主窗 | Excel 全窗重新训练 | Excel 全窗再删头动帧 |
| --- | --- | --- | --- |
| OFF-HC M4 | +4.31 秒，q=0.0001194 | +3.97 秒，q=0.0005754 | +3.46 秒，q=0.01466 |
| ON-OFF M2 | -2.23 秒，q=0.04375 | -2.21 秒，q=0.05485 | -2.28 秒，q=0.02139 |
| ON-OFF M4 | -3.07 秒，q=0.006415 | -2.60 秒，q=0.05485 | -2.87 秒，q=0.02139 |
| ON–OFF 整体转移 | P=0.0018 | P=0.0221 | P=0.1936 |

旧结果和新结果来自同一批人。前三行的 q 是对同一对比四个状态一起作的 BH4。整体转移为预定 12 维整人置换检验。主窗不满足校正阈值时，敏感性结果单独解释。[新旧逐项结果](../results/Dynamics_Window_Comparison.csv) · [10 种窗口与模板对照](Boundary_Sensitivity.md)

## 1. 标注实际覆盖了什么

工作表中的每一行都与 105 归档的扫描和 MATLAB 完整驻留边界对应。原始采集为 210 帧、TR 2.1 秒，起止帧从 1 起算、含两端。3 份导出的时序从原始第 2 帧开始，已按原始帧号换算。工作表保留的是 WEiDA 标签第一次和最后一次切换之间的中间段。头动用另外的原始 FD 单独核验。

| 条件 | 扫描数 | ROI 导出帧 | Excel 帧 | 训练候选 GFP 峰 | FD 后保留帧 |
| --- | --- | --- | --- | --- | --- |
| HC | 15 | 3150 | 2968 | 589 | 2534 |
| OFF | 25 | 5249 | 4997 | 1051 | 4482 |
| ON | 25 | 5248 | 4952 | 1019 | 4216 |

原冻结 A3 共同窗共 12,574 帧，Excel 窗共 12,917 帧，交集 12,376 帧。因边界定义不同，Excel 窗加入旧窗外 541 帧，同时移除旧窗内 198 帧。每名患者 ON 和 OFF 使用同一留出折。在新窗共选出 2,659 个不同 GFP 峰，5 折各自试 50 个起点，训练时每人总权重相等。与历史同折模板匹配的 20 对绝对空间相关为 0.989–0.999。在同一 Excel 窗比较固定旧模板和重训模板时，94.46% 的帧标签一致。[输入与训练审计](Input_Window_Audit.md) · [分析方案](../ANALYSIS_PLAN.md)

## 2. 持续时间与健康参照

**OFF 与 HC。** 在 25 名 OFF 患者与 15 名 HC 中，M4 的段长差为 +3.97 秒，q=0.0005754。改变边界、模板和头动处理的 10 种分析中，M4 差值均为正并通过各自四态校正。

![OFF与HC的四态段长](../figures/Dynamics_01_OFF_HC_Duration.png)

**同一患者的 ON 与 OFF。** M2 和 M4 的新窗均值差分别为 -2.21 和 -2.60 秒，主窗 BH4 q 同为 0.05485。固定旧模板在相同 Excel 窗重解码，M2 q=0.03263，M4 q=0.006179。因此 ON–OFF 的显著性判断对模板再估计也敏感。[主窗与固定 FD 的完整四态结果](../results/Dynamics_Duration_ONOFF.csv)

![ON与OFF患者配对时长](../figures/Dynamics_02_ON_OFF_Duration.png)

**个体与 HC 的距离。** 主窗的 HC M4 均值为 7.83 秒。以到该均值的绝对距离衡量，17/25 名患者在 ON 时更接近它，全组平均距离缩小 2.06 秒（95% 区间 0.38 至 3.80）。这是影像距离的描述。[完整参照结果](../results/Dynamics_M4_HC_Reference.csv)

![M4与健康参照的距离](../figures/Dynamics_03_HC_Distance.png)

## 3. 状态转移和 M4 占用

**整体。** 新主窗的联合 Wald=37.920，10,000 次置换 P=0.0221，原窗 P=0.0018。固定 FD 删帧后 P=0.1936。五种无 FD 的边界/模板设定均达到 0.05，五种加 FD 的设定均高于 0.14。结果支持描述完整标注窗中的条件差异，头动敏感性限制了其稳健性。[整体及收缩参数敏感性](../results/Dynamics_Omnibus_Transition_Sensitivity.csv)

![ON与OFF完整转移矩阵及配对差](../figures/Dynamics_04_Transitions.png)

**逐路径。** 完整分母包含留在原状态的相邻帧。主窗 M4→M1 增加 5.25 个百分点，M3→M4 减少 6.77 个百分点。采用三对比 × 12 条路径的 BH36，这个分母下 ON–OFF 有 0 条路径通过。以已经离开当前状态的次数为分母时，主窗 M3→M4 和 M4→M2 均通过 BH36（q=0.03105），FD 窗有 0 条通过。两种分母回答不同问题。[全部路径原始 P、BH、Holm](../results/Dynamics_Transition_Corrections.csv)

![M4维持进入退出及区间](../figures/Dynamics_05_M4_Paths.png)

**M4 占用。** ON 相对 OFF 改变 -8.65 个百分点（四态占用 BH4 q=0.0276）。逐人分解得到连续段长分量 -8.73 个百分点，出现率分量 +0.08 个百分点。该分解描述占用率的算术来源。[M4 分量与区间](../results/Dynamics_M4_Dynamics_Paired_Effects.csv)

![M4占用率的两个分量](../figures/Dynamics_06_Coverage_Decomposition.png)

## 4. 运动评分及其与影像的关联

五项临床评分在 ON 时均下降，五项 BH5 全部通过。33 个人工条目重算的运动总分从 OFF 53.32 到 ON 32.64，平均改善 20.68 分。更新影像窗口不会改变患者的原评分。[逐项差值与区间](../results/Behavior_Clinical_Paired.csv)

![五项运动评分配对变化](../figures/Behavior_Clinical_Paired_Changes.png)

A3 主窗的四态持续时间变化 × 五种运动改善量有 0/20 项通过 BH20，四态占用变化 × 改善率有 0/20 项通过 BH20。完整 4×4 转移 × 绝对运动改善有 0/80 项通过 BH80。既定的 OFF 患者内症状分析、日期子集、三条转移的联合模型和基线调整结果见临床分报告。[临床核查与家族全文](Behavior_Audit.md)

![四态持续时间和五项运动改善](../figures/Behavior_Duration_Motor_Associations.png)

补充的转移 × **改善率**家族中，M1→M1 自维持概率变化与震颤改善率相关（n=19，ρ=0.717，BH80 q=0.04354）。6 人的 OFF 震颤为零，改善率无定义。旧窗同一项 q=0.7175，本次 FD 窗 q=0.527，不宜视为稳定的行为关联。日期核实 22 对中有 18 人能算震颤改善率，该项 q=0.01386。[完整 480 项转移–行为结果](../results/Behavior_Transition_Motor.csv)

![M1自维持与震颤改善率在三个窗口的变化](../figures/Behavior_M1_M1_tremor_rate.png)

## 5. 功能分离与对应状态的空间离散度

将两对比四态一起作 BH8，ON 相对 OFF 的 M3 功能分离增加 0.0341（95% CI 0.0138 至 0.0576，q=0.02144），主要来自模块内连接增加。OFF 与 HC 比较，M1 和 M3 的功能分离较低。固定 FD 后仍是这三项通过 BH8。[功能分离报告](Functional_Segregation.md)

![两种窗口的八项功能分离差异](../figures/FS_Both_Contrasts.png)

M2、M3、M4 的 FS 配对变化与对应状态空间离散度的变化均负相关，两种窗口都通过各自的 BH4。该关系发生在两种影像测量之间。[四态相关、P、q 与 n](../results/FS_Dispersion_BH4.csv)

![模块内和模块间变化及离散度散点](../figures/FS_Paired_Components_Associations.png)

## 6. 放回师姐的 WEiDA 方法看

在完全相同的帧上，用师姐原生 W 序列重算，W1→W2 的 ON−OFF 变化与运动总分改善率相关（n=25，ρ=0.554，原始 P=0.004074，作者的每项影像五症状 BH5 q=0.01018）。将 20 个影像量 × 5 种症状合起来校正，该项 q=0.08147。A3 的 M4→M1 与总分改善率为 ρ=0.211、BH80 q=0.805。W 和 M 来自不同的信号与模型，编号分别保留。[同窗 WEiDA 报告](WEiDA_Comparison.md)

![WEiDA转移与原评分的关系](../figures/WEiDA_W1_W2_Clinical.png)

## 7. 一套共享模板和五折留出模板有何不同

在相同的 2,659 个峰上给全队列共同拟合一套四张模板。共享模板主窗的 ON−OFF 时长变化为 M2 -2.42 秒、M3 +1.43 秒、M4 -2.71 秒，三项均通过 BH4。留出五折主窗的这三项均未通过。两种方法在固定 FD 窗都支持 M2 和 M4 缩短，也都支持 OFF 的 M4 长于 HC。共享模板的整体转移 P 在主窗和 FD 窗分别为 0.0109 和 0.0186。共享模板使用了被评分患者本人的影像进行训练，作为方法敏感性单独解释。[共享模板对照报告与图](Pooled_Sensitivity.md) · [四态数值逐项对照](../results/Pooled_Duration_ONOFF.csv)

![共享四模板与五折留出时长对照](../figures/Pooled_Sensitivity.png)

## 8. 解释范围与复核入口

25 对中 21 对的两种条件均能核到评分与扫描日期相同，能够确认两次均属同一次访视者为 0 对。24 对扫描先 ON 后 OFF，1 对顺序未知。15 名 HC 有影像，未找到可核实的逐人运动评估。窗口改变了影像纳入的帧，无法解决顺序和访视的限制。

- [输入与帧号核对](Input_Window_Audit.md) · [标签边界与固定模板敏感性](Boundary_Sensitivity.md) · [全队列共享四模板对照](Pooled_Sensitivity.md)
- [动力学六项结论与配套图](Dynamics_Audit.md) · [ON/OFF 及 OFF/HC 临床核查](Behavior_Audit.md) · [功能分离](Functional_Segregation.md) · [同窗 WEiDA](WEiDA_Comparison.md)
- [分析方案](../ANALYSIS_PLAN.md) · [独立核验与文件清单](../results/Run_Manifest.json) · [复现入口](../scripts/run_round6.py)

在本实验目录运行 `python -B -X utf8 scripts/run_round6.py` 可重做全套计算，`python -B -X utf8 scripts/run_round6.py --verify-only` 可独立复核既有结果。个体级记录、扫描身份与完整临床散点保存在本地 Git 忽略的 private 目录。
