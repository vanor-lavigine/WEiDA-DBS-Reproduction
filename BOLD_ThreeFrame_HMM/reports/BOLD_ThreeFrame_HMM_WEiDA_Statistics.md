# 三帧 BOLD-HMM 按 WEiDA 统计方法复算

沿用同一 K4 拟合、原时钟、FO、驻留和转移估计。主对比为 ON−OFF 和 OFF−HC，补列 ON−HC。按 Ye 等正文采用正态性分流；具体实施沿用项目既有 WEiDA 复现函数（Shapiro–Wilk 阈值 0.05，独立样本 Student t 或 Mann–Whitney，配对 t 或 Wilcoxon）。作者公开的 t 检验代码为示例，正式分析中具体正态判定细节未公开。

## 状态指标与组间转移

每个对比内 FO、驻留各做 BH4。下表为各家族的最小 q。

| contrast | Dwell_s | FO |
|---|---|---|
| OFF-HC | 0.183 | 0.03483 |
| ON-HC | 0.7559 | 0.2775 |
| ON-OFF | 0.8813 | 0.4533 |

通过 BH4 的状态指标：

| contrast | metric | state | test | mean_a | mean_b | mean_difference | raw_p | q_bh4 |
|---|---|---|---|---|---|---|---|---|
| OFF-HC | FO | 3 | student_t | 0.3369 | 0.5764 | -0.2394 | 0.008708 | 0.03483 |

筛选后名义 p<0.05 的转移（均值差为概率单位）：

| mode | source | target | contrast | mean_difference | raw_p |
|---|---|---|---|---|---|
| soft | 1 | 3 | OFF-HC | -0.1328 | 0.04141 |
| soft | 3 | 2 | OFF-HC | 0.04996 | 0.04141 |

只在同一对比中选择起点或终点涉及 FO q<0.05 状态的非自路径，报告双侧名义 p。实际入选 6 个对比×路径，分别保留软、硬转移。全部结果见[状态检验](../results/weida_statistics/Group_State_BH4.csv)和[筛选后转移](../results/weida_statistics/FO_Screened_Transitions.csv)。

## 患者级临床相关

仿照补表 S4，对 4 个 FO、4 个驻留时间、12 条非自转移分别固定一个影像指标，以 ON−OFF 变化对五个 OFF−ON 评分改善做双侧 Spearman，按这五个终点做 BH5。组间 FO 筛选用于组间转移比较，临床表保留全部非自路径。HMM 主转移为 ξ 软转移，Viterbi 硬转移作敏感性。作者公开代码在 tTIS 示例中展示逐路径 BH5；这里对 DBS 的 HMM 指标应用相同校正方向。量表采用本队列冻结的 33 项总分及步态平衡、强直、震颤、运动迟缓，结果仅反映该队列。BH5 控制单个影像指标内的五个终点，未控制跨路径、跨状态或两种解码的整体错误率。

通过逐指标 BH5 的项目如下。若表内无数据行，表示无项目通过。

| metric | label | mode | endpoint | n | rho | p | q_bh5 |
|---|---|---|---|---|---|---|---|

[逐项完整临床结果](../results/weida_statistics/Clinical_BH5.csv) · [原三帧主分析](BOLD_ThreeFrame_HMM_Main_Report.md) · [WEiDA 原文及补充材料](https://doi.org/10.1038/s41531-026-01354-3) · [作者临床示例](https://github.com/chenfei-ye/WEIDA-DBS/blob/main/dynamic_features.py)

验证了 25 对扫描与评分身份、每个家族的五个校正值，以及 120 个软硬非自路径相关的 n、ρ、原始 p 与原统计输出一致。复现命令为 `python -B weida_statistics.py`。
