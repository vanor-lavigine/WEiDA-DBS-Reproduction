# 输入、数学与统计核验

**25/25 人、50/50 扫描、150,150/150,150 个扫描与脑区对组合通过。** 全部 1,250 张特征矩阵对称、对角线为 NA，顺序、上三角和下三角与原始数值相符。保留全部 3,003 对。OFF 为 4,434 个有效相邻中心对，ON 为 4,102 个。

[冻结记录](../results/Freeze.json)包含分支、Git 提交、原始输入清单摘要和配置。核对 58 个版本文件、837 个锁定文件和原流程 223 个上游输入。计算指纹为 5060f1d8caa5d3aaa2684266c8158e6d6918cfd915d9136c4b66fa2fce8e70a1。50 份归档均核验扫描级 SHA256、特征与 ROI 顺序、正则化完成标志、SE、π 和支持状态。逐帧 ξ 与原完整后验完全相同。原 HMM、状态、后验、混合模型及积分均直接复用。

## 样本支持

| 组 | 条件 | 有效扫描×脑区对 | 低支持格/225 | 非对角低支持格 | 低支持质量中位数 | 最大 SE |
| --- | --- | --- | --- | --- | --- | --- |
| MM | OFF | 700 | 159 | 150 | 2.416% | 0.002589 |
| MM | ON | 700 | 173 | 150 | 1.456% | 0.002908 |
| MO | OFF | 14000 | 159 | 150 | 2.416% | 0.003187 |
| MO | ON | 14000 | 173 | 150 | 1.456% | 0.003191 |
| OO | OFF | 60375 | 159 | 150 | 2.416% | 0.004226 |
| OO | ON | 60375 | 173 | 150 | 1.456% | 0.003623 |
| GLOBAL | OFF | 75075 | 159 | 150 | 2.416% | 0.004226 |
| GLOBAL | ON | 75075 | 173 | 150 | 1.456% | 0.003623 |

W 或 Kish 小于 10 沿用原模型低支持标记。相同扫描的分组共享同一九格，表内各组的低支持格数不可相加。最大积分 SE 为 0.004226 nat，最小协方差特征值 0.00026758，最大条件数 20729.65。四次独立扰乱估计的 SE 衡量积分精度，患者抽样误差另由配对 bootstrap 给出。临床表中 date_verified 为真的有 22 人，strict_both_same_day 为真的有 21 人。各分析均为原有 25 人。

## 一致性

检验 GLOBAL 加权均值、总互信息重构、条件信息和及状态格关系。I(S; S′) 等于 R→R、R→U_S、U_S→R、U_S→U_S 四项之和，同一扫描的空间差应为零。MI 与原子的容差为 10⁻¹⁰ nat。逐对后验质量与边缘沿用 10⁻⁸ 容差。时间索引和硬标签要求完全一致。

| 检查 | 最大绝对误差 |
| --- | --- |
| xi_mass | 1.82e-12 |
| xi_source | 3.54e-12 |
| xi_target | 3.54e-12 |
| clinical_changes | 0 |
| clinical_scores | 0 |
| historical_endpoints | 0 |
| TR | 0 |
| labels | 0 |
| W | 8.53e-14 |
| F | 4.44e-16 |
| xi_full | 0 |
| center_rows | 0 |
| xi_pi | 4.44e-16 |
| upper | 0 |
| lower | 0 |
| pi | 0 |
| low_mass | 0 |
| state_MI_shared | 5.05e-29 |
| atoms_total | 1.07e-14 |
| state_lattice | 5.63e-14 |
| cmi_total | 4.44e-16 |
| original_scan_means | 0 |
| frequency_change | 0 |
| delta_F32 | 0 |
| global_weighted | 4.45e-14 |
| A_equal | 6.45e-14 |
| Specific_four | 2.41e-15 |
| cmi_network | 6.59e-14 |
| paired_original | 0 |
| original_MI | 0 |
| original_atoms | 0 |
| original_MI_delta | 0 |
| original_atom_delta | 0 |
| original_atom_sd | 0 |
| original_atom_median | 0 |

## 代数依赖与检验家族

ΔMM、ΔMO、ΔOO、ΔGLOBAL 的 25×16 变化矩阵数值秩均为 12。四类空间对比的秩均为 11，阈值 10⁻¹⁰。各组均有下列两组三元关系，等式按同一容差判定。

- R→U_V = U_S→R = −U_S→U_V
- R→U_S = U_V→R = −U_V→U_S

MMI 的最小值选择产生这些数据内的代数依赖。四个状态格原子的空间差之和还受共同状态 MI 约束。保留全部 16 项的预定校正范围。相关矩阵同时给出 Pearson 和 Spearman，下方链接包括逐项残差及奇异值范围。

[16×16 Pearson 矩阵](../results/Network_Atom_Correlations.csv) · [双相关矩阵长表](../results/Network_Atom_Dependence.csv) · [相同和相反组合](../results/Network_Atom_Identities.csv) · [矩阵秩](../results/Network_Atom_Rank.csv)

## 置换、bootstrap 和复现

独立核验 144 个配对检验和 544 个相关检验。按符号和的绝对值复算学生化检验，按中心化平均秩内积复算相关置换，按重抽患者频数构造经验秩复算 bootstrap。两类置换 p 和 Holm 校正的最大差均为 0。历史 32 项临床关联按旧种子及次数全部复现。无常量检验或无效 bootstrap 重复。首次复核发现 3 项留一同向率受零秩相关的舍入残差影响，已将绝对值低于 10⁻¹⁴ 的数值相关按精确零判断，全部留一结果与独立计算一致。原始 MI 和 ΦID 的符号和数值均保留。

空间参照从 52,360 种组合抽取 10,000 个独特集合。节点求和与直接划分的均值最大偏差为 6e-15 nat。独立抽查 8 组全部效应和相关，最大偏差为 4.75e-14。

相邻三帧窗口共享两个 TR，ξ 还使用整段扫描的观测。状态与 V 共享 BOLD 输入。原三帧 K=3 跨初始化 ARI 中位数为 0.153，范围 0.062–0.255。结论限定于 seed 260812 的冻结状态。332/450 个状态格支持不足，其中包括全部 300 个非对角格。低支持格的扫描概率质量中位数为 1.77%，最高为 20.00%。原表中 21/25 人满足双条件严格同日标记，保留全部配对。结果描述同队列统计关联，因果方向和队列外复现仍待检验。

[核验明细](../results/Network_QC.json) · [条件信息数值误差](../results/Conditional_MI_Numerics.csv) · [返回主报告](MotorNetwork_PhiID_Main_Report.md)
