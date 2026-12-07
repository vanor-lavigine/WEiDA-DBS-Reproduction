# BOLD 相位微状态的计算流程与结果

## 当前结论

使用首特征向量（B 组）和 105 标注区间重新计算后，**S3 覆盖率在 DBS-ON 时下降约 13–14 个百分点**，在两种时间解码设置下均通过四态校正。**没有同一项运动改善关联在两种设置下都通过校正**。此前 S4 自转移与步态和平衡改善的关联在截取后未复现。

## 数据和分析窗口

分析纳入 25 名 STN-DBS 患者的 ON、OFF 配对扫描和 15 名健康对照，共 65 次静息态 fMRI 扫描。使用归档的 AAL78 ROI 时序，原始 TR 为 2.1 秒。按扫描编号匹配原 WEiDA 标注给出的首末 TR，首末帧均纳入。3 次 ROI 导出缺少原始首帧，按原始时钟定位。

| 条件 | 扫描数 | 标注区间帧数 | 头动筛选后帧数 |
| --- | ---: | ---: | ---: |
| DBS-ON | 25 | 4,952 | 4,216 |
| DBS-OFF | 25 | 4,997 | 4,482 |
| 健康对照 | 15 | 2,968 | 2,534 |
| **合计** | **65** | **12,917** | **11,232** |

## 微状态计算流程

### 1. 在原始 TR 上截取每次扫描

按标注的闭区间截取每个脑区的 ROI 时序。

```math
\mathcal{T}_s=\{t\in\mathbb{Z}:a_s\le t\le b_s\}\cap\mathcal{T}^{\mathrm{available}}_s
```

$s$ 是扫描，$a_s$ 和 $b_s$ 是标注起止帧，$\mathcal{T}^{\mathrm{available}}_s$ 是实际导出的帧。

### 2. 滤波并计算每个脑区的相位

对截取后连续段的时序去线性趋势、去均值，用二阶 Butterworth 双向滤波（0.04–0.07 Hz，padlen=12），再通过 Hilbert 变换求瞬时相位。

```math
\phi_{s,i}(t)=\arg\!\left(\widetilde{x}_{s,i}(t)+\mathrm{i}\,\mathcal{H}[\widetilde{x}_{s,i}](t)\right)
```

$i$ 是脑区编号，$\widetilde{x}$ 是滤波信号，$\mathcal{H}$ 是 Hilbert 变换，$\arg$ 取解析信号的相位。相位计算完成后，在原始时钟上排除 FD > 0.50 mm 的帧及其前 1、后 2 个 TR。

### 3. 得到逐帧相位连接矩阵和首特征向量

用各脑区两两相位差的余弦构建 78×78 矩阵，再取最大特征值对应的单位特征向量作为该帧的 78 维特征。

```math
\begin{aligned}
C_{s,ij}(t)&=\cos\!\left(\phi_{s,i}(t)-\phi_{s,j}(t)\right),\\
C_s(t)\,v_s(t)&=\mu_1(t)\,v_s(t),\qquad \lVert v_s(t)\rVert_2=1.
\end{aligned}
```

$C_s(t)$ 是该帧的相位连接矩阵，$\mu_1(t)$ 是最大特征值，$v_s(t)$ 是首特征向量。特征提取参考 LEiDA，后续模板由项目的 G1 微状态算法学习。 [Cabral 等，2017](https://doi.org/10.1038/s41598-017-05425-7)

### 4. 用 G1 学习四张模板

在全部有效帧上初始化四张模板，按平方投影分配帧，再用每簇加权二阶矩的首特征向量更新模板。

```math
\begin{aligned}
w_{s,t}&=\frac{\omega_s}{T_s},\\
z_{s,t}&=\arg\max_{1\le k\le4}\left(v_s(t)^{\mathsf T}m_k\right)^2,\\
m_k&\gets\operatorname{eigvec}_{\max}\!\left(
\sum_{(s,t):\,z_{s,t}=k} w_{s,t}\,v_s(t)v_s(t)^{\mathsf T}\right).
\end{aligned}
```

$m_k$ 是第 $k$ 张单位模板，$z_{s,t}$ 是帧标签，$T_s$ 是该扫描的有效帧数。扫描权重 $\omega_s$ 对 ON、OFF 各取 0.5，对 HC 取 1，使每名参与者总权重为 1。平方投影允许特征或模板整体变号。

按帧权重抽取初始模板，固定种子 961407，运行 50 个初值。收敛的分簇再用簇内首特征向量精修。全队列 50 个初值均收敛，保留加权平方投影目标最高的一套四态模板。共享模板在读取临床改善分数前定型。

### 5. 回配每次扫描的状态序列

固定同一套模板，在每段原始 TR 连续有效的片段内，用 Potts 代价选择整段标签序列。

```math
\widehat z=\arg\min_z
\left[
\sum_{t=1}^{L}\left(1-\left(v(t)^{\mathsf T}m_{z_t}\right)^2\right)
+\lambda\sum_{t=2}^{L}\mathbf{1}\!\left(z_t\ne z_{t-1}\right)
\right].
```

$L$ 是连续段长度，$\lambda$ 是每次状态切换的代价。主设置取 $\lambda=0.04$，沿用项目早期模拟冻结的参数。敏感性设置取 $\lambda=0$，此时每帧选平方投影最大的模板。S1–S4 沿用本轮的对齐编号。

### 6. 将逐帧标签汇总为每次扫描的指标

依据有效帧、连续状态段和相邻有效帧对计算四态覆盖率、平均持续时间、离开频率及完整 4×4 转移概率。

```math
\begin{aligned}
\mathrm{Coverage}_k&=\frac{F_k}{T},&
\mathrm{Duration}_k&=\frac{F_k\,\mathrm{TR}}{R_k},\\
P_{ij}&=\frac{N_{ij}}{\sum_{\ell=1}^{4}N_{i\ell}},&
\mathrm{ExitRate}_k&=\frac{\sum_{j\ne k}N_{kj}}{T\,\mathrm{TR}/60}.
\end{aligned}
```

$T$ 是某扫描有效帧数，$F_k$ 是分到状态 $k$ 的帧数，$R_k$ 是该状态的连续段数，$N_{ij}$ 是相邻有效帧对从 $i$ 到 $j$ 的计数。转移概率的分母包含自转移。删帧断开连续段和转移，分母为零时该项记为缺失。

### 7. 按参与者比较条件和运动改善

用同一患者的 ON−OFF 影像变化做配对检验，并与 OFF−ON 的临床评分改善量计算患者级 Spearman 相关。

```math
\Delta Y_p=Y_{p,\mathrm{ON}}-Y_{p,\mathrm{OFF}},\qquad
I_p=S_{p,\mathrm{OFF}}-S_{p,\mathrm{ON}},\qquad
\rho=\operatorname{Spearman}(\Delta Y_p,I_p).
```

$p$ 是患者，$Y$ 是某项影像指标，$S$ 是历史人工运动评分。高分表示受损更重，$I_p>0$ 表示改善。步态与平衡为步态、步态冻结、姿势平稳度三项之和。

| 分析 | 双侧检验与校正 |
| --- | --- |
| ON–OFF 四态指标 | 对配对差值做 Shapiro–Wilk。正态检验 p ≥ 0.05 时用配对 t 检验，否则用 Wilcoxon 符号秩检验。每个指标的四态用 Holm 校正。 |
| OFF–HC 四态指标 | 两组均满足正态判断时用 Welch t 检验，否则用 Mann–Whitney U 检验。每个指标的四态用 Holm 校正。 |
| 转移概率的条件差异 | 12 条非自转移路径与三种条件对比沿用 36 项 Holm 家族，结果汇总重点呈现 ON–OFF 和 OFF–HC。 |
| 影像与运动改善关联 | 覆盖率与总分共 4 项用 Holm。持续时间与五个评分端点共 20 项用 BH。16 条转移路径含自环，与五个评分端点共 80 项用 BH。 |

两个 λ 分开使用同一套校正规则。配对数据以患者为统计单位，区间按参与者 Bootstrap 重抽样 9,999 次。每次关联使用该指标两端及临床评分均可计算的患者。

## 当前结果

### S3 的 ON–OFF 覆盖率差异在两种解码中一致

截取后 S3 对应原窗 S1。25 对患者中，S3 在 ON 的平均覆盖率低于 OFF。

| λ | OFF 覆盖率 | ON 覆盖率 | ON−OFF（百分点） | 95% 区间（百分点） | Holm p |
| ---: | ---: | ---: | ---: | --- | ---: |
| 0.04 | 39.79% | 25.87% | −13.92 | [−21.37, −5.24] | 0.00365 |
| 0 | 38.98% | 25.87% | −13.11 | [−19.93, −5.18] | 0.00365 |

OFF–HC 的 S1 覆盖率也在两种 λ 下都更低，Holm p 在 λ=0 为 0.0474，在 λ=0.04 为 0.0547。其余通过校正的条件差异依解码设置而变。 [完整状态检验](results/State_Contrasts.csv) · [转移条件检验](results/Transition_Contrasts.csv)

![B 组覆盖率在不同解码下的条件差异](figures/coverage_contrasts.png)

横线为未作多重校正的 95% Bootstrap 区间，实心点表示 Holm p < 0.05。

### 两项症状分项关联分别出现在不同 λ 下

| 状态转移和改善分项 | λ=0 的 ρ 与 BH q | λ=0.04 的 ρ 与 BH q |
| --- | --- | --- |
| S1→S2 与强直 | ρ=0.673，**q=0.0181**，n=25 | ρ=0.557，q=0.0761，n=25 |
| S4→S3 与步态及平衡 | ρ=0.508，q=0.3009，n=24 | ρ=0.695，**q=0.0185**，n=23 |
| S4→S4 与步态及平衡 | ρ=−0.449，q=0.4410，n=24 | ρ=−0.599，q=0.0675，n=23 |

原窗 B 组 S4 与本轮 S4 的模板绝对余弦相似度为 0.991。原窗 λ=0 下，S4 自转移与步态及平衡改善的关联为 ρ=−0.719、q=0.0060，截取后未通过校正。两种设置下均无运动总分关联通过校正。评分与扫描同次访视尚未确认，同一队列的分项关联用于探索。 [全部运动改善关联](results/Motor_Associations.csv)

![B 组转移路径与运动分项改善的 Spearman 相关](figures/motor_associations.png)

横线为未作多重校正的 95% Bootstrap 区间，实心点表示 BH q < 0.05。

### 解码与换样本的重现性

固定模板时，两种 λ 的逐帧标签按参与者等权后有 **95.75%** 一致，四态覆盖率平均绝对差为 **1.39 个百分点**。三次受试者拆分中，分别用两批互斥训练者拟合模板并预测同一批留出扫描，平均逐帧一致率在 λ=0、0.04 下分别为 **42.69%、42.33%**。这两项分别衡量同套模板对切换惩罚的敏感度和换训练样本后的标签重现性。 [解码一致率](results/Lambda_Agreement.csv) · [留出扫描重现性](results/Heldout_Scan_Reproducibility.csv)

![固定模板和换训练样本时的 B 组标签一致率](figures/label_reproducibility.png)

## 汇总文件

- [条件与帧数](results/Crop_Exposure.csv)
- [完整 4×4 转移概率汇总](results/Transition_Group_Summary.csv)
- [原窗与截取窗的 B 组模板对应](results/Baseline_Template_Matching.csv)
