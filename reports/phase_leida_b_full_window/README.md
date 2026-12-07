# B 组 BOLD 相位微状态报告

**完整时序解码，驻留时间只计完整状态段。**

完整窗的 **S1 覆盖率在 DBS-ON 时下降**，在 λ=0 和 λ=0.04 下均通过四态校正。**S4 在 ON 时的平均驻留时间在 λ=0 下延长 6.81 秒**。S4 自转移变化与步态和平衡分项改善的相关只在 λ=0 下通过校正。两种 λ 下均未发现通过校正的运动总分关联。

## 数据与有效时钟

纳入 25 名 STN-DBS 患者的 ON、OFF 配对扫描及 15 名健康对照，共 40 名参与者、65 次静息态 fMRI 扫描。输入为已完成 basic36/sm6 上游处理的 AAL78 ROI 时序，原始 TR 为 2.1 秒。3 次 ROI 导出缺少原始首帧，仍按原始时钟处理。

| 条件 | 扫描 | ROI 导出帧 | 固定头动规则后有效帧 |
| --- | ---: | ---: | ---: |
| ON | 25 | 5,248 | 4,485 |
| OFF | 25 | 5,249 | 4,711 |
| HC | 15 | 3,150 | 2,704 |
| **合计** | **65** | **13,647** | **11,900** |

## 计算流程

### 1. 在每段完整 ROI 时序上计算瞬时相位

沿每个脑区的物理连续时序去线性趋势和均值，用二阶 Butterworth 双向滤波（0.04–0.07 Hz，padlen=12），再通过 Hilbert 变换取相位。

```math
\phi_{s,i}(t)=\arg\!\left(\widetilde{x}_{s,i}(t)+\mathrm{i}\,\mathcal{H}[\widetilde{x}_{s,i}](t)\right)
```

$s$ 为扫描，$i$ 为脑区，$t$ 为原始 TR，$\widetilde{x}$ 为滤波后的 ROI 信号，$\mathcal{H}$ 为 Hilbert 变换。相位求出后，排除 FD > 0.50 mm 的帧及其前 1、后 2 个 TR。

### 2. 用首特征向量表示每帧相位连接

将脑区相位差取余弦得到 78×78 矩阵，每帧取最大特征值对应的 78 维单位特征向量。

```math
\begin{aligned}
C_{s,ij}(t)&=\cos\!\left(\phi_{s,i}(t)-\phi_{s,j}(t)\right),\\
C_s(t)v_s(t)&=\mu_1(t)v_s(t),\qquad \lVert v_s(t)\rVert_2=1 .
\end{aligned}
```

$C_s(t)$ 是该帧的相位连接矩阵，$\mu_1(t)$ 是最大特征值，$v_s(t)$ 是送入 G1 的单位向量。首特征向量的提取参考 LEiDA。 [Cabral 等，2017](https://doi.org/10.1038/s41598-017-05425-7)

### 3. 用加权 G1 学习四张共享模板

按平方投影给每帧分簇，然后用各簇加权二阶矩的首特征向量更新单位模板。

```math
\begin{aligned}
w_{s,t}&=\frac{\omega_s}{T_s},\\
z_{s,t}&=\arg\max_{1\le k\le4}\left(v_s(t)^{\mathsf T}m_k\right)^2,\\
m_k&\gets\operatorname{eigvec}_{\max}\!\left(
 \sum_{(s,t):\,z_{s,t}=k}w_{s,t}\,v_s(t)v_s(t)^{\mathsf T}
\right).
\end{aligned}
```

$m_k$ 为第 $k$ 张模板，$z_{s,t}$ 为该帧分到的状态，$T_s$ 为扫描有效帧数。ON、OFF 的扫描权重 $\omega_s$ 各为 0.5，HC 为 1，每位参与者的总权重为 1。平方投影允许向量整体变号。

用全部合格帧训练一套四态模板。根据帧权重抽取初始模板，固定种子 961407，50 次初始化，每阶段最多 240 次迭代。幂迭代收敛后用簇内首方向精修，再按加权平方投影目标选择模板。全队列 50 次初始化均收敛，训练在读取临床改善分数前完成。

### 4. 在完整的有效时序上赋状态标签

用同一套模板和两种切换惩罚，分别为每段连续有效 TR 选择整段标签序列。

```math
\widehat{z}=\arg\min_z\left[
 \sum_{t=1}^{L}\left(1-\left(v(t)^{\mathsf T}m_{z_t}\right)^2\right)
 +\lambda\sum_{t=2}^{L}\mathbf{1}\!\left(z_t\ne z_{t-1}\right)
\right].
```

$L$ 为连续段长度，$\lambda$ 为每次切换的代价，$\mathbf{1}$ 为指示函数。主设置取 $\lambda=0.04$，敏感性设置取 $\lambda=0$，此时逐帧选择匹配得分最高的模板。两种设置分别核对了 11,900 个标签，均与冻结的完整时序 B 组标签一致。

### 5. 用全部有效标签计算覆盖率和转移概率

按标签占比计算覆盖率，按原始 TR 的相邻有效帧对计算转移概率和每分钟离开次数。

```math
\begin{aligned}
\mathrm{Coverage}_k&=\frac{F_k}{T},\\
P_{ij}&=\frac{N_{ij}}{\sum_{\ell=1}^{4}N_{i\ell}},\qquad
\mathrm{ExitRate}_k=\frac{\sum_{j\ne k}N_{kj}}{T\,\mathrm{TR}/60}.
\end{aligned}
```

$F_k$ 为状态 $k$ 的帧数，$T$ 为有效帧总数，$N_{ij}$ 为从状态 $i$ 到状态 $j$ 的相邻对计数。转移分母包含自转移，缺失或删帧断开相邻关系。若一个起始状态没有有效相邻对，该行概率记为缺失。

### 6. 只用完整状态段计算驻留时间

在每段连续有效标签内，仅使用能观察到进入和退出的状态段计算平均驻留时间。

```math
\mathrm{Dwell}_k
=\frac{\mathrm{TR}}{\lvert\mathcal{R}_k\rvert}
 \sum_{r\in\mathcal{R}_k}\ell_r .
```

$\mathcal{R}_k$ 是状态 $k$ 中进入和退出均可观察的段，$\ell_r$ 是第 $r$ 段的帧数。扫描首尾和删帧边界上，缺少进入或退出的状态段不计入驻留时间。某次扫描的某状态没有完整段时，该状态驻留时间记为缺失。逐扫描核对了段数和长度，与作者代码的进入、退出配对逻辑一致。 [WEiDA 驻留时间代码](https://github.com/chenfei-ye/WEIDA-DBS/blob/main/StateSpace_modelling.m#L155-L176)

| λ | 有可估驻留时间的扫描×状态 | 完整状态段数 |
| ---: | ---: | ---: |
| 0.04 | 223 / 260 | 692 |
| 0 | 239 / 260 | 1,160 |

### 7. 按参与者检验条件和运动改善

用患者内的 ON−OFF 影像差值做配对检验，并与历史人工运动评分的 OFF−ON 改善量做双侧 Spearman 相关。

```math
\Delta Y_p=Y_{p,\mathrm{ON}}-Y_{p,\mathrm{OFF}},\qquad
I_p=S_{p,\mathrm{OFF}}-S_{p,\mathrm{ON}},\qquad
\rho=\operatorname{Spearman}(\Delta Y_p,I_p).
```

$p$ 为患者，$Y$ 为影像指标，$S$ 为运动评分，高分表示症状更重。因此 $I_p>0$ 表示改善。运动总分由 33 项人工评分重算。分项为强直、运动徐缓、震颤和步态与平衡三项，其中最后一项是步态、步态冻结和姿势平稳度的合计。

| 分析 | 检验与多重校正 |
| --- | --- |
| ON–OFF 四态指标 | 配对差值通过 Shapiro–Wilk 的 0.05 正态判断时用双侧配对 t 检验，否则用 Wilcoxon 符号秩检验。同一指标的四个状态做 Holm 校正。 |
| OFF–HC 四态指标 | 两组均通过正态判断时用双侧 Welch t 检验，否则用 Mann–Whitney U 检验。同一指标的四个状态做 Holm 校正。 |
| 转移概率的条件差异 | 12 条非自转移路径与三个条件对比组成原有 36 项 Holm 家族，报告 ON–OFF、OFF–HC 两个对比。 |
| 与运动改善的关联 | 覆盖率对总分采用四态 Holm。驻留时间采用 4 态×5 个评分端点的 BH20。转移概率采用 16 条路径×5 个评分端点的 BH80，包含自环。 |

每个 λ 分别按原家族校正，以校正值小于 0.05 为通过标准。差值及相关的 95% 区间来自 9,999 次参与者 Bootstrap，区间本身未经多重校正。配对检验和关联均使用该项两端可计算的患者。

## 结果

### S1 的 ON–OFF 覆盖率下降

25 对患者中，ON 的 S1 覆盖率在两种解码下均低于 OFF。OFF–HC 对比中，S3 覆盖率在 OFF 低于 HC，两种解码下均通过四态校正。

| 对比及状态 | λ | 前组均值 | 后组均值 | 差（百分点） | 95% 区间（百分点） | Holm p |
| --- | ---: | ---: | ---: | ---: | --- | ---: |
| ON−OFF，S1 | 0.04 | 27.86% | 39.12% | −11.26 | [−18.67, −3.15] | 0.0295 |
| ON−OFF，S1 | 0 | 27.55% | 38.68% | −11.12 | [−18.11, −3.60] | 0.0295 |
| OFF−HC，S3 | 0.04 | 21.28% | 36.54% | −15.27 | [−24.48, −5.78] | 0.0204 |
| OFF−HC，S3 | 0 | 20.50% | 35.65% | −15.15 | [−24.23, −5.91] | 0.0204 |

![四态覆盖率的 ON–OFF 和 OFF–HC 差异](figures/coverage_contrasts.png)

### S4 的 ON–OFF 驻留延长出现在 λ=0

λ=0 下，20 对具有完整 S4 段的患者在 ON 时平均驻留 **17.06 秒**，在 OFF 时为 **10.25 秒**，配对差 **+6.81 秒**，Holm p=0.00941。λ=0.04 下，16 对可估患者的差为 +3.75 秒，Holm p=0.842。

| λ | 有效配对 | ON−OFF（秒） | 95% 区间（秒） | Holm p |
| ---: | ---: | ---: | --- | ---: |
| 0.04 | 16 | +3.75 | [−2.55, +10.03] | 0.842 |
| 0 | 20 | +6.81 | [+3.11, +10.56] | 0.00941 |

![四态完整段驻留时间的条件差异](figures/dwell_contrasts.png)

覆盖率与驻留时间图的实心点表示对应四态 Holm p < 0.05。状态、频率、样本量及完整检验结果见汇总表。 [四态统计](results/State_Contrasts.csv) · [完整状态段计数](results/Complete_Dwell_Exposure.csv)

### 转移概率的条件差异

λ=0.04 下，S1→S3 的概率在 OFF 比 HC 低 **2.49 个百分点**，Holm p=0.00793。两种 λ 下的 ON–OFF 转移路径均未通过组间转移家族校正。热图显示各条件的群体平均下一帧概率，行是当前状态，列是下一帧状态。 [转移概率汇总](results/Transition_Group_Summary.csv) · [转移检验](results/Transition_Contrasts.csv)

![B 组两种 λ 下的完整四态转移矩阵](figures/transition_matrices.png)

### 运动改善关联

| S4→S4 与步态及平衡三项改善 | 有效配对 | Spearman ρ | 95% 区间 | BH q |
| --- | ---: | ---: | --- | ---: |
| λ=0.04 | 23 | −0.252 | [−0.664, +0.222] | 0.915 |
| λ=0 | 24 | **−0.719** | [−0.854, −0.498] | **0.00602** |

在 λ=0 下，S4 自转移概率的 ON−OFF 差值越小，步态与平衡三项改善往往越大。两种 λ 下均无运动总分关联通过校正，且没有同一项分项关联在两种 λ 下都通过校正。24 对可核实顺序的患者均先 ON 后 OFF，历史评分和影像的同次访视尚未确认，临床关联按探索性结果解释。 [所有运动改善关联](results/Motor_Associations.csv)

![两种 λ 下 S4 自转移与步态和平衡改善的关联](figures/motor_association.png)

## 汇总数据

附表包含 [扫描和有效帧数](results/Frame_Exposure.csv)、[四态群体汇总](results/State_Group_Summary.csv)、[完整状态段计数](results/Complete_Dwell_Exposure.csv)、[四态条件检验](results/State_Contrasts.csv)、[转移矩阵汇总](results/Transition_Group_Summary.csv)、[转移条件检验](results/Transition_Contrasts.csv)及[运动关联](results/Motor_Associations.csv)。
