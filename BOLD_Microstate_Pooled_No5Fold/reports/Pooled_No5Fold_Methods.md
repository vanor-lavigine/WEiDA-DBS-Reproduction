# A3 全队列共享模板方法

## 冻结基准与实验范围

基准提交为 0504f7e844b22db1bf0ea565b902a9b732013abb。两套方案均分析 40 人的 65 次扫描（15 HC、25 PD-ON、25 PD-OFF），使用同一 AAL78 顺序、2.1 s TR、0.01–0.08 Hz 历史预处理时序、F1/N0、K=4、G1、S1 和 λ=0.04。原 A3 按人分五折，每折在 52 次扫描上训练、在其余 13 次扫描上解码。这里将训练集扩为全部 65 次扫描，拟合一套共享模板，并以这四张图解码同一批 65 次扫描。原折号只用于核验人、扫描、窗和冻结模板编号。[冻结报告](../../BOLD_Microstate_Behavior_ON_OFF/round5/reports/Round1_Round5_BOLD_Microstate_Summary.md) · [冻结参数](../configs/protocol.json)

**本次是同队列的方法敏感性分析。共享模板的训练数据包含全部被评估受试者及其 ON/OFF 扫描。** 两套结果共用人员、扫描和评分。五折估计的每个测试扫描由折外模板解码，两套方案均缺少外部独立队列。本文的差值、区间和多重校正沿用对应轮次的定义。重采样和置换在各方案给定的标签及模板下进行。

## 冻结输入和分析时间轴

训练读取历史 105 服务器传输后留存的 65 份 AAL78 衍生时序。每个时序文件的 SHA256 同时与冻结扫描清单、服务器传输回执和原始审计记录核对。按缺失首帧的冻结记录还原每次扫描的 210 TR，保留原始帧号。V4 原始 GFP、G0/G1 共同窗及 A3/S1 标签重放与归档逐扫描核对，V6 配对表核验 25 对身份和同一条件的扫描键。生产解码使用逐扫描冻结共同窗，累计 12,574 有效 TR。[访问记录](../manifests/Source_Access_20261130.json) · [输入与冻结基准](../manifests/Frozen_FiveFold_Baseline.json)

以无交互 SSH 探测 105 时，远端拒绝认证。本次计算使用已经逐文件核验的本地冻结衍生时序和对应的 V4/V6 缓存。历史 Round1 与 V10 的旧回执中，同一份旧改善率工作簿的当前字节哈希发生变化。本次临床分析使用冻结的 25 人关联表和已核验的评分副本，改善率按其 OFF、ON 冻结分数计算。Round2–Round5 的原已发布输入回执通过逐文件核验。原始影像、受试者关联、个体标签与特征以及带私有路径的 SHA256 清单保存在访问受限的本地工作区。

## 每个扫描的 GFP 峰图

F1 按每个物理有效的连续块对每个 ROI 去线性趋势并中心化，沿用已经带通的时序。N0 在有效帧上按每个 ROI 的样本标准差标准化（自由度校正为 1）。随后对每帧在 78 个 ROI 上去均值。对扫描 $i$ 中的有效帧 $t$，

~~~math
z_{itr}=\frac{y_{itr}-\bar y_{ir}}{s_{ir}},\qquad
u_{itr}=z_{itr}-\frac{1}{78}\sum_{j=1}^{78}z_{itj},\qquad
g_{it}=\frac{\Vert\mathbf u_{it}\Vert_2}{\sqrt{78}},\qquad
\mathbf q_{it}=\frac{\mathbf u_{it}}{\Vert\mathbf u_{it}\Vert_2}.
~~~

只有当当前帧及相邻两帧均有效，且 $g_{it}>g_{i,t-1}$ 与 $g_{it}>g_{i,t+1}$ 同时成立时才选作峰。按冻结扫描顺序用 `np.vstack` 拼接各扫描的单位图，权重向量按相同行顺序生成。设扫描 $i$ 有 $n_i$ 个峰，单峰权重为 $a_{it}=b_i/n_i$，其中 HC 的 $b_i=1$，PD-ON 与 PD-OFF 各取 $b_i=0.5$。因此每位 HC 与每位配对患者的合计训练权重均为 1。实际训练包含 2,836 个峰，总权重为 40。[逐初始化训练审计](../results/Pooled_Training_QC.json)

## G1 加权改进 K-means 与编号

四张单位模板 $\mathbf m_k$ 使加权平均平方空间投影最大。每个峰以平方空间相关分配给状态，再按分配到该状态的峰图更新加权二阶矩的第一主方向。

~~~math
z_{it}=\arg\max_{1\le k\le4}(\mathbf q_{it}^{\mathsf T}\mathbf m_k)^2,\quad
\mathbf S_k=\sum_{i,t:z_{it}=k}a_{it}\mathbf q_{it}\mathbf q_{it}^{\mathsf T},\quad
J=\frac{\sum_{i,t}a_{it}\max_k(\mathbf q_{it}^{\mathsf T}\mathbf m_k)^2}
{\sum_{i,t}a_{it}}.
~~~

G1 使用种子 961407、按峰权抽取 50 个初始化，每个初始化的幂迭代上限为 240。分配不变时收敛，或在轴更新不超过 $2\times10^{-5}$ 且目标值相对变化不超过 $10^{-6}$ 时收敛。对不重复的收敛分区使用精确首特征向量迭代至分配稳定，选择 $J$ 最大的收敛解。每个初始化的收敛状态、停机迭代、目标值与选解记录保存在训练审计中。

空间编号在任何组检验之前完成。用匈牙利算法最大化冻结 A3 折 0 与新模板间的绝对空间相关之和。合格配对须同时满足绝对相关至少 0.60，且相对行、列各自次优候选的较小差值至少 0.05。状态对应以这两道门槛为依据。模板整体极性只用于显示和相关符号，G1 与 S1 均按相关平方计算。[模板矩阵](../results/Pooled_Templates.csv) · [模板匹配](../results/Pooled_Template_Matching.csv)

## S1 解码与个体特征

在冻结共同窗的每个连续有效块 $B$ 内，动态规划求解

~~~math
\widehat{\mathbf z}_B=\arg\min_{\mathbf z_B}
\left[
\sum_{t\in B}
\frac{g_t^2}{\overline{g^2}_{\,\mathrm{original\ valid}}}(1-r_{t,z_t}^2)
+\lambda\!\!\sum_{\substack{t,t+1\in B}}\mathbf 1[z_{t+1}\ne z_t]
\right].
~~~

其中逐帧的完整代价为 $g_t^2(1-r_{t,z_t}^2)/\overline{g^2}_{\,\mathrm{original\ valid}}$，相邻两个有效帧状态不同时另外计入 $\lambda=0.04$。$r_{t,z_t}$ 为帧单位图与模板的空间相关。归一化分母使用原扫描所有物理有效 TR，每个扫描只有一个分母。缺失帧断开动态规划、驻留片段和相邻转移。对每次扫描，设 $T$ 为有效时长，$F_k$ 为状态有效帧数，$B_k$ 为其连续片段数，

~~~math
\mathrm{Duration}_k=\frac{F_k\,\mathrm{TR}}{B_k},\quad
\mathrm{Coverage}_k=\frac{F_k\,\mathrm{TR}}{T},\quad
\mathrm{Occurrence}_k=\frac{B_k}{T},\quad
P_{ij}=\frac{C_{ij}}{\sum_h C_{ih}},\quad
P^{\mathrm{exit}}_{ij}=\frac{C_{ij}}{\sum_{h\ne i}C_{ih}}\ (i\ne j).
~~~

无片段时持续时间缺失。$C_{ij}$ 只计相邻的两个有效 TR，WEiDA 矩阵包含对角线，退出条件矩阵只含非对角去向。固定 FD 删帧阈值为严格大于 0.50 mm，并同步删去前 1、后 2 TR。持续时间质量敏感性沿冻结 V10 的重解码定义，在删帧后留下的各块用同一模板及分母重新解码。Round5 转移质量敏感性沿用原分析的仅删标签定义，再对剩余的相邻对计数。

## 统计、临床和网络注释

- **Round1。** OFF–HC 持续时间沿冻结的两组比较与 BH4。ON–OFF 持续时间沿配对检验、BH4 与原 Bootstrap，保留日期子集和固定 FD 辅助结果。额外的全状态持续时间、占用率和出现率采用已冻结的 V4 家族，HC 对比按两项对比共 BH8，配对按 BH4，保留 FD 置换及 CR1。五个冻结运动域与四态持续时间差采用两侧 Spearman 和 BH20。[Round1 方案](../../BOLD_Microstate_Behavior_ON_OFF/configs/protocol.json) · [OFF–HC 冻结报告](https://github.com/vanor-lavigine/WEiDA-DBS-Reproduction/blob/ddfb95da200fabcb5b84b0663ad5bf074e52a080/BOLD_Microstate_Behavior_OFF_HC/reports/Behavior_OFF_HC_Report.md) · [V4 统计定义](../../V4_WEiDA_Statistical_Framework_Microstate/reports/WEIDA_STATISTICAL_PROTOCOL.md)
- **Round2。** 以各方案 15 HC 的算术平均持续时间 $h$ 为 M4 参照。每对患者的距离改善为 $\lvert D_\mathrm{OFF}-h\rvert-\lvert D_\mathrm{ON}-h\rvert$。每次 Bootstrap 独立抽取 HC，并整对抽取 25 对患者，再重新估计 $h$。沿用种子 20261127、9,999 次重采样及百分位 95% CI。[Round2 方案](../../BOLD_Microstate_Behavior_ON_OFF/round2/configs/protocol.json)
- **Round3。** 四态占用率差为 ON−OFF。运动改善率按 $(\mathrm{OFF}-\mathrm{ON})/\mathrm{OFF}$，OFF 为零时只将该改善率记缺失。绝对改善在原规定的相同可用病例上重算。两组四态 × 五运动域各保留 BH20。[Round3 方案](../../BOLD_Microstate_Behavior_ON_OFF/round3/configs/protocol.json)
- **Round4。** 对 12 条非对角路径在 OFF–HC、ON–OFF、ON–HC 上分别比较，WEiDA 与 Exit-conditional 各形成 36 项 BH 和 Holm 家族。Self-loop 对角线沿用描述性口径。临床使用 16 条 WEiDA 路径的 ON−OFF 与五项绝对改善，构成 80 项 Spearman 家族。[Round4 方案](../../BOLD_Microstate_Behavior_ON_OFF/round4/transition/configs/protocol.json)
- **Round5。** 用 12 维配对差向量 $d_i$ 估计 $W=n\overline{\mathbf d}^{\mathsf T}\boldsymbol\Sigma_\gamma^{-1}\overline{\mathbf d}$。协方差按 $\boldsymbol\Sigma_\gamma=(1-\gamma)\boldsymbol\Sigma+\gamma\,\mathrm{tr}(\boldsymbol\Sigma)\mathbf I/12$ 收缩，主分析 $\gamma=0.10$。以整位患者为单位同步翻转全向量符号，使用 10,000 次置换。固定收缩、加 0.5 的行组成 ILR、头动/DVARS、删标签、已核实顺序和日期子集沿原规则。M4 占用分解使用 $\Delta C=\overline O\,\Delta D+\overline D\,\Delta O$，横线表示 ON 与 OFF 的均值，各人计算后汇总。临床保留冻结五域得分，重算三路径联合模型、基线评分调整模型与原校正家族。历史记录中 24 对已核实顺序均为 ON 在先，核实为同次访视的评分与影像配对为 0 对。沿用 Round4/5 的 HC 常规运动评分 0 约定。[Round5 方案](../../BOLD_Microstate_Behavior_ON_OFF/round5/configs/protocol.json) · [时间来源审计](../../BOLD_Microstate_Behavior_ON_OFF/round4/audit/Clinical_Timing_Audit_Report.md)
- **V7 网络注释。** 使用原 AAL78–Yeo7 体素重叠矩阵 $f_{rj}$，分别以 $\sum_r f_{rj}\lvert m_{kr}\rvert$ 及 $\sum_r f_{rj}m_{kr}^2$ 计算网络权重，报告全模板和 Yeo 已覆盖皮层两种分母。按绝对 ROI 权重列出主要脑区。与冻结各折比较时计算空间相关和七网络轮廓相关。该部分为描述性空间分析。[V7 方案与结果](../../BOLD_Microstate_Mechanistic_Decomposition/reports/V7_Functional_Network_Annotation.md)
