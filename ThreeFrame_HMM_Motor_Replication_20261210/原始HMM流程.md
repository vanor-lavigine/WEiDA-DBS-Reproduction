# 三帧 BOLD-HMM 硬转移发生率与运动改善

原始版本为 STN HMM 分支提交 `0347e34031a3d3bc4b7360023d2f6fc05b6583a6`。其最终临床分析使用三帧、K=3、种子 260812 的模型。该提交提供训练、解码、临床统计代码和群体结果。[冻结原报告](https://github.com/vanor-lavigine/stn-brain-states/blob/0347e34031a3d3bc4b7360023d2f6fc05b6583a6/BOLD_HMM_Motor_Transition/reports/ThreeFrame_K3_Hard_Occurrence_Report.md)

| 步骤 | 原始做法与本次复现 |
|---|---|
| 1. 选输入 | 使用真实预处理后的逐 TR、逐 ROI 实值 BOLD。核对原始帧号、ROI 顺序、TR、FD 和扫描身份。按每个连续物理段线性去趋势、去均值，以实际 TR 设计 2 阶 Butterworth 0.04–0.07 Hz 双向滤波，padlen=12。原 STN 用 2.1 秒；本次读取各自采集 TR。 |
| 2. 应用头动掩码 | 对 FD>0.5 mm 的原始帧剔除前 1 帧、当帧、后 2 帧。先在连续物理段滤波，再在原始时间轴标记剔除帧。原始序列第一个 FD 未定义时保留其物理帧。 |
| 3. 三帧嵌入 | 在每个有效连续段内将 t−1、t、t+1 的脑区值依次拼接，状态归属于 t。AAL78 得 234 维，Schaefer400 七网络得 1,200 维。段界逐一传给 HMM。 |
| 4. 训练与解码 | 每一队列在每一图谱上单独逐列标准化，独立训练 K=3、种子 260812 的 Normal–Wishart 变分高斯 HMM。每个状态有完整协方差；协方差先验目标为 0.975×该训练集的样本协方差＋0.025×单位阵。上限 150 次，ELBO 增益阈值为每中心 0.0001。用拟合完成的模型逐段计算 Viterbi 硬标签。 |
| 5. 算扫描发生率 | 三个状态共九条有向边，包含自转移。每条边次数除以同一扫描全部连续相邻有效中心帧对数。分母大于零时，未发生的边记 0，九条边发生率之和为 1。无相邻帧对的扫描缺失。保留连续段首尾，跨缺口没有转移。 |
| 6. 算患者变化 | 每名患者、每条边，计算刺激 ON−OFF 或相应臂刺激后−基线的发生率差。运动量表低分较好时，改善为 OFF−ON 或基线分−刺激后分，单位是量表分。上下两端使用同一患者、同一比较的实际采集和评分。 |
| 7. 做相关 | 每个终点分别将患者级发生率变化与评分改善做 Spearman 相关，并列取平均秩。按冻结代码做 9,999 次双侧患者级置换，置换种子 20261209，以加一公式计算 p。每个队列、图谱、临床对比、评分终点内部对九条边做 Holm9，包括对角线。原报告对步态另做九条边最大绝对 ρ 置换；本次按同一置换同时给出各终点的 max-\|ρ\|9 敏感性结果。 |

原 STN 数据曾比较多个 K 和初始化，再冻结硬转移分析使用的配置。本次迁移固定结构和种子，每个实验重新估计模型参数，S1–S3 只在本模型内解释。运动评分在模型拟合完成后进入关联分析。全部九条边及零变化患者均保留，分开报告每个终点的有效人数和变化为零的人数。原 STN 的 S3→S2 不预设为新队列的同名转移。

原 STN 的上游审计支持导出前已做 0.01–0.08 Hz 宽带清理。本次从两队列自己的 basic36_sm6 区域表或相应四维影像取值，只对该实值输入应用一次上述窄带步骤；历史处理容器未逐例重放。

[原始三帧输入准备](https://github.com/vanor-lavigine/stn-brain-states/blob/0347e34031a3d3bc4b7360023d2f6fc05b6583a6/BOLD_ThreeFrame_HMM/run.py) · [变分 HMM 实现](https://github.com/vanor-lavigine/stn-brain-states/blob/0347e34031a3d3bc4b7360023d2f6fc05b6583a6/BOLD_Phase_WEiDA_TDE_HMM/src/vb.py) · [原始硬转移与置换代码](https://github.com/vanor-lavigine/stn-brain-states/blob/0347e34031a3d3bc4b7360023d2f6fc05b6583a6/BOLD_HMM_Motor_Transition/threeframe_k3_occurrence.py)

以冻结 STN 标签重新走一遍上述统计程序，50 份扫描对应的 45 项 Spearman ρ、双侧置换 p、Holm9 p 以及步态的 9 项最大统计量 p 均与发布值一致。单独核对了物理时间缺口、FD 阈值和 F0 滤波实现。[复算记录](reference_verification.json)

## 两个独立实验

GPi-DBS 比较同一人的 ON 与 OFF。tTiS 在同一刺激臂内比较真实扫描及相应评分；主比较为真刺激即刻与该次基线，补充比较为真刺激 60 分钟、假刺激即刻与假刺激 60 分钟，各自使用对应基线。每个图谱有自己的特征尺度、模型、标签、转移分母、置换和多重校正。所有模型均直接使用 BOLD，不计算 ΦID。

每个队列的 README 说明扫描、运动评分和临床比较。程序读取本仓库的冻结三帧嵌入与变分模型源码，用 hmmlearn 0.3.3 进行段内动态规划。Python 3.11+ 环境使用 NumPy、SciPy、pandas、threadpoolctl、hmmlearn==0.3.3 和 Matplotlib，原始输入准备另用 PyYAML 与 openpyxl。复现私有输入时，将 HMM_SOURCE_WORKSPACE 指向获授权的原资料工作区。重跑时在本文件所在目录执行以下命令。将 GPi 替换为 tTiS 可独立运行另一个实验。

```powershell
python verify_reference.py
python fit_model.py GPi AAL78
python analyze_motor.py GPi AAL78
python fit_model.py GPi Schaefer400
python analyze_motor.py GPi Schaefer400
```

额外运行 `python check_dates.py AAL78` 和 `python check_dates.py Schaefer400` 可复现 GPi 扫描与评分同日的敏感性分析。运行 `python make_report.py GPi` 或 `python make_report.py tTiS` 生成相应研究报告和热图。
