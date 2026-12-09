# BOLD-HMM ΦID v1.0

[单帧报告](reports/04_SingleFrame_Report.md) · [三帧报告](reports/05_ThreeFrame_Report.md) · [中文主报告](reports/BOLD_HMM_PhiID_Main_Report.md) · [输入审计](reports/01_Input_Audit.md) · [16 原子定义](reports/03_PhiID_Methods.md) · [模型比较](reports/07_Model_Comparison.md)

两套冻结 HMM 使用同一 AAL78 实值 BOLD、原始时钟与扫描映射。各脑区对计算过去两区和当前两区的 Gaussian MMI-ΦID。实验数据、代码及结果位于本目录。个体数据与中间输出放在本地 outputs，subject_mapping.json 含扫描身份信息。

## 复算

从本目录运行，使用原工作区已有的 Python 科学计算环境。依赖包括 NumPy、SciPy、pandas、statsmodels、Matplotlib、threadpoolctl、tabulate 和 psutil。完整顺序如下。公开参考实现的本地目录为 reference，所用 Git 版本为 6c5f2e9d33c985efbdf875d45cb5a2a6a5cdbf44。若换机器，先获取 [Python ΦID 参考库](https://github.com/Imperial-MIND-lab/integrated-info-decomp/tree/6c5f2e9d33c985efbdf875d45cb5a2a6a5cdbf44)，并保留审计中记录的冻结数据目录结构。

~~~powershell
G:\anaconda\python.exe run.py
~~~

也可按文件名前缀顺序运行 scripts 下的 01–09。03 包括真实两人试运行，05 末尾审计两套模型的全部状态转移，07 包括 1,000 次主替代检验和独立 4,000 次分辨率补充检验。每次扫描的完整批次采用临时文件原子替换；完整结果存在时续算复用。outputs/logs 下的 14 个阶段日志记录扫描数或验证结果及进程峰值内存；入口遇异常另存失败日志。

## 数据索引

- outputs/aligned_data 保存逐扫描原始 TR、受试者、条件、标准化 BOLD、两套有效掩码、标签及后验。报告中临床统计基于患者，数据读取路径见审计。
- outputs/singleframe、outputs/threeframe 的 global、state_S1 至 state_S4、transition 中每个归档含本次实际配对的原始零基终点索引 t（临床和报告的 TR 编号为 t+1）。同一归档内 values 的行由 NumPy triu_indices(78,1) 定义，列为 16 个原子、持续冗余、独有持续、持续协同、跨区传递和总互信息。独有持续及传递为两方向之和。每个合格范围另存四维协方差、特征值、条件数、峰度、自相关、近似有效样本量和重构误差。每扫每态一个归档；样本不足时存原因和时间索引。
- subject_matrices 中的矩阵形状为 21×78×78，方向性原子在交换 ROI 时同步交换 x、y，使用每包内 metrics 解释。完整的群体空间图数值位于 outputs/figures。
- outputs/statistics 包含逐模型逐状态汇总、运动关联、脑区对全表（CSV.GZ）以及参数法阳性项的精确置换复核。Redundancy 和 Synergy 分别对应统计表的 rtr 和 sts 行。所有差值和区间单位为 nats，q 列为 Holm 调整后的 p。
- outputs/surrogate 与其 independent_4000 子目录分别保留两轮全部替代的逐扫描均值和独立群体表。outputs/model_comparison 包含后验相关、匹配不确定性、共同时间与人数交集上的组间效应及运动关联。扫描范围、缺失和诊断一览位于 outputs/audit/Scope_diagnostics.csv。

公开版本的统计表保留有效人数。仅一人贡献的均值及配对差值留空。逐扫描归档和诊断清单由本地运行生成。
