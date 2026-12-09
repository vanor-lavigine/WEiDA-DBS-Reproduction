# STN-BOLD-HMM Optimization v2.0

[双路线比较](reports/HMM_Model_Comparison_Report.md) · [单帧](reports/SingleFrame_Optimization_Report.md) · [三帧](reports/ThreeFrame_Optimization_Report.md) · [协议](Protocol.md)

从本目录运行 `G:\anaconda\python.exe run.py`。代码复用 BOLD_Phase_WEiDA_TDE_HMM/src/vb.py 和冻结的 hmmlearn 0.3.3，按输入缓存原路径读取，逐种子以原子文件写入，重复执行同一版本时复用已完成拟合。配置或输入发生变化时应使用新的结果目录。

results 包含模型选择表、160 次初始化、每对种子的稳定性、4 个 K 的 AAL78 与网络均值、每扫描平均转移、状态间分布重叠、临床效应量和区间、留出预测、校正后检验及候选点参数。Private 目录中的种子缓存和逐扫描标签限于本地。各路线获选模型按本次种子的原编号保存，不同路线和不同 K 的同号状态没有同一性假设。结果文件中的效应区间 effect_lo 和 effect_hi 为按被试重抽 2,999 次的百分位区间，lo 和 hi 为原始量纲均值差的 t 区间。

PhiID_count_audit.csv 只统计每个状态有多少扫描和配对患者满足已有分析所用的连续状态维持对数量。研究报告里的进入建议不构成后续 ΦID 的计算结果。
