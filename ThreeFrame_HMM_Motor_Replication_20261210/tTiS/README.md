# tTiS 三帧 K=3 HMM 报告说明

本实验检验 tTiS 各刺激臂内脑状态转移发生率的变化是否与运动改善相关。11 名患者的真刺激与假刺激各有独立基线。两套图谱中，总分及各分项均未检出通过终点内 Holm9 的关联。[主报告与统计表](ThreeFrame_K3_Report.md)

## 数据与对比

- 每名患者在真刺激、假刺激两臂各有五次采集，共 110 次扫描；每次 214 个原始 TR，TR 为 2.25 秒。AAL78 和 Schaefer400 七网络分区分别以全部 110 次扫描拟合各自的 HMM。
- 主对比为真刺激即刻相对同臂基线。真刺激 60 分钟、假刺激即刻与假刺激 60 分钟分别与各自基线配对。刺激中的两个扫描参与状态估计，临床相关使用评分表能对应的访视。
- 原表终点为运动总分、僵直、迟缓、中轴、震颤和慢抖僵复合分。复合分在全部 66 次评分访视均为迟缓、震颤与僵直之和。访视按臂别及阶段核对，逐次评估的精确分钟数与正式量表版本尚待确认。
- 发生率差取随访−基线，评分改善取基线−随访。每个图谱、访视对比和评分终点内对九条边做患者级置换和 Holm9 校正。Schaefer400 的局部空间覆盖核验和群体计数见主报告。

## 阅读与复现

[冻结流程和运行命令](../原始HMM流程.md) · [全队列校验](results/verification.json) · [AAL78 全部相关](results/AAL78/motor_associations_all_edges.csv) · [Schaefer400 全部相关](results/Schaefer400/motor_associations_all_edges.csv)

从实验上级目录运行 `python make_report.py tTiS` 可用已发布的群体表重建报告和热图。重新拟合使用本地 `tTiS/private/` 下的扫描清单、ROI 顺序、BOLD、FD 和临床表。原始输入整理程序使用 `HMM_SOURCE_WORKSPACE`。重新提取 Schaefer400 时，使用自己的授权配置指定 `HMM_ARCHIVE_HOST`（SSH 主机别名）、`TTIS_REMOTE_ROOT`（影像目录）、`TTIS_REFERENCE_SCAN` 和 `TTIS_REFERENCE_CSV`（独立提取对照）。
