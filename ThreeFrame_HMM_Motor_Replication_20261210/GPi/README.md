# GPi-DBS 三帧 K=3 HMM 报告说明

本实验检验 GPi-DBS 开机相对关机的脑状态转移发生率变化是否与运动改善相关。AAL78 模型中，S2 自维持发生率增量与运动总分及震颤改善呈正相关。静止性震颤也通过终点内 Holm9，该分项包含在震颤总分中。[主报告与统计表](ThreeFrame_K3_Report.md)

## 数据与对比

- 28 名有临床评分的患者中，26 名同时有完整 ON/OFF 影像与评分。52 次扫描各图谱独立拟合，使用 AAL78 和 Schaefer400 七网络皮层分区。原始时钟为每次 210 TR，TR 为 2.1 秒；短表按该扫描的非稳态标记恢复物理帧偏移。
- 两次运动评分均为停药状态。运动总分合计 33 个人工评分条目，双表逐项核对。另分析步态与平衡、强直、震颤、运动迟缓及十个原表细分项。正式量表版本尚待原始表单证实。
- 发生率差取 ON−OFF，评分改善取 OFF−ON。S2→S2 表示相邻两个有效中心都处于 S2，占该扫描全部有效相邻中心对的比例。每个终点对九条边做 9,999 次患者级双侧置换和 Holm9 校正。另报告双访均能核实扫描与评分同日的 18 人结果。

## 阅读与复现

[冻结流程和运行命令](../原始HMM流程.md) · [全队列校验](results/verification.json) · [AAL78 全部相关](results/AAL78/motor_associations_all_edges.csv) · [Schaefer400 全部相关](results/Schaefer400/motor_associations_all_edges.csv)

从实验上级目录运行 `python make_report.py GPi` 可用已发布的群体表重建报告和热图。重新拟合使用本地 `GPi/private/` 下的扫描清单、ROI 顺序、BOLD、FD 和临床表。原始资料整理程序从 `HMM_SOURCE_WORKSPACE` 读取经授权的来源及评分读取模块。使用归档读取脚本时，`HMM_ARCHIVE_HOST` 指向自己的 SSH 主机别名，`GPI_REMOTE_ROOT` 指向对应导出根目录。
