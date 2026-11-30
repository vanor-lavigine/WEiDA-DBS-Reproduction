# A3 全队列共享模板对照

65 次冻结扫描用于拟合一套 G1 模板并实施 S1 解码。逐轮统计和七张图比较五折 A3 与本次共享训练。该实验与冻结 A3 共用人员、扫描和临床数据，评估扫描也进入共享训练。

## 执行

在指定实验分支的仓库根目录执行。依赖版本记录在 [requirements.txt](configs/requirements.txt)。将工作区路径指向含已核验原时序、V4/V6 和 Round1–Round5 私有缓存的目录。

~~~powershell
python -m pip install -r BOLD_Microstate_Pooled_No5Fold/configs/requirements.txt
python -X utf8 -B BOLD_Microstate_Pooled_No5Fold/scripts/run_pooled.py --workspace ..
python -X utf8 -B BOLD_Microstate_Pooled_No5Fold/scripts/run_pooled.py --workspace .. --verify-only
~~~

在命令末尾加上 `--preflight-only` 可单独检查依赖、基准提交和数据路径。完整执行依次进行输入核验、训练和解码、Round1–Round5、网络注释和比较、单元测试及发布核验。出错阶段和缺少文件的精确路径记录在本地 `private/` 中。引用的冻结源码和字节哈希见 [冻结基准清单](manifests/Frozen_FiveFold_Baseline.json)。

## 产物

- [方法](reports/Pooled_No5Fold_Methods.md) · [逐轮结果](reports/Pooled_No5Fold_Results.md) · [批判性比较](reports/FiveFold_vs_No5Fold_Critical_Comparison.md) · [主分析建议](reports/Final_Recommendation.md)
- [逐项对照表](results/A3_FiveFold_vs_Pooled_Comparison.csv) · [十项关键结果](results/A3_Key_Results.csv) · [运行清单](manifests/Pooled_Run_Manifest.json) · [独立校验](manifests/Pooled_Verification.json)
- 本地 `private/` 保存 65 条 `Pooled_State_Sequences/`、`Pooled_Scan_Features.csv`、`Pooled_Transition_Matrices.csv`、个人临床关联中间表及带路径的 SHA256。公开目录保存模板、群体统计、聚合图表和收据摘要。
