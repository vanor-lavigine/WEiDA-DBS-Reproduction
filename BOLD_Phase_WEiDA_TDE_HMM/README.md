# STN-DBS 相对相位 WEiDA-TDE-HMM

从冻结 AAL78 相位与矩阵复现。工作目录取本目录，WEIDA_WORKSPACE 指向保存以往实验的本地数据根目录；当本检出位于根目录之下时自动推断。需要原文件访问权限。软件版本见 logs/Environment.json。不要将 private 或逐患者清单上传。

```powershell
$env:PYTHONUTF8='1'
python -m pip install --no-deps --target .deps hmmlearn==0.3.3
python -B -m unittest discover -s tests -v
python -B scripts/prepare.py
python -B scripts/fit.py pilot_identity main ref2 raw five k3 k5 no_near
python -B scripts/outcomes.py
python -B scripts/figures.py
python -B scripts/report.py
python -B scripts/verify.py
```

每个模型配置有独立目录。private/fits/<配置>/input.npz 保存原单位和标准化的嵌入、列均值和标准差、分段长度和映射。映射的扫描行号、TR 索引均从零开始，逐扫描输出的 original_tr 从 1 开始。每个种子 NPZ 包含完整参数、后验、ξ、Viterbi 和逐迭代证据。private/decoded/<配置>/<扫描>.npz 将后验和状态还原到 210 TR，硬状态 1–K，0 为无中心；无效后验为 NaN。源帧无后继时 ξ 为零，不计转移。private/scans/<扫描>/ 保存原始和对齐特征向量及两个有效性掩码。private/Clinical_Timing.csv 为个体时间匹配记录。

结果入口为 [主报告](reports/WEiDA_TDE_HMM_Main_Report.md)、[方法](reports/WEiDA_TDE_HMM_Methods.md)、[验证](reports/WEiDA_TDE_HMM_Validation.md) 和 [统计](reports/WEiDA_TDE_HMM_Statistical_Report.md)。筛选模型不使用临床结果。公开可分享部分仅包含实现和群体汇总。
