# 运行和复现

STN-DBS ThreeFrame K3 Motor Network-specific PhiID

- 仓库为 vanor-lavigine/stn-brain-states，分支为 experiment/weida-tde-hmm-20261208。
- 原始版本为 18da1fd0e9965090290e5a22e5870182b3615fc0。输入指纹为 5060f1d8caa5d3aaa2684266c8158e6d6918cfd915d9136c4b66fa2fce8e70a1。
- 预先冻结于 2026-12-10T16:49:22+08:00，输入、方案和统计配置摘要见 [Freeze.json](results/Freeze.json)。原实验的生成时版本与结果发布版本分开记录。
- 最后一次完整执行由 2026-12-10T17:06:07+08:00 开始，于 2026-12-10T17:06:40+08:00 生成报告。各子进程合计约 33.09 秒，含启动及绘图开销，交付检查另计。明细见 [Execution.json](results/Execution.json)。

## 本地输入

使用原项目的工作区布局。默认取 Git 仓库父目录，可设置 WEIDA_WORKSPACE 为该目录。原实验的 private 目录需与本轮的父目录同在，包含扫描归档、逐对后验、检查点、原始输入清单、临床配对索引和构建文件。临床表取自 WEiDA-Behavior-ON-OFF 树中的 round6_senior105_window。顺序表来自 WEiDA-TDE-HMM-Checkout。完整相对路径与文件 SHA256 只存于本地 private/input_sha256.csv。只含群体结果的 Git 副本可阅读报告，重算还需原私有数据。缺失本地清单时，只接受与预先锁定摘要一致的重建清单。

## 命令

从仓库根目录执行。使用 Python 3.12.7、Microsoft YaHei 字体及 Poppler 的 pdfinfo、pdftoppm。统计和绘图全部用 CPU。不会启动 HMM 训练、解码、混合模型拟合或 Sobol 积分。

~~~powershell
Set-Location -LiteralPath 'BOLD_HMM_K3_MotorNetwork_PhiID'
python -B -X utf8 -u run.py
~~~

实际步骤依次为以下命令。推荐使用上方入口以同步生成本页与运行记录。

~~~powershell
python -B -X utf8 -u freeze.py
python -B -X utf8 -u aggregate.py
python -B -X utf8 -u inference.py
python -B -X utf8 -u spatial.py
python -B -X utf8 -u validate.py
python -B -X utf8 -u figures.py
python -B -X utf8 -u reports.py
python -B -X utf8 -u delivery.py
~~~

## 运行环境

- numpy 1.26.4
- scipy 1.13.1
- pandas 2.2.2
- statsmodels 0.14.2
- matplotlib 3.9.2
- threadpoolctl 3.5.0
- pyyaml 6.0.1
- Pillow 10.4.0

## 验证和文件范围

1. freeze 验证 Git 对象并锁定输入。已有冻结清单时逐文件校验。
2. aggregate 核查后验、时间边界、临床身份、矩阵及数学恒等式。inference 和 spatial 生成病人层面的置换统计与空间参照。
3. validate 以 SciPy、statsmodels 及独立秩算法复算统计。figures 与 reports 从验收后的结果生成群体图文及本地配对图。
4. delivery 检查全套群体结果、表格与主报告一致性、图册页面、链接、隐私和原输入摘要。群体产物清单及 SHA256 见 results/Delivery_SHA256.csv，清单本身除外。
5. 初次复核发现留一相关精确零值附近的舍入影响，已修正并全量重验。四组患者配对图、逐人数据、抽样明细与数值缓存均保留在 private。

[主报告](reports/MotorNetwork_PhiID_Main_Report.md) · [质量核验](reports/MotorNetwork_PhiID_QC_Report.md) · [图册索引](results/Figure_Index.csv)
