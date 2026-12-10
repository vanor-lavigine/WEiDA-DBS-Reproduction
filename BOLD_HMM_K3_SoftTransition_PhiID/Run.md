# 联合后验软转移与 ΦID 运行记录

项目 vanor-lavigine/stn-brain-states，分支 experiment/weida-tde-hmm-20261208。实验目录为 BOLD_HMM_K3_SoftTransition_PhiID。启动时工作树的提交为 04743907d438612cc21c7a3fc0c6874dd4ee07fc，历史硬发生率参照为 0347e34031a3d3bc4b7360023d2f6fc05b6583a6。

## 本机执行命令

从实验目录运行，Python 为 G:/anaconda/python.exe（3.12.7），hmmlearn 为原项目冻结的 0.3.3。全量积分使用 RTX 5090、CUDA 12.8、MSVC 14.43 和双精度计算。

```powershell
python -B -X utf8 -u restore.py
Push-Location private/build
nvcc -O3 -arch=sm_120 --shared --cudart static --compiler-bindir 'C:/Program Files (x86)/Microsoft Visual Studio/2022/BuildTools/VC/Tools/MSVC/14.43.34808/bin/Hostx64/x64' -o mixture.dll ../../mixture.cu
Pop-Location
python -B -X utf8 -u test_numerics.py
python -B -X utf8 -u run.py
python -B -X utf8 -u precision.py
python -B -X utf8 -u summarize.py
python -B -X utf8 figures.py
python -B -X utf8 -u reports.py
python -B -X utf8 -u verify.py
```

## 执行顺序与断点

1. restore.py 先记录配置、代码和 223 个输入及依赖文件的 SHA256。按固定设置恢复全队列模型并保存完整后验，计算原队列 50 次扫描的硬软发生率、条件概率和临床统计。初次运行通过一致性检查后，保存函数的路径参数名与 Viterbi 路径字段冲突，未写成 checkpoint。修正参数名后以同一设置再次恢复、保存并读回。成功生成的这份后验用于所有后续分析。
2. 在 private/build 编译 mixture.cu。沙箱内 Visual Studio 编译环境初始化受限，改用获准的本机编译命令。编译结果仅保存在本地。
3. run.py 回读已核验的 checkpoint，执行 12 项测试和 50 次扫描的预定三对试算。主试算通过后自动执行 3,003 对。每扫描按 256 对分块，指纹包含输入清单、checkpoint、配置、核心代码和编译库。中断后重复运行即可复用匹配的块，结果逐文件原子写入。
4. precision.py 延长全量 Sobol 序列，各格各扰乱至少 4,096 点，输出单独精度复核。summarize.py 对所有扫描统一取有效脑区对交集，生成临床关联和数值稳定性统计。figures.py 与 reports.py 生成群体图表和报告，verify.py 独立回读核对文件、概率与统计。

## 输入依赖与结果位置

代码以仓库上一级为本地研究工作区。冻结拟合和逐扫描路径来自 STN-HMM-Reports-Checkout，实值三帧缓存来自 STN-ThreeFrame-Checkout。WEiDA-TDE-HMM-Checkout 提供原推断程序、依赖和单帧实值缓存。原 OAS 代码及六项历史测试从本地 STN-HMM-Reports-Checkout/BOLD_HMM_K3_PhiID 读取。共用输入的路径和哈希可查 private/input_sha256.csv。

- [八份报告的总入口](reports/SoftPhiID_Main_Results.md) · [全量运行状态](results/status.json) · [精度复核状态](results/precision_status.json) · [最终验证](results/run_status.json)
- [分析前代码清单](results/code_analysis.json) · [最终代码清单](results/code_final.json) · [输入摘要](results/input_manifest.json) · [群体文件哈希](results/output_sha256.csv)
- private/complete_vb_posterior.npz 包含变分参数、log ξ、ξ、γ、原始路径及中心时钟。private/scans 下每次扫描的入口文件保留当前和下一中心的实值信号、状态组合及权重，后缀 _PhiID.npz 的文件保存结果矩阵和数值误差。
- private/pilot.csv、private/pilot.npz 和 private/pilot_cell_quality.csv 按同一试算顺序记录估计及诊断。private/scan_archive_hashes.csv 给出主估计和精度复核的逐扫描文件哈希。患者级散点图位于 private/figures/S3S2_Motor_Scatter.png。
