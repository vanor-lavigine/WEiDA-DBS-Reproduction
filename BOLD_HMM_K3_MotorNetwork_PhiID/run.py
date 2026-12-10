"""End-to-end CPU rerun on a local checkout with the original private archives."""
from shared import *
import subprocess
import importlib.metadata as meta
from concurrent.futures import ThreadPoolExecutor

def run(name):
    t=time.perf_counter()
    subprocess.run([sys.executable,'-B','-X','utf8','-u',name+'.py'],cwd=ROOT,check=True)
    return round(time.perf_counter()-t,3)

def restore_inventory():
    # Reconstruct a missing local private inventory only on an exact match to its frozen digest.
    if not (OUT/'Freeze.json').exists() or (P/'input_sha256.csv').exists():
        return
    files=[x for x in BASE.rglob('*') if x.is_file() and '__pycache__' not in x.parts]
    files.extend([CLIN,ROI,STAB,ROOT/'config.yaml',ROOT/'Protocol.md',ROOT/'freeze.py',ROOT/'shared.py'])
    files.extend(OUT/k for k in ['Motor_ROI_Definition.csv','Motor_ROI_Pair_Mapping.csv','Network_Pair_Counts.csv'])
    target=P/'candidate_sha256.csv'
    csv([dict(file=x.relative_to(WS).as_posix(),sha256=sha(x),bytes=x.stat().st_size) for x in sorted(set(files))],target)
    check(sha(target)==get(OUT/'Freeze.json')['inventory_sha256'],'restore the original private inventory and exact sources')
    target.replace(P/'input_sha256.csv')

def main():
    start=time.perf_counter()
    t0=now()
    restore_inventory()
    timings={'freeze':run('freeze'),'aggregate':run('aggregate')}
    # Independent computations use immutable inputs and disjoint tables. Run serially
    # here because their tiny runtime log is a single shared JSON document.
    for name in ['inference','spatial','validate','figures','reports']:
        timings[name]=run(name)
    seconds=time.perf_counter()-start
    versions={v:meta.version(v) for v in ['numpy','scipy','pandas','statsmodels','matplotlib','threadpoolctl','pyyaml','Pillow']}
    record=dict(started=t0,finished=now(),seconds=round(seconds,3),subprocesses=timings,
                python=sys.version.split()[0],libraries=versions)
    js(record,OUT/'Execution.json')
    doc=f"""# 运行和复现

STN-DBS ThreeFrame K3 Motor Network-specific PhiID

- 仓库为 vanor-lavigine/stn-brain-states，分支为 {get(OUT/'Freeze.json')['branch']}。
- 原始版本为 {CFG['reference']}。输入指纹为 {CFG['fingerprint']}。
- 预先冻结于 {get(OUT/'Freeze.json')['frozen']}，输入、方案和统计配置摘要见 [Freeze.json](results/Freeze.json)。原实验的生成时版本与结果发布版本分开记录。
- 最后一次完整执行由 {t0} 开始，于 {record['finished']} 生成报告。各子进程合计约 {seconds:.2f} 秒，含启动及绘图开销，交付检查另计。明细见 [Execution.json](results/Execution.json)。

## 本地输入

使用原项目的工作区布局。默认取 Git 仓库父目录，可设置 WEIDA_WORKSPACE 为该目录。原实验的 private 目录需与本轮的父目录同在，包含扫描归档、逐对后验、检查点、原始输入清单、临床配对索引和构建文件。临床表取自 WEiDA-Behavior-ON-OFF 树中的 round6_senior105_window。顺序表来自 WEiDA-TDE-HMM-Checkout。完整相对路径与文件 SHA256 只存于本地 private/input_sha256.csv。只含群体结果的 Git 副本可阅读报告，重算还需原私有数据。缺失本地清单时，只接受与预先锁定摘要一致的重建清单。

## 命令

从仓库根目录执行。使用 Python {record['python']}、Microsoft YaHei 字体及 Poppler 的 pdfinfo、pdftoppm。统计和绘图全部用 CPU。不会启动 HMM 训练、解码、混合模型拟合或 Sobol 积分。

~~~powershell
Set-Location -LiteralPath 'BOLD_HMM_K3_MotorNetwork_PhiID'
python -B -X utf8 -u run.py
~~~

实际步骤依次为以下命令。推荐使用上方入口以同步生成本页与运行记录。

~~~powershell
""" + '\n'.join('python -B -X utf8 -u '+k+'.py' for k in [*timings,'delivery']) + """
~~~

## 运行环境

""" + '\n'.join('- '+k+' '+v for k,v in versions.items()) + """

## 验证和文件范围

1. freeze 验证 Git 对象并锁定输入。已有冻结清单时逐文件校验。
2. aggregate 核查后验、时间边界、临床身份、矩阵及数学恒等式。inference 和 spatial 生成病人层面的置换统计与空间参照。
3. validate 以 SciPy、statsmodels 及独立秩算法复算统计。figures 与 reports 从验收后的结果生成群体图文及本地配对图。
4. delivery 检查全套群体结果、表格与主报告一致性、图册页面、链接、隐私和原输入摘要。群体产物清单及 SHA256 见 results/Delivery_SHA256.csv，清单本身除外。
5. 初次复核发现留一相关精确零值附近的舍入影响，已修正并全量重验。四组患者配对图、逐人数据、抽样明细与数值缓存均保留在 private。

[主报告](reports/MotorNetwork_PhiID_Main_Report.md) · [质量核验](reports/MotorNetwork_PhiID_QC_Report.md) · [图册索引](results/Figure_Index.csv)
"""
    (ROOT/'Run.md').write_text(doc,encoding='utf-8')
    run('delivery')
    print('Completed',round(time.perf_counter()-start,2),'s',REP/'MotorNetwork_PhiID_Main_Report.md')
if __name__=='__main__':
    main()
