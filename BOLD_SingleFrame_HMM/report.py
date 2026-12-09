"""Create and independently check the group-level single-frame results."""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.stats import false_discovery_control
from PIL import Image
from run import ROOT, WS, OUT, PRIVATE, IDX, ROIS, CONFIG


def table(frame):
    def fmt(value):
        if isinstance(value,(float,np.floating)):
            return f"{value:.5g}" if np.isfinite(value) else "NA"
        return str(value)
    lines=["| "+" | ".join(map(str,frame.columns))+" |","|"+"|".join(["---"]*len(frame.columns))+"|"]
    lines.extend("| "+" | ".join(fmt(v) for v in row)+" |" for row in frame.itertuples(index=False,name=None))
    return "\n".join(lines)


def spatial(model):
    figdir=ROOT/"figures"
    figdir.mkdir(exist_ok=True)
    centers=pd.DataFrame(model["center"].T,index=ROIS,columns=["S1","S2","S3","S4"])
    centers.to_csv(OUT/"State_BOLD_Means.csv",index_label="AAL78")
    atlas=pd.read_csv(WS/"WEiDA_Independent_20261207/AAL1ctx_MNI.csv").set_index("Name").loc[ROIS]
    fig,axes=plt.subplots(1,4,figsize=(13,4.3),layout="constrained")
    lim=abs(centers.to_numpy()).max()
    for state,ax in enumerate(axes,1):
        dots=ax.scatter(atlas.R,atlas.A,c=centers[f"S{state}"],cmap="RdBu_r",vmin=-lim,vmax=lim,s=45,edgecolors=".4",linewidths=.4)
        ax.set(aspect="equal",xlabel="MNI x (mm)",ylabel="MNI y (mm)",title=f"S{state}")
    fig.colorbar(dots,ax=axes,label="Posterior-weighted BOLD (filtered export units)",shrink=.8)
    fig.savefig(figdir/"BOLD_Means.png",dpi=180);plt.close(fig)
    for key in ("cov","corr"):
        matrices=model[key]
        lim=1 if key=="corr" else abs(matrices).max()
        fig,axes=plt.subplots(2,2,figsize=(8,7),layout="constrained")
        for i,ax in enumerate(axes.flat):
            matrix=matrices[i]
            pd.DataFrame(matrix,index=ROIS,columns=ROIS).to_csv(OUT/f"S{i+1}_{key}.csv",index_label="AAL78")
            im=ax.imshow(matrix,cmap="RdBu_r",vmin=-lim,vmax=lim,interpolation="nearest")
            ax.set(title=f"S{i+1}",xlabel="AAL78 column",ylabel="AAL78 row")
        fig.colorbar(im,ax=axes,label=key,shrink=.8);fig.savefig(figdir/f"{key}.png",dpi=150);plt.close(fig)
    return centers


def render():
    model=np.load(OUT/"State_Model.npz")
    centers=spatial(model)
    starts=pd.read_csv(OUT/"Initializations.csv")
    matches=pd.read_csv(OUT/"Seed_Matching.csv")
    groups=pd.read_csv(OUT/"Group_Statistics.csv")
    motor=pd.read_csv(OUT/"Motor_Spearman.csv")
    cohort=pd.read_csv(OUT/"Cohort.csv")
    primary=motor[(motor.decoder=="soft")&(motor.endpoint=="total")].sort_values(["source","target"])
    secondary=motor[(motor.decoder=="soft")&(motor.endpoint!="total")]
    selected=int(model["selected_seed"])
    best=starts.set_index("seed").loc[selected]
    states=[]
    for col in centers:
        s=centers[col]
        describe=lambda names:", ".join(f"{roi} ({s[roi]:+.3f})" for roi in names)
        states.append([col,best["FO_"+col],s.mean(),describe(s.nlargest(3).index),describe(s.nsmallest(3).index)])
    blocks=[]
    for contrast in ("ON-OFF","OFF-HC"):
        part=groups[(groups.metric=="soft")&(groups.contrast==contrast)]
        arr=part.set_index("label").mean_difference
        mat=pd.DataFrame([[arr[f"S{a}-S{b}"] for b in range(1,5)] for a in range(1,5)],columns=centers.columns)
        mat.insert(0,"起点 / 终点",centers.columns)
        blocks.append("### "+contrast+"\n\n"+table(mat))
    summary=groups[groups.metric!="hard"].groupby(["contrast","metric"]).agg(检验数=("q","size"),通过数=("q",lambda q:q.lt(.05).sum()),最小q=("q","min")).reset_index()
    statcols=["metric","contrast","label","n_a","n_b","mean_difference","ci95_low","ci95_high","standardized_effect","raw_p","q"]
    sig=groups[(groups.metric!="hard")&groups.q.lt(.05)]
    clincols=["source","target","n","rho","p","q_bh16"]
    secsum=secondary.groupby("endpoint").agg(有效n最小=("n","min"),有效n最大=("n","max"),最小p=("p","min"),最小BH16q=("q_bh16","min"),最小BH64q=("q_secondary_bh64","min")).reset_index()
    hit=secondary[secondary.q_bh16.lt(.05)]
    status="未发现通过校正的主要组间比较。" if sig.empty else f"共有 {len(sig)} 项主要组间检验通过各自的 BH 校正。"
    val=validate(model,groups,motor,starts,matches)
    text=f"""# STN-DBS 单帧 BOLD-HMM 实验

{status} 软转移变化与 33 项运动总分改善的 16 项相关中，{primary.q_bh16.lt(.05).sum()} 项通过 BH16。

## 数据与模型

以 65 次扫描的全部 **11,900 × 78** 个实值输入（行=单帧，列=AAL78 ROI）拟合一套 K=4 模型。双侧 STN-DBS 的 25 名患者各有 ON、OFF，一人一次的 HC 有 15 名。TR 为 2.1 秒，原时钟 210 TR。冻结清单的 SHA-256、105 端传输记录、ROI 列序、物理帧、FD 掩码和原始偏移均逐扫描核对。三次扫描缺失原始首帧。组别和量表均未用于训练或选模。

{table(cohort)}

原 basic36_sm6 CSV 已完成上游 0.01–0.08 Hz 处理、混杂回归、6 mm 平滑及 ROI 导出标准化，位于 WEiDA 第二次滤波之前。复用原 input_data.transform(x, "F0")，对物理连续段线性去趋势、去均值，然后二阶 Butterworth 0.04–0.07 Hz 双向滤波（padlen=12），仅一次。之后应用冻结 FD 掩码。来源审计支持该处理历史，历史容器精确版本仍未知。由此每个 HMM 观测只含当前 TR 的实值 BOLD；滤波本身仍使用相邻时间点。全组有效帧共同估计列均值和总体标准差。

按 {val['segments']} 个连续片段分别重置 HMM，含 {val['singletons']} 个单帧段。有效转移机会 {val['opportunities']}。先验采用 0.975 倍全组协方差加 0.025 倍单位阵的收缩目标，ν₀=80，每状态独立学习 78 维均值和完整协方差。沿用基线变分更新、前向后向、Viterbi、10 个种子、150 次迭代上限和每帧 ELBO 增量阈值 0.0001。合格需收敛、最低 FO≥1% 且条件数有限。取最大 ELBO，在相差 1 以内按跨种子后验相关中位数择优。

{starts.eligible.sum()}/10 个种子合格。选中 {selected}，迭代 {int(best.iterations)} 次，ELBO {best.elbo:.2f}。45 对初始化用原单位状态中心相关做一对一匹配；180 个状态对的中心 r 中位数 {matches.center_r.median():.3f}（范围 {matches.center_r.min():.3f} 至 {matches.center_r.max():.3f}），后验时序 r 中位数 {matches.posterior_r.median():.3f}（范围 {matches.posterior_r.min():.3f} 至 {matches.posterior_r.max():.3f}）。匹配后 FO 绝对差中位数 {(matches.fo_a-matches.fo_b).abs().median():.3f}。每次拟合占比与逐对匹配见 [初始化表](../results/Initializations.csv)及[匹配表](../results/Seed_Matching.csv)。

## 四个状态的 BOLD 空间特征

下表取每态后验加权的原输入均值。高、低列按带符号数值排序，单位为经过窄带滤波的导出 BOLD 单位。全组 FO 按有效帧加权。状态编号限于本模型。

{table(pd.DataFrame(states,columns=['状态','全组 FO','78区均值','最高三个 ROI','最低三个 ROI']))}

![四态平均 BOLD 空间图](../figures/BOLD_Means.png)

[78 区完整均值](../results/State_BOLD_Means.csv) · [原输入尺度的协方差图](../figures/cov.png) · [状态相关矩阵图](../figures/corr.png)。矩阵来自拟合的状态观测分布，逐态带 ROI 标签的 CSV 在 results 目录中。

## 组间比较

FO 为后验概率均值，驻留时间按 Viterbi 的同段连续访问计算秒数，没有访问时缺失。主转移逐扫描累加相邻帧联合后验 ξ，含自转移，零分母行缺失。两套差值矩阵均按人计算，行是起点，列是终点，单位为概率。ON−OFF 使用完整患者对，OFF−HC 使用组内扫描均值之差。

{chr(10).join(blocks)}

FO、驻留分别 BH4，两套对比各自的 16 条边 BH16。依据冻结规范，配对差通过正态性检验时用配对 t，否则用 Wilcoxon；独立组均通过时用 Welch t，否则用 Mann–Whitney。均值差 95% CI 来自 9999 次被试级 bootstrap，效应量为配对 d_z 或独立组 Hedges g。

{table(summary)}

{table(sig[statcols]) if len(sig) else '各项主要比较 q 均≥0.05。'} 完整检验（含有效 n、效应量、CI、p、q 及硬转移结果）见 [Group_Statistics.csv](../results/Group_Statistics.csv)。

## 运动评分

每位患者每条边贡献一个 ON−OFF 概率变化，临床改善为 OFF−ON 减分。主要结局为 33 项总分，按患者做双侧 Spearman，16 条路径共同 BH16。冻结时间审计中，21 对两端均确认同日，2 对至少一端跨日，2 对未完整确认；同一次访视在两端都得到确认的为 0 对。

{table(primary[clincols])}

次要终点各自 BH16，并附四终点合并 BH64。gait_balance 对应步态平衡，rigidity 对应强直，tremor 对应震颤，bradykinesia 对应运动迟缓。

{table(secsum)}

{table(hit[['endpoint',*clincols,'q_secondary_bh64']]) if len(hit) else '四个次要终点均无路径通过分项 BH16。'} [全部逐边运动关联和硬路径敏感性](../results/Motor_Spearman.csv)。

## 验证与运行

核实 65 份逐 TR 后验、Viterbi 和转移输出，原始时钟与冻结掩码一致。独立复算转移机会及 BH 校正，并验证四个协方差正定、相关对角线为 1。个体记录仅存 private。与上一项相位 TDE-HMM 同时存在输入表征和观测窗口差异，两实验结果不能单独用于估计时间嵌入的作用。本次为同队列探索分析。

从 BOLD_SingleFrame_HMM 目录运行：

```powershell
python -B run.py
python -B report.py
```

使用基线本地数据清单、工具箱和冻结数据目录。WEIDA_WORKSPACE 默认取检出根目录的上一级。软件环境与依赖沿用[基线记录](../../BOLD_Phase_WEiDA_TDE_HMM/logs/Environment.json)。
"""
    reports=ROOT/"reports";reports.mkdir(exist_ok=True)
    path=reports/"BOLD_SingleFrame_HMM_Main_Report.md"
    path.write_text(text,encoding="utf8")
    print(val,path)


def validate(model,groups,motor,starts,matches):
    assert len(starts)==10 and starts.seed.tolist()==CONFIG["seeds"] and len(matches)==180
    assert len(groups)==80 and len(motor)==160
    for _,part in groups.groupby(["metric","contrast"]):
        good=part.raw_p.notna()
        np.testing.assert_allclose(part.q[good],false_discovery_control(part.raw_p.fillna(1))[good],atol=1e-10)
    for _,part in motor.groupby(["decoder","endpoint"]):
        good=part.p.notna()
        np.testing.assert_allclose(part.q_bh16[good],false_discovery_control(part.p.fillna(1))[good],atol=1e-10)
    dataset=np.load(PRIVATE/"inputs.npz");lens=dataset["lengths"]
    opportunities=0
    for i,r in enumerate(IDX.itertuples()):
        with np.load(PRIVATE/"scans"/f"{r.scan_id}.npz") as s:
            valid=s["valid"]
            np.testing.assert_array_equal(np.flatnonzero(valid),dataset["clock"][dataset["clock"][:,0]==i,1])
            np.testing.assert_array_equal(s["viterbi"]>0,valid)
            np.testing.assert_array_equal(np.isfinite(s["gamma"]).all(1),valid)
            np.testing.assert_allclose(s["gamma"][valid].sum(1),1)
            count=int(np.count_nonzero(valid[:-1]&valid[1:]))
            assert count==s["hard_counts"].sum()
            np.testing.assert_allclose(s["soft_counts"].sum(),count)
            opportunities+=count
    assert opportunities==11900-len(lens) and dataset["raw"].shape==(11900,78)
    for file in (ROOT/"figures").glob("*.png"):
        with Image.open(file) as image:image.verify()
    np.linalg.cholesky(model["cov"])
    return dict(segments=len(lens),singletons=int((lens==1).sum()),opportunities=opportunities)


if __name__=="__main__":
    render()
