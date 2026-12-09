"""Summarize the selected fit and compare existing decoded single-frame observations."""
import os
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.optimize import linear_sum_assignment
from scipy.stats import false_discovery_control
from run import ROOT, BASE, WS, PRIVATE, OUT, IDX, ROIS, normalize


def md(frame):
    def display(v):
        if isinstance(v,(float,np.floating)):
            return f"{v:.4g}" if np.isfinite(v) else "NA"
        return str(v)
    head="| "+" | ".join(frame.columns)+" |"
    rows=["| "+" | ".join(map(display,row))+" |" for row in frame.itertuples(index=False,name=None)]
    return "\n".join([head,"|"+"---|"*len(frame.columns),*rows])


def spatial(model):
    folder=ROOT/"figures"
    folder.mkdir(exist_ok=True)
    means=model['center'].reshape(4,3,78)
    atlas=pd.read_csv(WS/"WEiDA_Independent_20261207/AAL1ctx_MNI.csv").set_index("Name").loc[ROIS]
    fig,axes=plt.subplots(4,3,figsize=(9,12),layout="constrained")
    lim=abs(means).max()
    values=[];descriptions=[]
    for k in range(4):
        row=[f"S{k+1}"]
        for j,lag in enumerate([-1,0,1]):
            v=means[k,j]
            values.append(pd.Series(v,index=ROIS,name=f"S{k+1}_lag{lag:+d}"))
            ax=axes[k,j]
            points=ax.scatter(atlas.R,atlas.A,c=v,cmap="RdBu_r",vmin=-lim,vmax=lim,s=35,linewidths=.35,edgecolors=".4")
            ax.set(aspect="equal",title=f"S{k+1}   t{lag:+d}",xticks=[],yticks=[])
            hi=np.argmax(v);lo=np.argmin(v)
            row.append(f"{ROIS[hi]} {v[hi]:+.3f} / {ROIS[lo]} {v[lo]:+.3f}")
        delta=means[k,2]-means[k,0]
        row.append(f"{ROIS[np.argmax(delta)]} {delta.max():+.3f} / {ROIS[np.argmin(delta)]} {delta.min():+.3f}")
        descriptions.append(row)
    fig.colorbar(points,ax=axes,label="Mean filtered BOLD (export units)",shrink=.75)
    fig.savefig(folder/"BOLD_three_lags.png",dpi=170);plt.close(fig)
    pd.concat(values,axis=1).to_csv(OUT/"State_Means.csv",index_label="AAL78")
    labels=[f"t{lag:+d}:{roi}" for lag in (-1,0,1) for roi in ROIS]
    fig,axes=plt.subplots(2,2,figsize=(9,8),layout="constrained")
    lim=np.max(abs(model['cov']))
    for k,ax in enumerate(axes.flat):
        cov=model['cov'][k]
        pd.DataFrame(cov,index=labels,columns=labels).to_csv(OUT/f"S{k+1}_Covariance.csv")
        im=ax.imshow(cov,cmap="RdBu_r",vmin=-lim,vmax=lim,interpolation="nearest")
        for boundary in [77.5,155.5]:
            ax.axhline(boundary,color=".3",linewidth=.6);ax.axvline(boundary,color=".3",linewidth=.6)
        ax.set(title=f"S{k+1}",xticks=[38.5,116.5,194.5],yticks=[38.5,116.5,194.5],
               xticklabels=["t-1","t","t+1"],yticklabels=["t-1","t","t+1"])
    fig.colorbar(im,ax=axes,label="Model covariance in filtered export units",shrink=.75)
    fig.savefig(folder/"Covariance_blocks.png",dpi=170);plt.close(fig)
    return md(pd.DataFrame(descriptions,columns=["状态","前帧最高 / 最低","中心最高 / 最低","后帧最高 / 最低","后减前最大升 / 降"]))


def comparison():
    single=Path(os.environ.get("WEIDA_SINGLEFRAME",BASE.parent/"BOLD_SingleFrame_HMM"))/"private/scans"
    if not single.exists():return "未发现已解码的单帧实验。"
    post=[[],[]];probs=[[],[]];nm=0
    for row in IDX.itertuples():
        filename=f"{row.scan_id}.npz"
        with np.load(PRIVATE/"scans"/filename) as tri,np.load(single/filename) as one:
            mask=tri['valid']&one['valid']
            assert np.array_equal(mask,tri['valid'])
            adjacent=mask[:-1]&mask[1:];nm+=adjacent.sum()
            for i,data in enumerate([tri,one]):
                post[i].append(data['gamma'][mask])
                count=data['xi'][:-1][adjacent].sum(0)
                np.testing.assert_allclose(count.sum(),adjacent.sum())
                probs[i].append(normalize(count))
    assert nm==11081
    ga,gb=map(np.concatenate,post)
    sims=np.corrcoef(ga.T,gb.T)[:4,4:]
    _,order=linear_sum_assignment(-sims)
    matrix=pd.DataFrame(sims,index=[f"三帧 S{i}" for i in range(1,5)],columns=[f"单帧 S{i}" for i in range(1,5)])
    matrix.to_csv(OUT/"Cross_Model_Posterior_r.csv")
    a,b=map(np.asarray,probs);b=b[:,order][:,:,order]
    def difference(arr):
        on=IDX.index[IDX.condition.eq("ON")];off=IDX.index[IDX.condition.eq("OFF")]
        by_id=dict(zip(IDX.subject.loc[off],off))
        paired=[by_id[s] for s in IDX.subject.loc[on]]
        return np.nanmean(arr[on]-arr[paired],axis=0)
    ad,bd=difference(a),difference(b)
    pairs=pd.DataFrame([dict(三帧=f"S{i+1}",单帧=f"S{j+1}",后验r=sims[i,j],三帧FO=ga[:,i].mean(),单帧FO=gb[:,j].mean()) for i,j in enumerate(order)])
    pairs.to_csv(OUT/"Cross_Model_Match.csv",index=False)
    changes=pd.DataFrame([(f"S{i+1}→S{j+1}",100*ad[i,j],100*bd[i,j]) for i,j in np.ndindex(4,4)],columns=["三帧标签","三帧变化百分点","匹配单帧变化百分点"])
    changes.to_csv(OUT/"Cross_Model_ON_OFF.csv",index=False)
    offdiag=~np.eye(4,dtype=bool)
    examples=[]
    for name,values in [('三帧',ad),('单帧',bd)]:
        a1,b1=np.unravel_index(np.argmax(np.where(offdiag,values,-np.inf)),(4,4))
        a2,b2=np.unravel_index(np.argmin(np.where(offdiag,values,np.inf)),(4,4))
        examples.append(f"{name}最大非自转移增加为 S{a1+1}→S{b1+1}（{100*values[a1,b1]:+.2f} 个百分点），最大减少为 S{a2+1}→S{b2+1}（{100*values[a2,b2]:+.2f} 个百分点）。")
    agree=int((np.sign(ad[offdiag])==np.sign(bd[offdiag])).sum())
    return f"""使用两套既有拟合在相同的 {len(ga):,} 个中心上的后验，以 Pearson r 最大总和做一对一匹配。FO 按共同中心帧加权；两模型均只对共同的 {nm:,} 个相邻中心累加其各自的 ξ，再对患者内的转移概率差取均值。单帧后验沿用其原始完整序列拟合，没有重新训练。

{md(pairs)}

匹配后验相关范围 {sims[np.arange(4),order].min():.3f} 至 {sims[np.arange(4),order].max():.3f}。以三帧编号表示，12 条非自转移有 {agree} 条 ON−OFF 差值同号。{''.join(examples)} 两模型差值属于描述性对照，完整 16 条见[对照表](../results/Cross_Model_ON_OFF.csv)。"""


def run():
    model=np.load(OUT/"State_Model.npz")
    np.linalg.cholesky(model['cov'])
    assert model['cov'].shape==(4,234,234)
    spatial_table=spatial(model);comparison_text=comparison()
    groups=pd.read_csv(OUT/"Group_Statistics.csv")
    motor=pd.read_csv(OUT/"Motor_Spearman.csv")
    starts=pd.read_csv(OUT/"Initializations.csv")
    matches=pd.read_csv(OUT/"Seed_Matching.csv")
    selected=starts.set_index("seed").loc[int(model['selected_seed'])]
    state_stats=pd.read_csv(PRIVATE/"scan_states.csv")
    source_counts=[]
    for scan in IDX.scan_id:
        with np.load(PRIVATE/"scans"/f"{scan}.npz") as data:
            source_counts.append(data["soft_sources"])
    weak=(np.asarray(source_counts)<1).sum(axis=0)
    patterns=[]
    for state,part in state_stats.groupby("state"):
        maps=model['center'][state-1].reshape(3,78)
        rms=np.sqrt(np.mean(maps**2,axis=1))
        roi=ROIS[np.argmax(np.abs(maps[2]-maps[0]))]
        j=list(ROIS).index(roi)
        patterns.append(f"- **S{state}** 在 {int((part.visits>0).sum())}/65 次扫描出现，"
                        f"其中 {int((part.visits>=2).sum())} 次至少两次进入。"
                        f"前后帧空间相关 r={np.corrcoef(maps[0],maps[2])[0,1]:.2f}，"
                        f"三帧空间均方根依次为 {rms[0]:.4f}、{rms[1]:.4f}、{rms[2]:.4f}。"
                        f"前后变化最大的 {roi} 依次为 {maps[0,j]:+.4f}、{maps[1,j]:+.4f}、{maps[2,j]:+.4f}。")
    assert len(starts)==10 and len(matches)==180 and len(groups)==80 and len(motor)==160
    for frame,keys,p,q in [(groups,['metric','contrast'],'raw_p','q'),(motor,['decoder','endpoint'],'p','q_bh16')]:
        for _,fam in frame.groupby(keys):
            ok=fam[p].notna()
            np.testing.assert_allclose(fam.loc[ok,q],false_discovery_control(fam[p].fillna(1))[ok],atol=1e-10)
    primary=groups[groups.metric!='hard']
    blocks=[]
    for contrast in ["ON-OFF","OFF-HC"]:
        part=groups[(groups.metric=='soft')&(groups.contrast==contrast)].copy()
        for column in ['mean_difference','ci95_low','ci95_high']:
            part[column]*=100
        part=part[['label','n_a','n_b','mean_difference','ci95_low','ci95_high','standardized_effect','raw_p','q']]
        part.columns=['边','n A','n B','差值(pp)','CI下(pp)','CI上(pp)','效应量','p','q']
        vals=part.set_index('边')['差值(pp)']
        matrix=pd.DataFrame([[vals[f'S{i}-S{j}'] for j in range(1,5)] for i in range(1,5)],columns=['S1','S2','S3','S4'])
        matrix.insert(0,'来源 / 去向',['S1','S2','S3','S4'])
        matrix.to_csv(OUT/f"{contrast}_Transition_pp.csv",index=False)
        blocks.append("### "+contrast+"\n\n"+md(matrix)+"\n\n"+md(part))
    summary=primary.groupby(['contrast','metric']).agg(原始p小于005=('raw_p',lambda s:s.lt(.05).sum()),校正q小于005=('q',lambda s:s.lt(.05).sum()),最小q=('q','min')).reset_index()
    total=motor[(motor.decoder=='soft')&(motor.endpoint=='total')]
    sec=motor[(motor.decoder=='soft')&(motor.endpoint!='total')]
    phit=primary[primary.q.lt(.05)]
    cols=['source','target','n','rho','p','q_bh16']
    best=total.loc[total.p.idxmin()]
    text=f"""# STN-DBS 三帧 BOLD-TDE-HMM

模型在同一队列中估计了四种反复出现的状态。四个状态各自占 {', '.join(f'{selected[f"FO_S{k}"]:.1%}' for k in range(1,5))} 的后验时间。两套比较中有 {len(phit)} 项主要组间指标通过各自的 BH 校正；与总运动改善相关的 16 条软转移有 {int(total.q_bh16.lt(.05).sum())} 条通过 BH16。状态可重复性见下文的跨种子匹配。

## 输入、时钟与拟合

冻结 25 名患者的 ON/OFF 配对和 15 名 HC。每扫描 210 个原始 TR、TR=2.1 秒。读取 AAL78 basic36_sm6 CSV，以冻结清单和归档记录核查 SHA256、身份、列序、行数与起始偏移。62 次扫描为 210 行，另三份 209 行回填至原始 TR2 起。冻结审计支持导出前已做 0.01–0.08 Hz 处理、混杂回归、6 mm 平滑和 ROI 标准化，CSV 位于 WEiDA 窄带滤波之前。复用原实值 F0 变换，先在物理连续段内线性去趋势和去均值，再做一次二阶 Butterworth 0.04–0.07 Hz 双向滤波（padlen=12），之后应用固定 FD 掩码。历史容器的精确镜像版本仍未知。

{md(pd.read_csv(OUT/'Cohort.csv'))}

11,900 个有效原始 TR 形成 **11,323 × 234** 实值观测。每行依次为前帧、中心帧和后帧，各 78 项；状态属于中心 TR。在扫描和缺口处重置，得到 242 条独立序列、11,081 次相邻中心转移。扫描号、三个原始 TR（从 1 开始）和段号保存在本地 private/windows.csv。三部分与滤波后的源帧逐元素核对，中心与长度也逐项对照冻结相位实验时钟。

234 列在全部中心统一标准化。每状态单独学习均值与正则化完整协方差。沿用冻结变分模型，Normal–Wishart 自由度 236，收缩目标为 0.975 倍共同协方差加 0.025 倍单位阵。本次仅运行三帧 K4。10 个随机初始化中 {starts.eligible.sum()} 个满足收敛、最低占比 1% 和有限条件数门槛。最大迭代数 150，每帧 ELBO 增量阈值 0.0001。合格解按 ELBO 选取，差值在 1 以内时按跨种子后验相关中位数择优。选中种子 {int(model['selected_seed'])}，迭代 {int(selected.iterations)} 次，ELBO {selected.elbo:.2f}。组别和评分均未参与选择。

跨种子依据中心帧的 78 维平均 BOLD 做空间相关匹配。45 对种子、180 个状态对的中心相关中位数 {matches.center_r.median():.3f}（{matches.center_r.min():.3f} 至 {matches.center_r.max():.3f}），后验时序相关中位数 {matches.posterior_r.median():.3f}（{matches.posterior_r.min():.3f} 至 {matches.posterior_r.max():.3f}），匹配后 FO 绝对差中位数 {(matches.fo_a-matches.fo_b).abs().median():.3f}。[全部初始化](../results/Initializations.csv) · [匹配明细](../results/Seed_Matching.csv)

## 四个状态的三帧空间模式

均值用各中心的状态后验加权，保留滤波后的 BOLD 导出单位。表中每态给出各帧空间极值及前后变化最大的脑区；数值为带符号均值或差值。12 张子图共用同一色标。一个三帧窗口内的图表示同一状态条件下的平均波形，不等同于三次状态切换。

{spatial_table}

{chr(10).join(patterns)}

![AAL78 三帧平均 BOLD](../figures/BOLD_three_lags.png)

完整矩阵的行列均按前、中心、后排列，各 78 维；对角三个块为帧内协方差，其余六块为跨帧协方差。已保存标准化空间及还原到导出单位的矩阵，并为每个 CSV 的行列标注时延和 ROI。[模型参数](../results/State_Model.npz) · [三帧区域均值](../results/State_Means.csv)

![分块状态协方差](../figures/Covariance_blocks.png)

## 组间比较

FO 以有效中心为分母。驻留时间按段内一次 Viterbi 连续访问的中心数乘 2.1 秒，缺少访问时为缺失。软转移在每次扫描内先累加相邻中心联合后验 ξ，再按来源行归一化。保留自转移，零来源计数行设缺失。两套转移差值以百分点（pp）呈现；ON−OFF 按患者配对求差，OFF−HC 为组均值之差。效应量分别为配对 d_z 和独立组 Hedges g，95% CI 为 9999 次被试级 bootstrap。沿用冻结统计函数，配对差正态时用配对 t，否则用 Wilcoxon，独立组均通过正态性时用 Welch t，否则用 Mann–Whitney。

{md(summary)}

四个来源状态分别在 {', '.join(str(n) for n in weak)} 次扫描中的软出发期望计数低于 1（每状态共 65 次扫描）。这些扫描保留在预设分析中。极小的正分母也会产生归一化概率，因此较大的百分点差值需结合来源计数、硬计数和校正 q 阅读。

{md(phit[['metric','contrast','label','mean_difference','raw_p','q']]) if len(phit) else 'FO、驻留时间及软转移均无指标通过对应家族校正。'} FO、驻留时间各 BH4；转移在每个对比内 BH16。下表为主分析软转移。硬解码统计和全部状态检验见[完整结果](../results/Group_Statistics.csv)。

{chr(10).join(blocks)}

## 转移与运动改善

每位患者每条边至多贡献一组 ΔP（ON−OFF）与减分（OFF−ON），采用双侧 Spearman。主终点为 33 项运动总分。原始 p 最小的是 S{int(best.source)}→S{int(best.target)}（ρ={best.rho:.3f}，n={int(best.n)}，p={best.p:.4g}，BH16 q={best.q_bh16:.4g}）。以下为软转移主分析。

{md(total[cols])}

四个次要终点分别 BH16，并附全部 64 项的 BH64。下表列出通过分项 BH16 的边。完整软硬两套结果逐项报告有效 n、ρ、p、q。[运动关联全表](../results/Motor_Spearman.csv)

{md(sec.loc[sec.q_bh16.lt(.05),['endpoint',*cols,'q_secondary_bh64']]) if sec.q_bh16.lt(.05).any() else '四个次要终点均无边通过分项 BH16。'}

## 与现有单帧模型的描述性对照

{comparison_text}

## 验证与复现

已检查每个有效中心后验之和为 1、每段末端联合后验出边为零、ξ 的两个边缘与相邻 γ 一致、逐扫描软硬转移数与相邻中心数一致，所有有定义的概率行和为 1。群体总机会等于 11,323−242=11,081。所有软硬来源计数和解码按 210 TR 存在 private/scans。报告生成时独立复核主要检验的 BH 校正并验证四个完整协方差正定。原始 BOLD 的窄带滤波与窗口重叠都会产生时间相关；本队列拟合未检验样本外预测能力。

在 BOLD_ThreeFrame_HMM 目录运行 `python -B run.py`，然后运行 `python -B report.py`。WEIDA_WORKSPACE 指向归档资料根目录，WEIDA_PHASE_BASE 可指定含冻结清单和工具箱的基线实验目录，WEIDA_SINGLEFRAME 可指定已完成的单帧目录。
"""
    path=ROOT/"reports/BOLD_ThreeFrame_HMM_Main_Report.md"
    path.parent.mkdir(exist_ok=True);path.write_text(text,encoding='utf8')
    print(path)

if __name__=='__main__':run()
