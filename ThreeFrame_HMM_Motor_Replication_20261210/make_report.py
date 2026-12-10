"""Create a separate clinical report and primary endpoint heatmaps for each cohort."""
import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager

from fit_model import ROOT, ATLAS_SIZE
from analyze_motor import EDGES

ENDPOINT={
    "total":"运动总分","gait_balance":"步态与平衡","rigidity":"强直 / 僵直","tremor":"震颤",
    "bradykinesia":"运动迟缓","axial":"中轴","bradykinesia_tremor_rigidity":"慢抖僵复合分",
    "rest_tremor":"静止性震颤","postural_tremor":"姿态性震颤","kinetic_tremor":"动作性震颤",
    "speech":"言语","facial_expression":"面部表情","arising":"起立","gait":"步态",
    "gait_freezing":"步态冻结","postural_stability":"姿势平稳度","posture":"姿势"}
CONTRAST={"ON_minus_OFF":"ON−OFF","active_post":"真刺激即刻","active_post60":"真刺激 60 分钟",
          "sham_post":"假刺激即刻","sham_post60":"假刺激 60 分钟"}
TITLE={"GPi":"GPi-DBS 三帧 K=3 HMM：脑状态转移与运动改善","tTiS":"tTiS 三帧 K=3 HMM：脑状态转移与运动改善"}
PRIMARY={"GPi":"ON_minus_OFF","tTiS":"active_post"}

def label(name,cohort):
    if name=="rigidity": return "强直" if cohort=="GPi" else "僵直"
    return ENDPOINT[name]

def num(value,places):
    return f"{value:.{places}f}" if pd.notna(value) else "NA"

def md(headers,rows):
    return "\n".join(["| "+" | ".join(headers)+" |","|"+"|".join(["---"]*len(headers))+"|"]+
                    ["| "+" | ".join(map(str,r))+" |" for r in rows])

def heatmap(cohort,atlas,data,root):
    font=Path("C:/Windows/Fonts/msyh.ttc")
    if font.exists():
        font_manager.fontManager.addfont(str(font))
        plt.rcParams["font.family"]=[font_manager.FontProperties(fname=str(font)).get_name(),"DejaVu Sans"]
    plt.rcParams["axes.unicode_minus"]=False
    ordered=[e for e in ENDPOINT if e in data.endpoint.unique()]
    records=data.set_index(["endpoint","source","target"])
    rho=np.array([[records.loc[(e,i,j),"rho"] for i,j in EDGES] for e in ordered])
    sig=np.array([[records.loc[(e,i,j),"p_holm9"]<.05 for i,j in EDGES] for e in ordered])
    fig,ax=plt.subplots(figsize=(9.4,.38*len(ordered)+1.8),constrained_layout=True)
    im=ax.imshow(rho,vmin=-1,vmax=1,cmap="RdBu_r",aspect="auto")
    for y,x in np.ndindex(rho.shape):
        v=rho[y,x]
        ax.text(x,y,(f"{v:.2f}" if np.isfinite(v) else "NA")+("*" if sig[y,x] else ""),
                ha="center",va="center",color="white" if abs(v)>.56 else "#171717",fontsize=9)
    ax.set_xticks(range(9),[f"S{i}→S{j}" for i,j in EDGES])
    ax.set_yticks(range(len(ordered)),[label(e,cohort) for e in ordered])
    ax.tick_params(length=0)
    ax.set_title(f"{cohort} · {atlas} · {CONTRAST[PRIMARY[cohort]]}    n={int(data.n.max())}",pad=13)
    ax.set_xlabel("转移发生率变化与评分改善的 Spearman ρ    * 终点内 Holm9 p < 0.05",labelpad=10)
    fig.colorbar(im,ax=ax,shrink=.8,label="Spearman ρ")
    target=root/"figures"/(atlas+"_primary.png")
    target.parent.mkdir(exist_ok=True)
    fig.savefig(target,dpi=160,bbox_inches="tight")
    plt.close(fig)

def write(cohort):
    base=ROOT/cohort
    parts=["# "+TITLE[cohort]]
    data={}
    summaries=[]
    for atlas in ATLAS_SIZE:
        folder=base/"results"/atlas
        model=json.loads((folder/"fit.json").read_text())
        data[atlas]=pd.read_csv(folder/"motor_associations_all_edges.csv")
        summaries.append([atlas,model["features"],model["n_scans"],f'{model["n_centers"]:,}',
                          model["segments"],f'{model["opportunities"]:,}',model["iterations"],
                          "已收敛" if model["converged"] else "达到迭代上限"])
    sigs=[]
    for atlas,table in data.items():
        for r in table[table.p_holm9<.05].itertuples():
            sigs.append((atlas,r))
    if cohort=="GPi":
        parts.append("26 名 GPi-DBS 患者均有 ON、OFF 影像与运动评分，两次评分均标记停药。原始名册与临床表有 28 名患者，其中两人双访的目标脑区派生数据缺失。变化方向为 ON 发生率减 OFF 发生率，运动改善为 OFF 分数减 ON 分数。")
    else:
        parts.append("11 名患者各有真刺激与假刺激两个时段，每个时段有基线、刺激中前段、刺激中末段、即刻和 60 分钟五次扫描。每个图谱用全部 110 扫描共同训练；临床相关只使用原表有对应评分的成对访视。主要对比为真刺激即刻，基线始终取同一患者、同一刺激臂。")
    parts.append("## 通过终点内 Holm9 的关联")
    if sigs:
        def sig_key(item):
            atlas,r=item
            return list(ATLAS_SIZE).index(atlas),list(CONTRAST).index(r.contrast),list(ENDPOINT).index(r.endpoint),r.source,r.target
        sigs.sort(key=sig_key)
        parts.append(md(["图谱","对比","评分改善","转移边","n","ρ","原始置换 p","Holm9 p","max-ρ9 p"],
            [[atlas,CONTRAST[r.contrast],label(r.endpoint,cohort),f"S{r.source}→S{r.target}",r.n,
              num(r.rho,4),num(r.p_perm,4),num(r.p_holm9,4),num(r.p_max_abs_rho9,4)] for atlas,r in sigs]))
    else:
        parts.append("两套图谱中，运动总分与所有分项在各自的九条边内均未通过 Holm9。")
    if cohort=="GPi":
        for atlas,table in data.items():
            hits=table[table.p_holm9<.05]
            switches=hits[hits.source!=hits.target]
            if hits.empty:
                parts.append(f"{atlas} 全部 {table.endpoint.nunique()} 个终点均未通过 Holm9。")
                continue
            if hits.source.eq(hits.target).all() and hits.source.nunique()==1:
                state=int(hits.source.iloc[0])
                parts.append(f"{atlas} 的 {len(hits)} 项关联均指向 S{state}→S{state} 自维持。该量表示相邻有效中心均处于该状态的次数占整次扫描全部机会的比例，同时受该状态占用和持续程度影响。")
            if switches.empty:
                parts.append(f"{atlas} 的六条不同状态间切换均未通过 Holm9。静止性震颤包含在震颤总分中。")
    else:
        summary=[]
        for atlas,table in data.items():
            for contrast in ("active_post","active_post60","sham_post","sham_post60"):
                g=table[table.contrast==contrast]
                total=g[g.endpoint=="total"].dropna(subset=["rho"])
                best=total.loc[total.rho.abs().idxmax()] if len(total) else None
                summary.append([atlas,CONTRAST[contrast],int(g.n.max()),int(g.p_holm9.lt(.05).sum()),
                                f"S{best.source}→S{best.target}" if best is not None else "NA",
                                num(best.rho,4) if best is not None else "NA",
                                num(best.p_perm,4) if best is not None else "NA",
                                num(best.p_holm9,4) if best is not None else "NA"])
        parts.append("## 各时间点的运动总分与全部分项")
        parts.append("下表列出每个对比中，六项评分共 54 个结果里通过 Holm9 的项数，并给出总分与九条边中绝对 ρ 最大的一条。表中相关系数为按边筛选的描述值。")
        parts.append(md(["图谱","相对臂内基线","n","通过项数","总分绝对 ρ 最大边","总分 ρ","原始置换 p","Holm9 p"],summary))
        parts.append("评分表包含运动总分、僵直、运动迟缓、中轴、震颤，以及慢抖僵复合分。66 次有评分的访视中，复合分均等于迟缓、震颤和僵直三项之和。原表提供评分阶段，未记录可用于逐访计算分钟差的精确时间戳，量表版本也未获确认。")
        parts.append("Schaefer400 的 110 次扫描均从预处理四维 BOLD 提取。44,000 个扫描×分区组合均有信号，其中 14 个组合的空间覆盖低于 50%，分布在 5 次假刺激扫描。主分析保留全部扫描。")
    if cohort=="GPi":
        parts.append("## 扫描与评分同日的敏感性分析")
        parts.append("18 人双访评分日期均与原采集名册同日。另 8 人的采集日期栏空缺，已按身份、刺激条件与两份评分表核对。补充分析保持全部模型参数与标签固定，限于这 18 人，对每个终点重新做九边置换和 Holm9。下表对应 26 人主分析中通过校正的条目。")
        date_rows=[]
        for atlas,r in sigs:
            sub=pd.read_csv(base/"results"/atlas/"date_verified_sensitivity.csv")
            selected=sub[(sub.endpoint==r.endpoint)&(sub.source==r.source)&(sub.target==r.target)].iloc[0]
            date_rows.append([atlas,label(r.endpoint,cohort),f"S{r.source}→S{r.target}",
                              int(selected.n),num(selected.rho,4),num(selected.p_perm,4),num(selected.p_holm9,4)])
        parts.append(md(["图谱","评分改善","转移边","n","ρ","原始置换 p","Holm9 p"],date_rows))
    parts.append("## 模型和统计核验")
    parts.append(md(["图谱","输入维数","扫描","有效中心","连续段","转移机会","迭代","拟合"],summaries))
    parts.append("三帧实值 BOLD 窗口对应中心 TR，每次扫描的九条硬转移发生率合计为 1。已从保存的逐段 Viterbi 路径重新计数，每条边及全部分母一致。各图谱在本队列内独立标准化和拟合，状态编号仅在对应模型内解释。")
    parts.append("相关使用全部有效患者，保留零次转移、评分改善为零及并列秩。每个终点用相同规则置换整名患者的改善分数 9,999 次，报告双侧原始置换 p 和九条边的 Holm9 p。max-ρ9 是同一次置换中九条边最大绝对相关的敏感性校正。校正范围是单一图谱、单一访视对比、单一评分终点；跨终点的发现属于探索性关联。")
    parts.append("## 全部转移边")
    for atlas,table in data.items():
        g=table[table.contrast==PRIMARY[cohort]]
        heatmap(cohort,atlas,g,base)
        parts.append(f"### {atlas}")
        parts.append(f"![{atlas} 运动评分转移相关热图](figures/{atlas}_primary.png)")
        refs=[f"[全部 {len(table)} 项相关](results/{atlas}/motor_associations_all_edges.csv)",
              f"[逐终点统计](results/{atlas}/endpoint_summary.csv)",f"[拟合与校验](results/{atlas}/fit.json)"]
        if cohort=="GPi": refs.append(f"[同日敏感性全表](results/{atlas}/date_verified_sensitivity.csv)")
        parts.append(" · ".join(refs))
    parts.append("[本数据集的报告说明](README.md) · [冻结流程与 GitHub 源码](../原始HMM流程.md)")
    (base/"ThreeFrame_K3_Report.md").write_text("\n\n".join(parts)+"\n",encoding="utf8")

if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("cohort",choices=TITLE)
    write(parser.parse_args().cohort)
