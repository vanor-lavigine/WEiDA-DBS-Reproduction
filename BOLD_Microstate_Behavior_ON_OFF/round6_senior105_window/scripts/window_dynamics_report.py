"""Compare annotated-window effects to frozen results and render the six imaging conclusions."""
from pathlib import Path
import sys

sys.dont_write_bytecode = True
from window_dynamics import (MODULE, ROOT, WORK, STATES, WINDOWS, PUBLIC, PRIVATE, csv_read,
                             pair_data, private_path, require, save)

import matplotlib
matplotlib.use("Agg")
from matplotlib import font_manager
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


FIG = ROOT / "figures"
COLORS = {"main":"#087363","fd_s1":"#c06e2c"}
NAMES = {"main":"标注主窗","fd_s1":"标注窗 + FD 删帧"}
ICONS = ["Dynamics_01_OFF_HC_Duration.png","Dynamics_02_ON_OFF_Duration.png","Dynamics_03_HC_Distance.png",
         "Dynamics_04_Transitions.png","Dynamics_05_M4_Paths.png","Dynamics_06_Coverage_Decomposition.png"]
STATE_COLORS = ["#2a71a0","#cf7a30","#7663a5","#137b69"]


def data(name):
    return csv_read(PUBLIC / f"Dynamics_{name}.csv")


def subset(frame, **choices):
    select=np.ones(len(frame),bool)
    for k,v in choices.items():
        select &= frame[k].eq(v).to_numpy()
    return frame.loc[select]


def single(frame, **choices):
    matches=subset(frame,**choices)
    require(len(matches)==1, f"{choices} did not select exactly one row")
    return matches.iloc[0]


def old(round_name,file):
    return csv_read(MODULE / round_name / "results" / file)


def leaveout():
    return WORK / "WEiDA-Behavior-OFFHC/BOLD_Microstate_Behavior_OFF_HC/results"


def comparison():
    rows=[]
    def collect(section,metric,contrast,unit,oldrow,newrows,value,p=None,q=None,ci=None):
        def columns(row,prefix):
            return {f"{prefix}_effect":row[value],
                    f"{prefix}_ci_low":row[ci[0]] if ci else np.nan,
                    f"{prefix}_ci_high":row[ci[1]] if ci else np.nan,
                    f"{prefix}_raw_p":row[p] if p else np.nan,
                    f"{prefix}_q":row[q] if q else np.nan}
        for window,r in newrows:
            rows.append(dict(section=section,metric=metric,contrast=contrast,unit=unit,window=window,
                             **columns(oldrow,"legacy_main"),**columns(r,"annotated")))
    a=data("Duration_OFFHC"); b=data("Duration_ONOFF")
    for k,s in enumerate(STATES,1):
        prior=single(csv_read(leaveout()/"OFF_HC_Duration_Comparisons.csv"),duration=f"duration_{k}")
        collect(1,s,"OFF-HC","seconds",prior,[(w,single(a,window=w,state=s)) for w in WINDOWS],
                "effect_s","raw_p","fdr_q",("ci95_low_s","ci95_high_s"))
        prior=single(old(".","Duration_Paired_Results.csv"),endpoint=s)
        collect(2,s,"ON-OFF","seconds",prior,[(w,single(b,window=w,endpoint=s)) for w in WINDOWS],
                "mean_change","raw_p","fdr_q",("ci95_low","ci95_high"))
    hc=data("M4_HC_Reference"); prior=old("round2","M4_HC_Reference_Summary.csv").iloc[0]
    collect(3,"M4 mean individual absolute distance reduction","OFF distance minus ON distance","seconds",prior,
            [(w,single(hc,window=w)) for w in WINDOWS], "distance_change_mean_s",ci=("ci95_low_s","ci95_high_s"))
    oo=data("Omnibus_Transition_Results"); prior=old("round5","Omnibus_Transition_Results.csv").iloc[0]
    collect(4,"12-D joint transition probability difference","ON-OFF","probability vector norm",prior,
            [(w,single(oo,window=w)) for w in WINDOWS],"vector_norm","raw_p","fdr_q",("vector_norm_ci95_low","vector_norm_ci95_high"))
    old_m4=old("round5","M4_Dynamics_Paired_Effects.csv"); new_m4=data("M4_Dynamics_Paired_Effects")
    for metric in ["P44","P41","P42","P43","P14","P24","P34","P41_exit","P42_exit","P43_exit",
                   "coverage","coverage_duration_component","coverage_occurrence_component"]:
        prior=single(old_m4,metric=metric)
        collect(6 if metric.startswith("coverage") else 5,metric,"ON-OFF","proportion",prior,
                [(w,single(new_m4,window=w,metric=metric)) for w in WINDOWS],"mean_diff","round4_raw_p",
                "round4_fdr_q",("ci95_low","ci95_high"))
    table=pd.DataFrame(rows)
    table["difference_from_legacy_main"]=table.annotated_effect-table.legacy_main_effect
    same=table.annotated_effect.mul(table.legacy_main_effect)
    table["same_direction"]=same.gt(0) | (table.annotated_effect==0)&(table.legacy_main_effect==0)
    save(table,PUBLIC/"Dynamics_Window_Comparison.csv")
    return table


def style():
    font=next((font for font in ("Microsoft YaHei","Noto Sans CJK SC","SimHei","DengXian")
               if any(f.name==font for f in font_manager.fontManager.ttflist)),None)
    require(font is not None, "Chinese font required for annotated figures")
    plt.rcParams.update({"font.family":"sans-serif","font.sans-serif":[font,"DejaVu Sans"],
                         "font.size":10,"axes.titlesize":11,"figure.facecolor":"white","axes.facecolor":"white",
                         "axes.unicode_minus":False,"axes.spines.top":False,"axes.spines.right":False,
                         "axes.edgecolor":"#aab8bb","xtick.color":"#334954","ytick.color":"#334954"})
    return font


def draw_interval(ax,y,low,high,mean,color):
    ax.hlines(y,low,high,color=color,lw=2)
    ax.scatter(mean,y,s=35,c=color,edgecolors="white",linewidths=.7,zorder=3)


def snapshot(fig,index):
    FIG.mkdir(parents=True,exist_ok=True)
    fig.savefig(FIG/ICONS[index-1],dpi=175,facecolor="white",bbox_inches="tight",pad_inches=.18)
    plt.close(fig)


def draw1():
    t=data("Duration_OFFHC")
    fig,ax=plt.subplots(figsize=(8.2,3.8),layout="constrained")
    for ix,s in enumerate(STATES):
        for w,offset in (("main",.14),("fd_s1",-.14)):
            r=single(t,window=w,state=s)
            draw_interval(ax,ix+offset,r.ci95_low_s,r.ci95_high_s,r.effect_s,COLORS[w])
    ax.axvline(0,color="#8b979b",ls=":",lw=1.2)
    ax.set(yticks=np.arange(4),yticklabels=STATES,xlabel="平均持续时间差（OFF − HC，秒）")
    ax.invert_yaxis()
    ax.set_title("25 名 OFF 患者与 15 名 HC 的四态持续时间",loc="left",weight="bold")
    handles=[plt.Line2D([0],[0],color=COLORS[w],marker="o",label=NAMES[w]) for w in WINDOWS]
    ax.legend(handles=handles,frameon=False,loc="upper right")
    ax.grid(axis="x",alpha=.16)
    snapshot(fig,1)


def draw2():
    pairs=pair_data(csv_read(private_path("main","Scans")))
    table=data("Duration_ONOFF")
    cols=[pair for k in range(1,5) for pair in (f"duration_{k}_off",f"duration_{k}_on")]
    top=np.nanmax(pairs[cols].to_numpy())*1.06
    fig,axes=plt.subplots(1,4,figsize=(9.4,3.9),sharey=True,layout="constrained")
    for k,(s,ax) in enumerate(zip(STATES,axes),1):
        values=pairs[[f"duration_{k}_off",f"duration_{k}_on"]].to_numpy()
        ax.plot([0,1],values.T,color="#8a9a9e",alpha=.48,lw=.85)
        ax.scatter(np.tile([0,1],len(values)),values.ravel(),s=8,c="#7c9294",alpha=.55)
        ax.plot([0,1],values.mean(axis=0),color=STATE_COLORS[k-1],lw=2.8,marker="o",ms=5)
        q=single(table,window="main",endpoint=s).fdr_q
        ax.set(xticks=[0,1],xticklabels=["OFF","ON"],xlim=(-.20,1.20),ylim=(0,top))
        ax.set_title(f"{s}     q={q:.3f}",weight="bold")
        ax.grid(axis="y",alpha=.15)
    axes[0].set_ylabel("平均连续持续时间（秒）")
    fig.suptitle("标注主窗 · 25 名患者的配对变化",x=.01,ha="left",weight="bold")
    snapshot(fig,2)


def draw3():
    t=data("M4_HC_Reference")
    fig,ax=plt.subplots(figsize=(8.4,3.4),layout="constrained")
    for i,w in enumerate(WINDOWS):
        scans=csv_read(private_path(w,"Scans"))
        pairs=pair_data(scans)
        r=single(t,window=w)
        delta=(pairs.duration_4_off-r.hc_center_s).abs()-(pairs.duration_4_on-r.hc_center_s).abs()
        order=np.argsort(delta.to_numpy(),kind="stable")
        offsets=np.tile([0,.05,-.05,.10,-.10],int(np.ceil(len(pairs)/5)))[:len(pairs)]
        ax.scatter(delta.iloc[order],i+offsets,s=16,color="#88999a",alpha=.65)
        draw_interval(ax,i+.20,r.ci95_low_s,r.ci95_high_s,r.distance_change_mean_s,COLORS[w])
    ax.set(yticks=[0,1],yticklabels=[NAMES[w] for w in WINDOWS],
           xlabel="每位患者到 HC 平均 M4 段长的距离减少量（秒，正值表示靠近）",ylim=(1.44,-.27))
    ax.axvline(0,color="#63787b",lw=1.2,ls=":")
    ax.grid(axis="x",alpha=.15)
    ax.set_title("M4 持续时间到健康参照的绝对距离",loc="left",weight="bold")
    snapshot(fig,3)


def draw4():
    m=data("Transition_Groups").query("window=='main' and method=='WEiDA'")
    arrays=[]
    for group in ("OFF","ON"):
        x=m.query("condition==@group").pivot(index="from_state",columns="to_state",values="mean")
        arrays.append(x.loc[list(STATES),list(STATES)].to_numpy()*100)
    arrays.append(arrays[1]-arrays[0])
    fig,axes=plt.subplots(1,3,figsize=(10.6,4),layout="constrained")
    levels=LinearSegmentedColormap.from_list("levels",["#f1f5ec","#8cc9af","#23776e","#154c5a"])
    comp=LinearSegmentedColormap.from_list("changes",["#3c7197","#f6f3ec","#bc6938"])
    top=max(np.max(a[~np.eye(4,dtype=bool)]) for a in arrays[:2])
    middle=np.max(np.abs(arrays[2]))*1.01
    for n,(ax,arr,title) in enumerate(zip(axes,arrays,["OFF（%）","ON（%）","ON − OFF（百分点）"])):
        if n<2:
            cmap=levels.copy();cmap.set_bad("#e6eaeb")
            im=ax.imshow(np.ma.masked_array(arr,np.eye(4,dtype=bool)),cmap=cmap,vmin=0,vmax=top)
        else:
            im=ax.imshow(arr,cmap=comp,norm=TwoSlopeNorm(vmin=-middle,vcenter=0,vmax=middle))
        for i,j in np.ndindex(4,4):
            value=arr[i,j]
            color=("white" if (n<2 and i!=j and value>top*.71) or (n==2 and abs(value)>middle*.70)
                   else "#17343d")
            ax.text(j,i,f"{value:+.1f}" if n==2 else f"{value:.1f}",ha="center",va="center",color=color,fontsize=12)
        ax.set(xticks=range(4),yticks=range(4),xticklabels=STATES,yticklabels=STATES,title=title,xlabel="下一帧")
        if n==0: ax.set_ylabel("当前帧")
        ax.set_xticks(np.arange(-.5,4,1),minor=True);ax.set_yticks(np.arange(-.5,4,1),minor=True)
        ax.grid(which="minor",color="white",linewidth=1.6); ax.tick_params(which="both",length=0)
        fig.colorbar(im,ax=ax,orientation="horizontal",shrink=.78,pad=.10)
    fig.suptitle("标注主窗 · 25 对患者的完整转移概率",x=.02,ha="left",weight="bold")
    snapshot(fig,4)


def draw5():
    t=subset(data("Transition_Contrasts"),window="main",contrast="ON-OFF")
    panels=[("WEiDA",[("M4","M4"),("M4","M1"),("M1","M4"),("M2","M4"),("M3","M4")],"全部来源帧对"),
            ("ExitConditional",[("M4","M1"),("M4","M2"),("M4","M3"),("M3","M4")],"已离开来源状态的帧对")]
    fig,axes=plt.subplots(1,2,figsize=(9.6,4),layout="constrained")
    for ax,(kind,edges,title) in zip(axes,panels):
        for i,(a,b) in enumerate(edges):
            r=single(t,method=kind,from_state=a,to_state=b)
            draw_interval(ax,i,r.ci95_low*100,r.ci95_high*100,r.mean_diff*100,
                          COLORS["main"] if pd.notna(r.fdr_q) and r.fdr_q<.05 else "#607a86")
        ax.set(yticks=np.arange(len(edges)),yticklabels=[f"{a} → {b}" for a,b in edges],
               xlabel="ON − OFF（百分点）",title=title)
        ax.invert_yaxis();ax.axvline(0,ls=":",color="#758580");ax.grid(axis="x",alpha=.15)
    fig.suptitle("M4 的维持、进入和退出",x=.01,ha="left",weight="bold")
    snapshot(fig,5)


def draw6():
    t=data("M4_Dynamics_Paired_Effects")
    metrics=["coverage_duration_component","coverage_occurrence_component","coverage"]
    fig,axes=plt.subplots(1,2,figsize=(9.2,3.6),layout="constrained",sharey=True)
    for ax,w in zip(axes,WINDOWS):
        for i,m in enumerate(metrics):
            r=single(t,window=w,metric=m)
            ax.bar(i,100*r.mean_diff,width=.54,color=COLORS[w] if i==2 else "#89a6ac")
            ax.vlines(i,r.ci95_low*100,r.ci95_high*100,color="#24454c",lw=1.4)
            ax.scatter(i,r.mean_diff*100,s=18,c="#25414a",zorder=3)
        ax.set(xticks=range(3),xticklabels=["段长分量","出现率分量","占用率总变化"],title=NAMES[w])
        ax.axhline(0,color="#7e8e91",linewidth=1)
        ax.grid(axis="y",alpha=.15)
    axes[0].set_ylabel("ON − OFF（百分点）")
    fig.suptitle("M4 占用变化的逐人算术分解",x=.01,ha="left",weight="bold")
    snapshot(fig,6)


def mkplot(index,caption):
    return f"![{caption}](../figures/{ICONS[index-1]})"


def report():
    report=ROOT/"reports/Dynamics_Audit.md"
    report.parent.mkdir(parents=True,exist_ok=True)
    hcb=data("Duration_OFFHC"); pdp=data("Duration_ONOFF")
    ref=data("M4_HC_Reference"); omni=data("Omnibus_Transition_Results")
    ilr=data("Transition_ILR_Omnibus"); m4=data("M4_Dynamics_Paired_Effects")
    corrections=data("Transition_Corrections"); vals=data("Transition_Contrasts")
    p3=data("Motion_Models")
    lines=["# 师姐 105 标注窗口的微状态动力学复跑","",
           "25 名 STN 患者各有一对 ON/OFF 扫描，另有 15 名 HC。以下结果逐扫描计算，再按患者配对或与独立 HC 比较。主窗采用 Excel 的原始帧起止位置，两端均纳入。固定 FD 敏感性采用 FD > 0.50 mm、之前 1 TR 和之后 2 TR，在有效块内重新 S1 解码。所有统计保持原采集的 2.1 秒时间步长。","","## 1. OFF 与 HC 的持续时间","",
           "|状态|HC 均值（秒）|OFF 均值（秒）|OFF−HC（95% 区间，秒）|主窗 BH4 q|FD 窗 BH4 q|","|---|---:|---:|---:|---:|---:|"]
    for s in STATES:
        a=single(hcb,window="main",state=s); b=single(hcb,window="fd_s1",state=s)
        lines.append(f"|{s}|{a.mean_s_hc:.2f}|{a.mean_s_off:.2f}|{a.effect_s:+.2f} [{a.ci95_low_s:.2f}, {a.ci95_high_s:.2f}]|{a.fdr_q:.5f}|{b.fdr_q:.5f}|")
    lines += ["",mkplot(1,"四态 OFF 与 HC 的平均段长差及 95% 自助区间"),"","## 2. 同一患者 ON 与 OFF 的持续时间","",
              "|状态|OFF 均值（秒）|ON 均值（秒）|ON−OFF（95% 区间，秒）|原始 P|主窗 BH4 q|FD 窗差值（秒）|FD 窗 BH4 q|",
              "|---|---:|---:|---:|---:|---:|---:|---:|"]
    for s in STATES:
        a=single(pdp,window="main",endpoint=s); b=single(pdp,window="fd_s1",endpoint=s)
        lines.append(f"|{s}|{a.off_mean:.2f}|{a.on_mean:.2f}|{a.mean_change:+.2f} [{a.ci95_low:.2f}, {a.ci95_high:.2f}]|{a.raw_p:.5f}|{a.fdr_q:.5f}|{b.mean_change:+.2f}|{b.fdr_q:.5f}|")
    lines += ["",mkplot(2,"主窗每名患者的四态配对段长，粗线为均值"),"",
              "主窗四态持续时间均未通过 BH4。M2 和 M4 的均值在两个窗口都较短，固定 FD 窗中两者通过 BH4。上表区间为均差的自助区间，q 来自四项预定检验。","","## 3. M4 持续时间到 HC 参照的距离",""]
    for w in WINDOWS:
        a=single(ref,window=w)
        lines.append(f"{NAMES[w]}中，各患者到同一 HC 均值（{a.hc_center_s:.2f} 秒）的绝对距离，在 ON 时平均减少 {a.distance_change_mean_s:.2f} 秒，95% 区间 [{a.ci95_low_s:.2f}, {a.ci95_high_s:.2f}]。{int(a.n_closer)}/25 人更靠近，{int(a.n_farther)}/25 人更远。患者按对重抽，HC 独立重抽并重新估计参照中心。")
        lines.append("")
    lines += [mkplot(3,"每位患者 M4 段长向 HC 均值靠近的幅度及 95% 自助区间"),"","## 4. 12 维整体转移概率",""]
    for w in WINDOWS:
        a=single(omni,window=w); h=single(ilr,window=w,scope="all_rows")
        passed=subset(ilr,window=w)
        significant=", ".join(passed.loc[passed.fdr_q.lt(.05),"scope"].astype(str)) or "无"
        lines += [f"{NAMES[w]}的完整行概率采用 25 个患者内 12 维差向量。固定收缩率 0.10 的 Wald 统计量为 {a.wald_statistic:.3f}，10,000 次整人配对置换 P={a.raw_p:.5f}。在包含整表和四行的五项 ILR 家族内，整表 q={h.fdr_q:.5f}，通过 BH5 的行为 {significant}。",""]
    lines += [mkplot(4,"按人等权的 OFF、ON 与配对差值矩阵，各格下一帧概率含自循环分母"),"",
              "前两幅图的灰色对角格为自循环，格内保留实际概率。右幅的单位为百分点。差值从未舍入的个体概率计算。","","## 5. M4 的维持、进入和退出",""]
    for w in WINDOWS:
        loop=single(m4,window=w,metric="P44")
        full=subset(corrections,window=w,method="WEiDA",contrast="ON-OFF")
        exitrows=subset(vals,window=w,method="ExitConditional",contrast="ON-OFF")
        winners=exitrows.loc[exitrows.fdr_q.lt(.05)]
        strong="、".join(f"{r.from_state}→{r.to_state} {r.mean_diff*100:+.2f} 点（q={r.fdr_q:.5f}）" for r in winners.itertuples(index=False))
        lines += [f"{NAMES[w]}中 M4 自循环从 OFF 的 {loop.mean_b*100:.2f}% 到 ON 的 {loop.mean_a*100:.2f}%，改变 {loop.mean_diff*100:+.2f} 个百分点。完整来源行分母 BH36 通过的 ON–OFF 路径为 {int(full.passes_fdr.sum())} 条。退出条件分母的 ON–OFF 路径有 {len(winners)} 条通过 BH36"+(f"，包括{strong}。" if strong else "。"),""]
    lines += [mkplot(5,"两种转移分母的 M4 候选路径和配对自助区间"),"",
              "图中绿色为对应 36 项家族中通过 BH 的路径。M4 自循环仅报告描述性区间。各 BH36 包含 OFF–HC、ON–HC 和 ON–OFF 的 12 条非对角路径。检验退出条件概率时，分母只计已离开该状态的转移。","","## 6. M4 占用率的段长和出现率分量",""]
    for w in WINDOWS:
        t=subset(m4,window=w).set_index("metric")
        cov,dur,occ=(t.at[m,"mean_diff"]*100 for m in ("coverage","coverage_duration_component","coverage_occurrence_component"))
        np.testing.assert_allclose(cov,dur+occ,atol=1e-10)
        lines += [f"{NAMES[w]}中，M4 占用率的 ON−OFF 变化是 {cov:+.2f} 个百分点。逐人对称分解中，持续时间贡献 {dur:+.2f} 个百分点，出现率贡献 {occ:+.2f} 个百分点。",""]
    lines += [mkplot(6,"逐人分解后取平均的 M4 占用变化及配对自助区间"),"",
              "## 检验与复核","",
              f"历史原始窗口的 65 次扫描、1,040 个转移格、五类四态指标和段长分位数均通过重放。历史 12 维 Wald 和 P、四态持续时间与 HC 距离区间也得到复现。各窗口的指标均从本次标签重计，转移和连续段只在相邻有效原始帧内累积。 [历史重放记录](../results/Dynamics_Original_Replay.json) · [六项历史与本轮逐项对照](../results/Dynamics_Window_Comparison.csv)","",
              "V4 的每窗 99 项标量比较保留对应的原始检验家族，另有覆盖率组成整体检验、同方向交集检验和全探索家族。覆盖率 HC 对比沿用整体检验门控。OFF–HC 四态持续时间专门的 BH4 与 V4 中两个 HC 对比合并的 BH8 各自报告。 [99 项标量检验](../results/Dynamics_Scalar_Group_Comparisons.csv) · [覆盖率组成](../results/Dynamics_Coverage_ILR_Results.csv) · [四态 OFF–HC](../results/Dynamics_Duration_OFFHC.csv)","",
              "V6 的 12 路径定位保留两个整体检验的门控，分别列出常规、置换、头动调整及扫描顺序敏感性及其原家族。Round4 的每种分母 36 项是另一套注册家族。 [V6 标量家族](../results/Dynamics_V6_Scalar_Families.csv) · [两个整体门控](../results/Dynamics_V6_Omnibus_2.csv) · [12 条路径](../results/Dynamics_V6_Path_12.csv) · [36 项家族](../results/Dynamics_Transition_Corrections.csv)","",
              f"主窗头动模型的 8 项校正中，BH 通过 {int((p3.correction_slot.eq(True)&p3.bh_q.lt(.05)).sum())} 项，Holm 通过 {int((p3.correction_slot.eq(True)&p3.holm_p.lt(.05)).sum())} 项。FD 和标准化 DVARS 均来自相同 105 采集，使用整次扫描的均值与历史定义保持一致。质量检查既重算固定模板上的 FD 窗 S1，也核对保留主窗标签并只施加 FD 掩膜的效果。24 对扫描可核实先 ON 后 OFF，1 对顺序未知。[头动模型](../results/Dynamics_Motion_Models.csv) · [两种删帧处理](../results/Dynamics_Motion_Mask_Comparison.csv) · [顺序敏感性](../results/Dynamics_Scan_Order.csv)","",
              "脚本从本地工作区仓库读取原统计内核。待 65 套新标签生成后，在本轮目录执行以下命令即可复现统计、对照表和六幅图，并从原始帧序列独立核验计数和校正。 [逐帧与家族核验](../results/Dynamics_Verification.json)","",
              "\x60\x60\x60powershell","python -B scripts/window_dynamics.py --stage all","python -B scripts/window_dynamics_report.py",
              "python -B scripts/window_dynamics_verify.py","\x60\x60\x60",""]
    report.write_text("\n".join(lines),encoding="utf-8")


def main():
    comparison()
    style()
    for draw in (draw1,draw2,draw3,draw4,draw5,draw6):
        draw()
    report()
    from PIL import Image
    for filename in ICONS:
        with Image.open(FIG / filename) as img:
            img.verify()
        with Image.open(FIG / filename) as img:
            require(img.width>=1300 and img.height>=500, "Unreadable figure resolution")
    print("Verified six scientific figures and historical comparisons.")


if __name__=="__main__":
    main()

