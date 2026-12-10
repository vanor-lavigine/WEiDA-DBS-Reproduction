"""Group figures and a local, unlabelled patient-level scatter plot."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import colors, ticker
import numpy as np
import pandas as pd
from common import PRIVATE, FIG, OUT, CFG, ATOMS

INK = "#183146"
MUTED = "#475e70"
HARD = "#8192a0"
SOFT = "#006f78"
ACCENT = "#b7472f"
NAMES = {"total":"运动总分","gait_balance":"步态与平衡","rigidity":"强直","tremor":"震颤","bradykinesia":"运动迟缓"}
plt.rcParams.update({"font.family":["Microsoft YaHei","DejaVu Sans"],"font.size":10,
    "text.color":INK,"axes.labelcolor":INK,"axes.titlecolor":INK,"axes.edgecolor":"#d4dde3",
    "xtick.color":MUTED,"ytick.color":MUTED,"axes.unicode_minus":False,
    "axes.spines.top":False,"axes.spines.right":False,"figure.facecolor":"white"})


def save(fig, path):
    path.parent.mkdir(exist_ok=True,parents=True)
    fig.savefig(path,bbox_inches="tight",dpi=190,pad_inches=.18,facecolor="white")
    plt.close(fig)


def contrast():
    d = pd.read_csv(OUT/"transition_by_condition.csv")
    x = d[d.edge=="S3→S2"].set_index("condition").loc[["OFF","ON"]]
    df = pd.read_csv(OUT/"S3S2_hard_soft.csv")
    fig,(ax,bx) = plt.subplots(1,2,figsize=(12,4.5),gridspec_kw={"width_ratios":[1,1.45]})
    fig.subplots_adjust(wspace=.41,top=.75,bottom=.15)
    fig.text(.115,.954,"S3→S2 发生率与运动改善",fontsize=17,fontweight="bold")
    fig.text(.115,.879,"三帧 K=3 HMM   /   25 名患者配对   /   每次扫描按所有相邻有效中心帧对归一化",color=MUTED)
    for axis in (ax,bx):
        axis.set_axisbelow(True)
        axis.grid(axis="x" if axis is bx else "y",color="#e5ebef",linewidth=.7)
        axis.spines["left"].set_visible(False)
        axis.tick_params(length=0,pad=6)
    for pos,mode,label,color in [(-.18,"hard","Viterbi 硬标签",HARD),(.18,"soft","联合后验 ξ",SOFT)]:
        b=ax.bar(np.arange(2)+pos,x["mean_F_"+mode]*100,width=.34,color=color,label=label)
        ax.bar_label(b,labels=[f"{a:.4f}%" for a in x["mean_F_"+mode]*100],padding=4,fontsize=9)
        y=df[df.family==mode].set_index("endpoint").loc[list(NAMES)].rho.to_numpy()
        which=np.arange(5)+pos
        bx.barh(which,y,height=.32,color=color)
        for j,val in zip(which,y):
            bx.text(val+.009,j,f"{val:.3f}",va="center",fontsize=9)
    ax.set_title("患者等权平均发生率",loc="left",fontsize=12,pad=12)
    ax.set_xticks([0,1],["DBS OFF","DBS ON"])
    ax.set_ylim(0,.68)
    ax.yaxis.set_major_formatter(ticker.PercentFormatter(100,decimals=1))
    bx.set_title("发生率变化与评分改善的 Spearman ρ",loc="left",fontsize=12,pad=12)
    bx.set_yticks(np.arange(5),list(NAMES.values()))
    bx.invert_yaxis()
    bx.set_xlim(0,.70)
    handles,labels=ax.get_legend_handles_labels()
    fig.legend(handles,labels,ncol=2,frameon=False,loc="upper right",bbox_to_anchor=(.92,1.035))
    save(fig,FIG/"Hard_Soft_Comparison.png")


def scatter():
    data=pd.read_csv(PRIVATE/"patient_changes.csv",float_precision="round_trip")
    tests=pd.read_csv(OUT/"S3S2_hard_soft.csv").query("family=='soft'").set_index("endpoint")
    fig,axs=plt.subplots(2,3,figsize=(13,7.7))
    fig.subplots_adjust(wspace=.25,hspace=.53,top=.82,bottom=.1)
    fig.text(.12,.952,"软 S3→S2 发生率变化与运动改善",fontweight="bold",fontsize=18)
    fig.text(.12,.90,"每位患者贡献一个配对观测。使用实测坐标，重叠点以透明度显示。",color=MUTED,fontsize=11)
    x=data["soft_S3→S2"]*100
    for axis,(endpoint,label) in zip(axs.flat,NAMES.items()):
        y=data[endpoint]
        row=tests.loc[endpoint]
        axis.grid(True,color="#e5ebef",linewidth=.65,zorder=0)
        axis.axvline(0,color="#a4b6be",linewidth=1)
        axis.axhline(0,color="#a4b6be",linewidth=1)
        axis.scatter(x,y,s=45,facecolors=SOFT,edgecolors="white",alpha=.72,linewidths=.55,zorder=4)
        axis.set_title(f"{label}   ρ={row.rho:.3f}",fontweight="bold",loc="left",fontsize=11,pad=9)
        axis.set_xlabel("ΔF₃₂（百分点）")
        axis.set_ylabel("评分改善（分）")
        axis.text(.035,.94,f"Holm9 p = {row.holm9:.4f}",transform=axis.transAxes,
                  va="top",fontsize=9,color=MUTED,bbox=dict(facecolor="white",edgecolor="none",alpha=.8))
        axis.margins(x=.12,y=.18)
    ax=axs[1,2]
    ax.axis("off")
    ax.text(.025,.82,"25 名患者  /  50 次扫描",fontsize=14,weight="bold")
    ax.text(.025,.58,"横轴   联合后验发生率 ON − OFF\n纵轴   运动评分 OFF − ON",fontsize=11,linespacing=1.9)
    ax.text(.025,.22,"双侧患者级置换 9,999 次\n每项评分分别校正 9 条边",fontsize=10,linespacing=1.9,color=MUTED)
    save(fig,PRIVATE/"figures/S3S2_Motor_Scatter.png")


def atoms():
    frame=pd.read_csv(OUT/"atom_means.csv").set_index("atom").loc[ATOMS]
    panels=[frame[k].to_numpy().reshape(4,4) for k in ("mean_OFF","mean_ON","mean_delta")]
    shared=max(np.max(np.abs(x)) for x in panels[:2])
    palette=colors.LinearSegmentedColormap.from_list("phi",["#a63828","#faeee7","#fbfcfb","#cce6e4","#00616b"])
    fig,axs=plt.subplots(1,3,figsize=(13.4,5.25))
    fig.subplots_adjust(left=.06,right=.98,wspace=.27,top=.74,bottom=.19)
    fig.text(.055,.946,"16 个 ΦID 原子的全脑均值",fontweight="bold",fontsize=18)
    fig.text(.055,.865,"25 名患者   /   3,003 个共同脑区对   /   行为当前信息结构，列为下一中心 TR 的信息结构   /   单位 nat",
             color=MUTED,fontsize=11)
    labels=["R","U_V","U_S","Syn"]
    for k,(ax,values,title) in enumerate(zip(axs,panels,["DBS OFF","DBS ON","患者内变化 ON − OFF"])):
        limit=shared if k<2 else np.max(np.abs(values))
        image=ax.imshow(values,vmin=-limit,vmax=limit,cmap=palette)
        ax.set_title(title,fontsize=12,fontweight="bold",pad=11)
        ax.set_xticks(range(4),labels)
        ax.set_yticks(range(4),labels)
        ax.tick_params(length=0,pad=5)
        for i,j in np.ndindex(4,4):
            v=values[i,j]
            label=f"{v:+.4f}" if abs(v)>=.00005 else "≈0"
            ax.text(j,i,label,ha="center",va="center",fontsize=10,
                    color="white" if abs(v)>.76*limit else INK)
        cb=fig.colorbar(image,ax=ax,orientation="horizontal",pad=.13,fraction=.055,aspect=27,
                        ticks=[-limit,0,limit],format="%.3f")
        cb.ax.tick_params(length=0,labelsize=8)
        cb.outline.set_visible(False)
        for s in ax.spines.values():
            s.set_visible(False)
    fig.text(.055,.055,"R  冗余     U_V  双脑区信号独特信息     U_S  离散状态独特信息     Syn  协同     ·     OFF 和 ON 共用色标，差值单独标度",color=MUTED)
    save(fig,FIG/"SoftPhiID_16_Atoms.png")


if __name__=="__main__":
    contrast()
    scatter()
    atoms()
