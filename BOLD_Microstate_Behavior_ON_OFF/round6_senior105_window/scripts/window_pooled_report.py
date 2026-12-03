"""Verify the pooled-bank sensitivity, compare original/current windows and write its report."""
import json
import os
from pathlib import Path
import re

RUN = Path(__file__).resolve().parents[1]
OLD = RUN.parents[2] / "WEiDA-A3-Pooled-20261130/BOLD_Microstate_Pooled_No5Fold"
PUBLIC = RUN / "results"
PRIVATE = RUN / "private/pooled"
os.environ["MPLCONFIGDIR"] = str(PRIVATE / "mpl")

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from PIL import Image
from scipy import stats
from statsmodels.stats.multitest import multipletests
from window_pooled_offhc import offhc_companion

STATES = ["M1", "M2", "M3", "M4"]
ENDPOINTS = {"total":"总分", "rigidity":"强直", "bradykinesia":"运动徐缓",
             "tremor":"震颤", "gait_balance":"步态与平衡三项"}
LABELS = {"main":"主窗", "fd_s1":"FD 窗", "date_verified":"日期子集"}


def read(name, bank="Pooled"):
    return pd.read_csv(PUBLIC / f"{bank}_{name}.csv", float_precision="round_trip")


def old(name):
    return pd.read_csv(OLD / "results" / (name+".csv"), float_precision="round_trip")


def rounded(value):
    return f"{value:.4g}" if np.isfinite(value) else "—"


def table(headers, rows):
    return "\n".join(["|"+"|".join(headers)+"|", "|"+"|".join("---" for _ in headers)+"|",
                      *["|"+"|".join(map(str,row))+"|" for row in rows]])


def historical():
    """Pair homologous aggregate endpoints in two actual single-bank runs, keyed by endpoint."""
    groups = []
    d1 = read("Duration_ONOFF").query("window=='main'")
    d2 = old("round1/Duration_Paired_Results")
    h1 = read("Duration_OFFHC")
    h2 = old("OFF_HC_Scalar_Comparisons").assign(
        window=lambda x:x.window.map({"original_common":"main","fd_censor_s1":"fd_s1"}))
    cov = read("Scalar_Group_Comparisons").query("window=='main' and metric=='coverage_4'")
    pri_cov = old("Scalar_Group_Comparisons").query("metric=='coverage_4'")
    omnibus = read("Omnibus_Transition_Results").query("window=='main'")
    pri_omnibus = old("round5/Omnibus_Transition_Results")
    edges = read("Transition_Contrasts").query("window=='main'")
    pri_edges = old("round4/Transition_Group_Comparisons")
    for label,new,prev,key,effect,qcol in (
            ("duration_ON_OFF",d1,d2,["endpoint"],"mean_change","fdr_q"),
            ("duration_OFF_HC",h1,h2,["window","duration"],"effect_s","fdr_q"),
            ("M4_coverage",cov,pri_cov,["contrast","metric"],"effect_size","fdr_p"),
            ("12D_ON_OFF",omnibus,pri_omnibus,["contrast"],"wald_statistic","fdr_q"),
            ("transition",edges,pri_edges,["contrast","method","from_state","to_state"],"mean_diff","fdr_q")):
        value = [effect,"raw_p",qcol]
        tab = new[key+value].merge(prev[key+value],on=key,suffixes=("_new","_old"),
                                   how="outer",indicator=True,validate="one_to_one")
        assert tab.pop("_merge").eq("both").all(), label
        if "window" not in tab:
            tab["window"] = "main"
        tab["family"] = label
        tab["effect_unit"] = {"mean_change":"s","effect_s":"s","effect_size":"fraction",
                              "mean_diff":"probability","wald_statistic":"Wald"}[effect]
        for suffix,desc in (("_new","annotated_shared"),("_old","original_shared")):
            tab = tab.rename(columns={effect+suffix:desc+"_effect","raw_p"+suffix:desc+"_raw_p",
                                      qcol+suffix:desc+"_q"})
        tab["annotated_minus_original_effect"] = tab.annotated_shared_effect-tab.original_shared_effect
        groups.append(tab)
    result = pd.concat(groups,ignore_index=True)
    result.to_csv(PUBLIC / "Pooled_Original_Window_Comparison.csv",index=False,na_rep="NA",
                  float_format="%.17g",lineterminator="\n")
    return result


def verify_frames():
    roster = pd.read_csv(RUN / "private/scans.csv")
    scores = pd.read_csv(RUN / "private/behavior/clinical_pairs.csv",float_precision="round_trip").set_index("patient_id")
    estimates = read("Transition_Motor")
    replay = 0
    for window,field in (("main","labels"),("fd_s1","labels_qc")):
        saved = pd.read_csv(PRIVATE / f"{window}_Matrices.csv", float_precision="round_trip")
        saved = saved.set_index(["scan_id","from_state","to_state"],verify_integrity=True).sort_index()
        delta_rows = []
        for scan in roster.itertuples(index=False):
            with np.load(PRIVATE / f"frames/{scan.scan}.npz") as image:
                seq = image[field]
            valid = (seq[1:] > 0) & (seq[:-1] > 0)
            counts = np.bincount((seq[:-1][valid]-1)*4+seq[1:][valid]-1,minlength=16).reshape(4,4)
            den = counts.sum(axis=1,keepdims=True)
            prop = np.divide(counts,den,out=np.full((4,4),np.nan),where=den>0)
            block = saved.xs(scan.scan).reindex(pd.MultiIndex.from_product([STATES,STATES]))
            np.testing.assert_array_equal(block["count"],counts.ravel())
            np.testing.assert_allclose(block.p_weida,prop.ravel(),atol=1e-13,rtol=0,equal_nan=True)
            delta_rows.append([scan.subject,scan.condition,*prop.ravel()])
        frame = pd.DataFrame(delta_rows,columns=["patient_id","condition",*range(16)])
        by_side = [frame[frame.condition==g].set_index("patient_id").loc[scores.index,range(16)] for g in ("ON","OFF")]
        changes = (by_side[0]-by_side[1]).round(12)
        samples = [("main",scores),("date_verified",scores.loc[scores.date_verified])] if window=="main" else [("fd_s1",scores)]
        for sample,people in samples:
            for scale in ("absolute","rate"):
                results = estimates[estimates["sample"].eq(sample)&estimates.scale.eq(scale)].set_index(
                    ["from_state","to_state","clinical_endpoint"],verify_integrity=True)
                assert len(results)==80
                ps,reported_q = [],[]
                for (a,b,metric),row in results.iterrows():
                    x = changes.loc[people.index,4*STATES.index(a)+STATES.index(b)]
                    y = people[metric+"_off"]-people[metric+"_on"]
                    if scale=="rate":
                        y = y/people[metric+"_off"].replace(0,np.nan)
                    ok = x.notna() & y.notna()
                    assert ok.sum()==row.n_pairs
                    rho,p = (stats.spearmanr(x[ok],y[ok]) if ok.sum()>=3 and x[ok].nunique()>1
                             and y[ok].nunique()>1 else (np.nan,np.nan))
                    np.testing.assert_allclose([rho,p],[row.rho,row.raw_p],rtol=0,atol=1e-11,equal_nan=True)
                    ps.append(p); reported_q.append(row.fdr_q); replay+=1
                valid = np.isfinite(ps)
                q = multipletests(np.where(valid,ps,1.0),method="fdr_bh")[1]
                np.testing.assert_allclose(np.where(valid,q,np.nan),reported_q,rtol=0,atol=1e-11,equal_nan=True)
    expected = {"Duration_Motor":20,"Coverage_Motor":20,"OFF_Symptom_Duration":20,
                "Transition_Motor":80,"M4_Joint_Response":1,"M4_Baseline_Adjusted":7}
    families = read("Clinical_Family_Summary")
    pd.testing.assert_series_equal(families.slots,families.family.map(expected),check_names=False)
    transitions = read("Transition_Contrasts")
    for _,section in transitions.groupby(["window","contrast"]):
        assert section.method.eq("WEiDA").sum()==16 and section.method.eq("ExitConditional").sum()==12
    for name,path in (("ONOFF","Duration_ONOFF"),("OFFHC","Duration_OFFHC")):
        for window,rows in read(path).groupby("window"):
            assert len(rows)==4,(name,window)
            np.testing.assert_allclose(multipletests(rows.raw_p,method="fdr_bh")[1],rows.fdr_q,rtol=0,atol=1e-12)
    return dict(independently_recounted_matrix_cells=2*65*16,independently_recomputed_clinical_slots=replay,
                checked_duration_families=4,checked_behavior_families=len(families),verified_complete=True)


def figure():
    fig,axes = plt.subplots(2,2,figsize=(10.7,7.1),sharex=True,sharey=True)
    fig.subplots_adjust(left=.10,right=.98,top=.78,bottom=.15,hspace=.4,wspace=.10)
    for k,window in enumerate(("main","fd_s1")):
        for j,(name,effect,st,l,h) in enumerate((("Duration_ONOFF","mean_change","endpoint","ci95_low","ci95_high"),
                                                ("Duration_OFFHC","effect_s","state","ci95_low_s","ci95_high_s"))):
            ax = axes[k,j]
            ax.axvline(0,color="#8995a5",lw=.9)
            for bank,shift,color,marker,title in (("Pooled",.13,"#be5534","s","One shared bank"),
                                                ("Dynamics",-.13,"#216b82","o","Five held-out banks")):
                tab = read(name,bank).query("window==@window").set_index(st).loc[STATES]
                mu, low, high = (tab[c].to_numpy() for c in (effect,l,h))
                pos = np.arange(4)+shift
                ax.errorbar(mu,pos,xerr=np.array([mu-low,high-mu]),fmt=marker,color=color,
                            markersize=6,capsize=3,elinewidth=1.5,label=title)
            ax.set_xlim(-6.4,7.7)
            ax.set_yticks(range(4),STATES)
            ax.set_ylim(3.55,-.55)
            ax.spines[["top","right","left"]].set_visible(False)
            ax.grid(axis="x",alpha=.17)
            ax.set_title(("Primary" if k==0 else "FD-censored") + ("   ·   ON minus OFF" if j==0 else "   ·   OFF minus HC"),
                         loc="left",fontsize=11,fontweight="bold")
            if k==1:
                ax.set_xlabel("Mean duration difference (seconds)")
    handles,labels = axes[0,0].get_legend_handles_labels()
    fig.legend(handles,labels,loc="upper left",bbox_to_anchor=(.09,.91),ncol=2,frameon=False)
    fig.suptitle("How template training changes duration estimates",x=.095,y=.97,ha="left",
                 fontsize=17,fontweight="bold")
    fig.text(.095,.047,"Estimates and 95% bootstrap intervals for 25 paired patients and 15 controls.",fontsize=10)
    target = RUN / "figures/Pooled_Sensitivity.png"
    fig.savefig(target,dpi=180,bbox_inches="tight",facecolor="white")
    plt.close(fig)
    return target


def write_report(companion, compare):
    audit = json.loads((PUBLIC/"Pooled_Model_Audit.json").read_text(encoding="utf-8"))
    old_model = json.loads((OLD/"results/Pooled_Training_QC.json").read_text(encoding="utf-8"))
    match = read("State_Matching").groupby("reference").abs_r.agg(["min","max"])
    agree = read("Label_Agreement").query("condition=='all'").set_index("mode")
    on, hc = read("Duration_ONOFF"),read("Duration_OFFHC")
    cov = read("Scalar_Group_Comparisons").query("metric=='coverage_4' and contrast!='ON-HC'")
    omni = read("Omnibus_Transition_Results")
    edges = read("Transition_Contrasts")
    families = read("Clinical_Family_Summary")
    trans = read("Transition_Motor")
    joint = read("M4_Joint_Response")
    text = [
        "# 同一有效片段下，共用一套四模板会怎样？",
        "25 名 STN 患者各有 ON、OFF 两次扫描，另有 15 名 HC。在同一批有效帧上，用所有人一起训练一套 M1–M4，"
        "再与按受试者五折留出的结果逐项比较。单套方法把参与训练的人也用于测量，结果用于判断对模板训练方式的敏感性。"
        "五折主分析仍对应每个人自己的留出折。",
        "## 一套模板怎样生成",
        f"沿用 AAL78、TR 2.1 秒、0.01–0.08 Hz、N0/G1/S1。师姐标注窗的 {audit['annotated_frames']:,} 帧共检出 "
        f"{audit['gfp_peak_count']:,} 个 GFP 局部峰，取每个峰对应的 78 ROI 单位空间图。每名患者训练总权重为 1，"
        "ON 和 OFF 各占 0.5，每名 HC 权重为 1。极性不变的加权修正 k-means 先把峰分给绝对空间相关最高的模板，"
        "再用组内加权散布矩阵的第一特征向量更新模板。",
        f"训练 50 个初始解，{audit['converged']} 个收敛。加权最佳平方空间相关为 {audit['best_weighted_r2']:.5f}。"
        "将四张图对齐到现有 M1–M4 编号后，用同一套图和 S1 切换惩罚 0.04 为每次扫描逐帧标记。"
        "FD 大于 0.50 mm 时排除前 1、后 2 个 TR，在各连续保留段重新标记，共保留 "
        f"{audit['quality_frames']:,} 帧。两窗共用这套主窗训练模板。",
        f"单套四张图与新窗五折各张同名图的绝对空间相关为 {match.loc['annotated_fivefold','min']:.3f}–"
        f"{match.loc['annotated_fivefold','max']:.3f}，与旧窗单套同名图为 {match.loc['original_pooled','min']:.3f}–"
        f"{match.loc['original_pooled','max']:.3f}。逐帧编号与新窗五折一致的比例，主窗为 "
        f"{agree.loc['main','equal']:,}/{agree.loc['main','n_frames']:,}（{100*agree.loc['main','fraction_agree']:.2f}%），"
        f"FD 窗为 {agree.loc['fd_s1','equal']:,}/{agree.loc['fd_s1','n_frames']:,}（{100*agree.loc['fd_s1','fraction_agree']:.2f}%）。"
        "这些模板可以有相同编号，同时给部分时间点分配不同状态。"
        " [空间匹配](../results/Pooled_State_Matching.csv) · [标签一致率](../results/Pooled_Label_Agreement.csv) · "
        "[四张共享模板](../results/Pooled_Templates.csv)",
        "## 四态持续时间",
        "下表给出平均差值与四态统一 BH 校正。ON−OFF 在患者内配对，OFF−HC 比较 25 名患者与 15 名对照。"
        "加粗表示该列 q < 0.05。图中保留两种训练方式的 95% 区间。",
    ]
    rows = []
    mark = lambda q: ("**"+rounded(q)+"**" if q<.05 else rounded(q))
    for window in ("main","fd_s1"):
        for contrast,group,state,effect in (("ON−OFF",on,"endpoint","mean_change"),("OFF−HC",hc,"state","effect_s")):
            for _,r in group[group.window.eq(window)].iterrows():
                rows.append([LABELS[window],contrast,r[state],
                             f"{r[effect]:+.2f}",mark(r.fdr_q),f"{r['new_window_fivefold_'+effect]:+.2f}",
                             mark(r.new_window_fivefold_fdr_q)])
    text += [
        table(["窗口","对比","状态","单套差值（秒）","单套 q","五折差值（秒）","五折 q"],rows),
        "共享模板主窗下 ON 的 M2、M4 较短，M3 较长，三项通过 BH4。五折主窗四态均未通过 BH4。"
        "FD 窗下，两种训练方式都支持 ON 的 M2、M4 较短。OFF 条件的 M4 比 HC 长，两个窗口和两种训练方式均通过 BH4。",
        "![两种训练方式下的持续时间差与 95% 区间](../figures/Pooled_Sensitivity.png)",
        "[完整 ON−OFF 持续时间](../results/Pooled_Duration_ONOFF.csv) · [完整 OFF−HC 持续时间](../results/Pooled_Duration_OFFHC.csv)",
        "## M4 占用率与状态转移",
        "占用率是 M4 帧数占有效帧数的比例。沿用原占用率家族，患者对比用 BH4，两种患者条件对 HC 的组间比较共 BH8。"
        "组间单态解释还要求占用率总体组成检验通过预定门槛。",
        table(["窗口","对比","单套差值（百分点）","单套 q","五折差值（百分点）","五折 q"],
              [[LABELS[r.window],r.contrast,f"{100*r.effect_size:+.2f}",mark(r.fdr_p),
                f"{100*r.new_window_fivefold_effect_size:+.2f}",mark(r.new_window_fivefold_fdr_p)] for r in cov.itertuples()]),
        "各窗共享模板下 OFF 相比 HC 都有较高的 M4 占用率。共享模板 ON−OFF 的 M4 占用率下降，主窗通过 BH4，FD 窗未通过。"
        " [占用率及门控](../results/Pooled_Scalar_Group_Comparisons.csv)",
        "每行是当前状态，每列是下一有效相邻帧的状态。WEiDA 概率的分母是该行的全部相邻转移，包含停留。"
        "主整体检验把 12 条非对角路径放在同一向量中。ON−OFF 使用原 Round 5 收缩 Wald 与 10,000 次患者内符号翻转。"
        "OFF−HC 的补充检验保留 25/15 的组大小，以被试为单位置换组标签 10,000 次，每次重算独立两样本均值差协方差，收缩系数 0.10。",
    ]
    overall_rows = [[LABELS[r.window],"ON−OFF",f"{r.wald_statistic:.2f}",rounded(r.raw_p),
                     f"{r.new_window_fivefold_wald_statistic:.2f}",rounded(r.new_window_fivefold_raw_p)]
                    for r in omni.itertuples()]
    for window,both in companion.groupby("window",sort=False):
        x = both.set_index("bank")
        overall_rows.append([LABELS[window],"OFF−HC（补充）",f"{x.loc['shared','statistic']:.2f}",
                             rounded(x.loc["shared","raw_p"]),f"{x.loc['fivefold','statistic']:.2f}",
                             rounded(x.loc["fivefold","raw_p"])])
    text += [
        table(["窗口","整体对比","单套 Wald","单套置换 p","五折 Wald","五折置换 p"],overall_rows),
        "ON−OFF 的 12 维整体差异在共享模板两个窗口均可检出，在五折分析中只有主窗达到 p < 0.05。"
        "OFF−HC 的补充整体检验在两窗、两种训练方式下均达到 p < 0.05。"
        " [原配对检验](../results/Pooled_Omnibus_Transition_Results.csv) · [独立组补充检验](../results/Pooled_OFFHC_Companion_Omnibus.csv)",
        "16 格均保留。在原路径定位家族中，12 条不同状态路径乘 3 种历史对比合为 BH36，同态停留用于描述。"
        "另用已离开当前状态的转移作分母，12 条去向乘 3 个对比组成另一个 BH36。下表只列本次关注的两种对比在共享模板中过 BH36 的路径。",
    ]
    hits = edges[edges.passes_fdr & edges.contrast.isin(["OFF-HC","ON-OFF"])].copy()
    text += [
        table(["窗口","对比","分母","路径","单套差值（百分点）","单套 q","五折 q"],
              [[LABELS[r.window],r.contrast,"所有转移" if r.method=="WEiDA" else "仅离开当前态",r.from_state+"→"+r.to_state,
                f"{100*r.mean_diff:+.2f}",rounded(r.fdr_q),rounded(r.new_window_fivefold_fdr_q)] for r in hits.itertuples()]),
        "ON−OFF 在共享模板的全转移分母下，两窗均无单条路径通过 BH36。以离开当前态为条件后，M3 转入 M4 的去向占比在 ON 较低。"
        " [16 格按组的概率](../results/Pooled_Transition_Groups.csv) · [两种分母的逐路径检验](../results/Pooled_Transition_Contrasts.csv)",
        "## 运动评分关联",
        "25 名患者的人工运动评分和 22 名历史日期核实子集沿用同一身份核查。改善量为 OFF 分数减 ON 分数，"
        "改善率再除以各人的 OFF 分数。六人的 OFF 震颤为 0，改善率缺失，震颤绝对改善量仍保留。"
        "五项临床配对变化不依赖模板，见[评分与访视核验](Behavior_Audit.md)。",
        "主窗的持续时间变化 × 五种改善量（BH20）、占用率变化 × 五种改善率（BH20）及同组患者的绝对量复核（BH20）均无条目通过。"
        "OFF 组内四态持续时间 × 五种症状严重度（BH20）也均未通过。"
        "共享模板主窗的 16 项转移 × 五种绝对改善量（BH80）同样未通过。下面列出任一窗口中通过各自 BH80 的条目。",
    ]
    hits = trans[trans.fdr_q.lt(.05)]
    text.append(table(["样本","路径","评分","改善尺度","n","单套 rho","单套 p","单套 q","五折 q"],
                      [[LABELS[r.sample],r.from_state+"→"+r.to_state,ENDPOINTS[r.clinical_endpoint],
                        "改善率" if r.scale=="rate" else "改善量",r.n_pairs,f"{r.rho:+.3f}",
                        rounded(r.raw_p),rounded(r.fdr_q),rounded(r.new_window_fivefold_fdr_q)] for r in hits.itertuples()]))
    focus = trans.query("from_state=='M1' and to_state=='M1' and clinical_endpoint=='tremor' and scale=='rate'").set_index("sample")
    text += [
        f"主窗下，M1 连续停留概率增加较多者往往有较高的震颤改善率，两种训练方式的 BH80 均通过。FD 窗共享模板为 "
        f"rho = {focus.loc['fd_s1','rho']:.3f}、q = {rounded(focus.loc['fd_s1','fdr_q'])}，"
        f"五折则为 rho = {focus.loc['fd_s1','new_window_fivefold_rho']:.3f}、q = "
        f"{rounded(focus.loc['fd_s1','new_window_fivefold_fdr_q'])}。这一关联对删帧与模板训练方式的组合敏感。"
        "共享模板中涉及 M2→M1 与总分改善率、M2→M3 与步态平衡改善量的结果，见表中同窗五折 q。",
        "原 Round 5 三条 M4 路径共同解释总分改善的模型，每个样本只有一个整体检验。",
        table(["样本","单套 R²","单套置换 p","五折 R²","五折置换 p"],
              [[LABELS[r.sample],f"{r.r_squared:.3f}",rounded(r.raw_p),f"{r.new_window_fivefold_r_squared:.3f}",
                rounded(r.new_window_fivefold_raw_p)] for r in joint.itertuples()]),
        "原基线校正的七个预定系数在三个样本中均未通过 BH7。上述临床项目使用同一批历史评分。"
        "本次 25 对中有 21 对两端分别同日，能证实两端均为同一次访视的患者为 0。扫描先后能确定的 24 对均先 ON 后 OFF，"
        "另 1 对未知。上述关联属于同队列探索，扫描顺序和评分访视均限制因果解释。",
        "[全部临床家族](../results/Pooled_Clinical_Family_Summary.csv) · [完整转移与运动评分](../results/Pooled_Transition_Motor.csv) · "
        "[持续时间与评分](../results/Pooled_Duration_Motor.csv) · [占用率与评分](../results/Pooled_Coverage_Motor.csv) · "
        "[OFF 组内症状](../results/Pooled_OFF_Symptom_Duration.csv) · [三路径整体](../results/Pooled_M4_Joint_Response.csv) · "
        "[基线校正模型](../results/Pooled_M4_Baseline_Adjusted.csv)",
        "## 原窗对照与复现",
    ]
    od = compare.query("family=='duration_ON_OFF'").set_index("endpoint")
    ow = compare.query("family=='12D_ON_OFF'").iloc[0]
    text += [
        f"历史共享模板使用原窗 {old_model['common_valid_trs']:,} 帧、{old_model['training_peak_count']:,} 峰。"
        f"旧窗单套 ON−OFF 只有 M4 持续时间通过 BH4（平均 {od.loc['M4','original_shared_effect']:+.2f} 秒，"
        f"q = {rounded(od.loc['M4','original_shared_q'])}）。新窗单套 M2、M3、M4 均通过。旧窗单套 12 维 ON−OFF 整体检验 "
        f"p = {rounded(ow.original_shared_raw_p)}，新窗单套 p = {rounded(ow.annotated_shared_raw_p)}。"
        "旧窗比较保留原有校正家族，两次运行使用同一队列。",
        "[原窗与新窗单套的对应结果](../results/Pooled_Original_Window_Comparison.csv) · [训练核查](../results/Pooled_Model_Audit.json) · "
        "[独立计数与校正核查](../results/Pooled_Independent_Checks.json)",
        "在本轮目录下依次运行以下命令。前置输入为已审计的 65 次扫描逐帧档案、五折结果及本轮私有评分配对表。",
        chr(96)*3+"powershell\npython -B -X utf8 scripts/window_pooled.py\npython -B -X utf8 scripts/window_pooled_stats.py\n"
        "python -B -X utf8 scripts/window_pooled_report.py\n"+chr(96)*3,
    ]
    report = RUN/"reports/Pooled_Sensitivity.md"
    report.write_text("\n\n".join(text)+"\n",encoding="utf-8")
    return report


def main():
    companion = offhc_companion()
    compare = historical()
    validation = verify_frames()
    output = figure()
    report = write_report(companion,compare)
    with Image.open(output) as img:
        img.verify()
    forbidden = {"patient_id","participant_id","scan_id","subject","author_scan_id","person_key","assessment_date"}
    for path in PUBLIC.glob("Pooled_*.csv"):
        assert not forbidden.intersection(pd.read_csv(path,nrows=0).columns),path.name
    validation.update(aggregate_output_csvs=sum(1 for _ in PUBLIC.glob("Pooled_*.csv")),figure_verified=True,
                      offhc_independent_12d_separate=True)
    (PUBLIC/"Pooled_Independent_Checks.json").write_text(json.dumps(validation,indent=2)+"\n",encoding="utf-8")
    for link in re.findall(r"\]\(([^)]+)\)",report.read_text(encoding="utf-8")):
        assert (report.parent/link).is_file(),link
    print(validation,flush=True)


if __name__=="__main__":
    main()
