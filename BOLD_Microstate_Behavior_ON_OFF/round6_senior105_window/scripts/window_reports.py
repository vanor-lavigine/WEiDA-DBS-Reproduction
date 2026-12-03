"""Render the aggregate reports directly from the Round 6 results."""
from pathlib import Path
import json
import pandas as pd

BASE=Path(__file__).resolve().parents[1]
OUT=BASE/"results"
REPORTS=BASE/"reports"


def read(name):
    return pd.read_csv(OUT/(name+".csv"))


def one(table,**keys):
    for name,value in keys.items():
        table=table.loc[table[name].eq(value)]
    if len(table)!=1:
        raise ValueError(f"Expected a single row for {keys}, found {len(table)}")
    return table.iloc[0]


def md_table(header, rows):
    body=["| "+" | ".join(map(str,r))+" |" for r in [header,["---"]*len(header),*rows]]
    return "\n".join(body)


def prob(x):
    return f"{x:.4g}"


def save(name,text):
    (REPORTS/name).write_text(text.rstrip()+"\n",encoding="utf-8")


def fs_report():
    f=read("FS_Joint_BH8")
    paired=read("FS_ON_OFF")
    off=read("FS_OFF_HC")
    assoc=read("FS_Dispersion_BH4")
    primary,quality="senior105_middle","senior105_middle_fd"
    rows=[]
    for c in ["ON-OFF","OFF-HC"]:
        for s in ("M1","M2","M3","M4"):
            a,b=[one(f,contrast=c,state=s,window=w) for w in (primary,quality)]
            rows.append([c,s,f"{a.effect:+.4f} [{a.ci95_low:+.4f}, {a.ci95_high:+.4f}]",prob(a.raw_p),
                         prob(a.bh8_q),f"{b.effect:+.4f}",prob(b.bh8_q)])
    parts=[]
    for s in ("M1","M2","M3","M4"):
        a=one(paired,window=primary,state=s)
        b=one(off,window=primary,state=s)
        x=one(assoc,window=primary,state=s)
        y=one(assoc,window=quality,state=s)
        parts.append([s,f"{a.delta_within_mean:+.4f}",f"{a.delta_between_mean:+.4f}",
                      f"{b.within_difference:+.4f}",f"{b.between_difference:+.4f}",x.n,
                      f"{x.rho:+.3f}",prob(x.raw_p),prob(x.bh_fdr_q),f"{y.rho:+.3f}",prob(y.bh_fdr_q)])
    msg=f"""# 标注窗的网络功能分离

在留出扫描对应的 G1 模板上，以 78 个 ROI 权重的正负划分两个模块。每次扫描用本窗全部保留帧的 ROI 时间序列计算 Pearson FC 和 Fisher-z。两模块所有不重复内部边合并求均值，再减去跨模块边的均值。匹配状态的离散度取该状态全部帧到模板的平均距离。每位患者在每种条件下各提供一个 FS 值。主窗和 FD 窗均采用同一组模板。

{md_table(["对比","状态","均值差 [95% CI]","主窗原始 P","主窗 BH8 q","FD 均值差","FD BH8 q"],rows)}

两对比的 8 项 FS 检验在每个窗口内一起校正。在两个窗口中，M3 的 FS 在 ON 时高于 OFF，M1 和 M3 的 FS 在 OFF 患者中低于 HC。下图菱形表示校正后达到 0.05 的差异。单位为 Fisher-z 差。 [完整双对比 BH8](../results/FS_Joint_BH8.csv) · [同家族新旧窗对照](../results/FS_Window_Comparison.csv)

![两组对比和质量敏感性](../figures/FS_Both_Contrasts.png)

## 患者配对变化及空间离散度

M3 在 ON 时的模块内连接平均增加 0.0389，模块间增加 0.0048，相减得到 FS 增加 0.0341。内外变化只作描述。M2、M3、M4 的 FS 增量与离散度变化均为负相关，两种窗口下都通过四态 BH4。FS 增幅较大的患者，离散度变化通常更偏向下降。两种测量来自同一 ROI 时序，相关性不能区分生物学与测量上的共同成分。

{md_table(["状态","ON−OFF 模块内","ON−OFF 模块间","OFF−HC 模块内","OFF−HC 模块间","配对 n","主窗 ρ","原始 P","BH4 q","FD ρ","FD BH4 q"],parts)}

![患者 FS 配对、模块内外变化及四态离散度散点](../figures/FS_Paired_Components_Associations.png)

![四态 FS 逐人配对差值及总体均值区间](../figures/FS_Paired_Differences.png)

520 个扫描×状态×窗口的 FS 读数均可计算。全部 20 个模板翻转正负后模块内、模块间的边集完全相同，独立按上三角重算的最大 FS 误差低于 1.2×10⁻¹⁶。[各折 ROI 分区](../results/FS_Module_Definitions.csv) · [FS–离散度完整结果](../results/FS_Dispersion_BH4.csv) · [数值复核](../results/FS_Verification.json)
"""
    save("Functional_Segregation.md",msg)


def weida_report():
    cl=read("WEiDA_Clinical_Table_S4")
    picked=cl.loc[cl.predictor.eq("TP_S1_S2")]
    names={"rigidity":"强直","bradykinesia":"运动徐缓","gait":"步态单项","tremor":"震颤","UPDRS3":"运动总分"}
    vals=[[names[r.symptom],r.n,f"{r.original_rho:+.3f}",f"{r.rho:+.3f}",prob(r.raw_p),prob(r.author_bh5_q),prob(r.joint_bh100_q)]
          for r in picked.itertuples()]
    sf=json.loads((OUT/"WEiDA_A3_Same_Frame_Verification.json").read_text(encoding="utf-8"))
    cells=read("WEiDA_A3_Same_Frame")
    pos=cells.loc[cells.group.eq("ALL") & cells.holm16_p_enrichment.lt(.05)].sort_values("excess_percentage_points",ascending=False)
    rows=[[f"W{r.W}–M{r.M}",f"{r.joint_percent:.2f}%",f"{r.expected_joint_percent:.2f}%",f"{r.excess_percentage_points:+.2f}",
           prob(r.holm16_p_enrichment)] for r in pos.itertuples()]
    expression=read("WEiDA_A3_Continuous_Expression")
    pairedvar=read("WEiDA_A3_VAR_M4")
    txt=f"""# 同一标注窗内的师姐 WEiDA 与 A3 对照

## 原论文对应的 W1→W2 与运动评分

按扫描 ID 读取生成这份工作表的 105 MATLAB WEiDA 状态 W1–W4，原生标签与已归档 seed 0 逐帧一致。保留原始一基闭区间后，按同一患者计算 ON−OFF 占用率、段长以及包含自循环分母的转移概率。对 20 项影像变化分别与 5 种症状改善率做双侧 Spearman。原 Table S4 口径对每项影像的五种症状作 BH5，另列将全部 100 项一起校正的结果。全 100 项中有 {int(cl.author_bh5_q.lt(.05).sum())} 项通过各自 BH5，{int(cl.joint_bh100_q.lt(.05).sum())} 项通过 BH100。作者步态为单项，A3 行为报告采用预定的三项步态与平衡合计。两种口径分别保留。[100 项完整结果与旧窗数值](../results/WEiDA_Clinical_Table_S4.csv)

{md_table(["评分","n","原 105 窗 ρ","新窗 ρ","新窗原始 P","每影像 BH5 q","全部 BH100 q"],vals)}

![WEiDA 的 W1 到 W2 概率与各症状改善率](../figures/WEiDA_W1_W2_Clinical.png)

Excel 去掉的首尾段原本就是作者用 WEiDA 标签定义的未完整驻留段。本轮直接计算中间区间，W 段长与作者保存的完整段长逐扫描、逐可定义状态一致。时间窗切换会改变 W 的占用率和转移分母。此处使用作者归档的 W 模型作同窗参照；本轮从窗内峰值重新训练的是 A3。

## W 与 M 的同帧关系

两列标签根据原始扫描与帧号对齐。每次扫描以两套状态各自的占比计算机会期望，患者的两次扫描平分该患者权重。19,999 次扫描内循环移位下，整体互信息为 {sf['mutual_information_nats']:.4f} nat，P={prob(sf['omnibus_shift_p'])}。16 个组合中有 {sf['positive_cells_holm16']} 个通过正向富集 Holm16。25 对 ON−OFF 的整张超额共现矩阵差异 P={prob(sf['paired_change']['p'])}。窗口由 W 的首尾段生成，结果描述这个给定窗内的关系。[四组 4×4 表](../results/WEiDA_A3_Same_Frame.csv) · [组内配对变化](../results/WEiDA_A3_Paired_Excess.csv)

{md_table(["同帧组合","观察联合占比","按边际期望","超额（百分点）","单侧 Holm16 P"],rows)}

![WEiDA 和 A3 的同帧超额共现](../figures/WEiDA_A3_Same_Frame.png)

A3 段切换位置相比 A3 段内部，W 切换率高 {sf['boundaries']['difference_pp']:.2f} 个百分点，两侧移位置换 P={prob(sf['boundaries']['two_sided_shift_p'])}。在两套方法的 16 项连续表达测量中有 {int(expression.holm16.lt(.05).sum())} 项通过 Holm16。以新窗计算 W 状态内变异度与 M4 时长变化，控制头动差的四项关联中有 {int(pairedvar.loc[pairedvar.var_window.eq('excel_window'),'p_holm4'].lt(.05).sum())} 项通过 Holm4。这些检验保留了两种方法自己的状态编号。

[空间匹配](../results/WEiDA_A3_Spatial_Matching.csv) · [A3 段内 W 切换](../results/WEiDA_A3_Within_Episodes.csv) · [细分 24 项](../results/WEiDA_A3_Direct_Switches.csv) · [连续表达](../results/WEiDA_A3_Continuous_Expression.csv) · [切换频率](../results/WEiDA_A3_Switching_Pace.csv) · [W 状态内变异度与 M4](../results/WEiDA_A3_VAR_M4.csv)
"""
    save("WEiDA_Comparison.md",txt)


def overall():
    dur=read("Boundaries_State_Effects")
    omni=read("Boundaries_Transition_Omnibus")
    def getd(variant,contrast,state):
        return one(dur,variant=variant,contrast=contrast,endpoint=state,family="duration")
    def deff(r):
        return f"{r.difference:+.2f} 秒，q={prob(r.q_within_contrast)}"
    hist,main,qc="frozen_original","excel_refit","excel_refit_fd"
    items=[[f"{contrast} {state}",*[deff(getd(v,contrast,int(state[1]))) for v in (hist,main,qc)]]
           for contrast,state in [("OFF-HC","M4"),("ON-OFF","M2"),("ON-OFF","M4")]]
    items.append(["ON–OFF 整体转移",*[f"P={prob(one(omni,variant=v).raw_p)}" for v in (hist,main,qc)]])
    e=read("A3_Window_Exposure")
    counts=[[r.condition,r.scans,r.roi_rows,r.annotated_frames,r.gfp_peaks,r.qc_frames] for r in e.itertuples()]
    corr=read("A3_Historical_Matching").abs_r
    pooled=read("Pooled_Duration_ONOFF")
    pooled_omni=read("Pooled_Omnibus_Transition_Results")
    senior_f=read("FS_Joint_BH8")
    m3=one(senior_f,contrast="ON-OFF",state="M3",window="senior105_middle")
    b=read("Behavior_Transition_Motor")
    a=one(b,from_state="M1",to_state="M1",clinical_endpoint="tremor",sample="main",scale="rate")
    az=one(b,from_state="M1",to_state="M1",clinical_endpoint="tremor",sample="fd_s1",scale="rate")
    wr=one(read("WEiDA_Clinical_Table_S4"),predictor="TP_S1_S2",symptom="UPDRS3")
    approach=one(read("Dynamics_M4_HC_Reference"),window="main")
    paths=read("Dynamics_M4_Dynamics_Paired_Effects")
    def part(k): return one(paths,window="main",metric=k,contrast="ON-OFF").mean_diff*100
    old_main=one(omni,variant="frozen_original")
    new_main=one(omni,variant=main)
    new_qc=one(omni,variant=qc)
    all_f=read("Behavior_Family_Summary")
    nchecks=lambda k: int(one(all_f,sample="main",family=k).passed_bh)
    text=f"""# 师姐 105 中间区间的 BOLD 微状态复跑结果

使用工作表中 65 条原始帧区间，从 105 的 ROI 时序重新选峰、训练五折模板、标记每个有效时间点，再分别比较 ON−OFF 和 OFF−HC。**最稳健的原结论是 OFF 患者的 M4 驻留长于 HC。原报告中的 ON 时 M2、M4 显著缩短，在新的主窗口保留了方向，两项均未通过四态 BH 校正。**

{md_table(["关键结果","原冻结主窗","Excel 全窗重新训练","Excel 全窗再删头动帧"],items)}

旧结果和新结果来自同一批人。前三行的 q 是对同一对比四个状态一起作的 BH4。整体转移为预定 12 维整人置换检验。主窗不满足校正阈值时，敏感性结果单独解释。[新旧逐项结果](../results/Dynamics_Window_Comparison.csv) · [10 种窗口与模板对照](Boundary_Sensitivity.md)

## 1. 标注实际覆盖了什么

工作表中的每一行都与 105 归档的扫描和 MATLAB 完整驻留边界对应。原始采集为 210 帧、TR 2.1 秒，起止帧从 1 起算、含两端。3 份导出的时序从原始第 2 帧开始，已按原始帧号换算。工作表保留的是 WEiDA 标签第一次和最后一次切换之间的中间段。头动用另外的原始 FD 单独核验。

{md_table(["条件","扫描数","ROI 导出帧","Excel 帧","训练候选 GFP 峰","FD 后保留帧"],counts)}

原冻结 A3 共同窗共 12,574 帧，Excel 窗共 12,917 帧，交集 12,376 帧。因边界定义不同，Excel 窗加入旧窗外 541 帧，同时移除旧窗内 198 帧。每名患者 ON 和 OFF 使用同一留出折。在新窗共选出 2,659 个不同 GFP 峰，5 折各自试 50 个起点，训练时每人总权重相等。与历史同折模板匹配的 20 对绝对空间相关为 {corr.min():.3f}–{corr.max():.3f}。在同一 Excel 窗比较固定旧模板和重训模板时，94.46% 的帧标签一致。[输入与训练审计](Input_Window_Audit.md) · [分析方案](../ANALYSIS_PLAN.md)

## 2. 持续时间与健康参照

**OFF 与 HC。** 在 25 名 OFF 患者与 15 名 HC 中，M4 的段长差为 {deff(getd(main,'OFF-HC',4))}。改变边界、模板和头动处理的 10 种分析中，M4 差值均为正并通过各自四态校正。

![OFF与HC的四态段长](../figures/Dynamics_01_OFF_HC_Duration.png)

**同一患者的 ON 与 OFF。** M2 和 M4 的新窗均值差分别为 {getd(main,'ON-OFF',2).difference:.2f} 和 {getd(main,'ON-OFF',4).difference:.2f} 秒，主窗 BH4 q 同为 {prob(getd(main,'ON-OFF',4).q_within_contrast)}。固定旧模板在相同 Excel 窗重解码，M2 q={prob(getd('excel_fixed_template','ON-OFF',2).q_within_contrast)}，M4 q={prob(getd('excel_fixed_template','ON-OFF',4).q_within_contrast)}。因此 ON–OFF 的显著性判断对模板再估计也敏感。[主窗与固定 FD 的完整四态结果](../results/Dynamics_Duration_ONOFF.csv)

![ON与OFF患者配对时长](../figures/Dynamics_02_ON_OFF_Duration.png)

**个体与 HC 的距离。** 主窗的 HC M4 均值为 {approach.hc_center_s:.2f} 秒。以到该均值的绝对距离衡量，{int(approach.n_closer)}/25 名患者在 ON 时更接近它，全组平均距离缩小 {approach.distance_change_mean_s:.2f} 秒（95% 区间 {approach.ci95_low_s:.2f} 至 {approach.ci95_high_s:.2f}）。这是影像距离的描述。[完整参照结果](../results/Dynamics_M4_HC_Reference.csv)

![M4与健康参照的距离](../figures/Dynamics_03_HC_Distance.png)

## 3. 状态转移和 M4 占用

**整体。** 新主窗的联合 Wald={new_main.wald_statistic:.3f}，10,000 次置换 P={prob(new_main.raw_p)}，原窗 P={prob(old_main.raw_p)}。固定 FD 删帧后 P={prob(new_qc.raw_p)}。五种无 FD 的边界/模板设定均达到 0.05，五种加 FD 的设定均高于 0.14。结果支持描述完整标注窗中的条件差异，头动敏感性限制了其稳健性。[整体及收缩参数敏感性](../results/Dynamics_Omnibus_Transition_Sensitivity.csv)

![ON与OFF完整转移矩阵及配对差](../figures/Dynamics_04_Transitions.png)

**逐路径。** 完整分母包含留在原状态的相邻帧。主窗 M4→M1 增加 {part('P41'):.2f} 个百分点，M3→M4 减少 {abs(part('P34')):.2f} 个百分点。采用三对比 × 12 条路径的 BH36，这个分母下 ON–OFF 有 0 条路径通过。以已经离开当前状态的次数为分母时，主窗 M3→M4 和 M4→M2 均通过 BH36（q=0.03105），FD 窗有 0 条通过。两种分母回答不同问题。[全部路径原始 P、BH、Holm](../results/Dynamics_Transition_Corrections.csv)

![M4维持进入退出及区间](../figures/Dynamics_05_M4_Paths.png)

**M4 占用。** ON 相对 OFF 改变 {part('coverage'):+.2f} 个百分点（四态占用 BH4 q={prob(one(dur,variant=main,contrast='ON-OFF',endpoint=4,family='coverage').q_within_contrast)}）。逐人分解得到连续段长分量 {part('coverage_duration_component'):+.2f} 个百分点，出现率分量 {part('coverage_occurrence_component'):+.2f} 个百分点。该分解描述占用率的算术来源。[M4 分量与区间](../results/Dynamics_M4_Dynamics_Paired_Effects.csv)

![M4占用率的两个分量](../figures/Dynamics_06_Coverage_Decomposition.png)

## 4. 运动评分及其与影像的关联

五项临床评分在 ON 时均下降，五项 BH5 全部通过。33 个人工条目重算的运动总分从 OFF 53.32 到 ON 32.64，平均改善 20.68 分。更新影像窗口不会改变患者的原评分。[逐项差值与区间](../results/Behavior_Clinical_Paired.csv)

![五项运动评分配对变化](../figures/Behavior_Clinical_Paired_Changes.png)

A3 主窗的四态持续时间变化 × 五种运动改善量有 {nchecks('duration_absolute')}/20 项通过 BH20，四态占用变化 × 改善率有 {nchecks('coverage_rate')}/20 项通过 BH20。完整 4×4 转移 × 绝对运动改善有 {nchecks('transition_absolute')}/80 项通过 BH80。既定的 OFF 患者内症状分析、日期子集、三条转移的联合模型和基线调整结果见临床分报告。[临床核查与家族全文](Behavior_Audit.md)

![四态持续时间和五项运动改善](../figures/Behavior_Duration_Motor_Associations.png)

补充的转移 × **改善率**家族中，M1→M1 自维持概率变化与震颤改善率相关（n={a.n_pairs}，ρ={a.rho:.3f}，BH80 q={prob(a.fdr_q)}）。6 人的 OFF 震颤为零，改善率无定义。旧窗同一项 q={prob(a.previous_fdr_q)}，本次 FD 窗 q={prob(az.fdr_q)}，不宜视为稳定的行为关联。日期核实 22 对中有 18 人能算震颤改善率，该项 q=0.01386。[完整 480 项转移–行为结果](../results/Behavior_Transition_Motor.csv)

![M1自维持与震颤改善率在三个窗口的变化](../figures/Behavior_M1_M1_tremor_rate.png)

## 5. 功能分离与对应状态的空间离散度

将两对比四态一起作 BH8，ON 相对 OFF 的 M3 功能分离增加 {m3.effect:.4f}（95% CI {m3.ci95_low:.4f} 至 {m3.ci95_high:.4f}，q={prob(m3.bh8_q)}），主要来自模块内连接增加。OFF 与 HC 比较，M1 和 M3 的功能分离较低。固定 FD 后仍是这三项通过 BH8。[功能分离报告](Functional_Segregation.md)

![两种窗口的八项功能分离差异](../figures/FS_Both_Contrasts.png)

M2、M3、M4 的 FS 配对变化与对应状态空间离散度的变化均负相关，两种窗口都通过各自的 BH4。该关系发生在两种影像测量之间。[四态相关、P、q 与 n](../results/FS_Dispersion_BH4.csv)

![模块内和模块间变化及离散度散点](../figures/FS_Paired_Components_Associations.png)

## 6. 放回师姐的 WEiDA 方法看

在完全相同的帧上，用师姐原生 W 序列重算，W1→W2 的 ON−OFF 变化与运动总分改善率相关（n={wr.n}，ρ={wr.rho:.3f}，原始 P={prob(wr.raw_p)}，作者的每项影像五症状 BH5 q={prob(wr.author_bh5_q)}）。将 20 个影像量 × 5 种症状合起来校正，该项 q={prob(wr.joint_bh100_q)}。A3 的 M4→M1 与总分改善率为 ρ=0.211、BH80 q=0.805。W 和 M 来自不同的信号与模型，编号分别保留。[同窗 WEiDA 报告](WEiDA_Comparison.md)

![WEiDA转移与原评分的关系](../figures/WEiDA_W1_W2_Clinical.png)

## 7. 一套共享模板和五折留出模板有何不同

在相同的 2,659 个峰上给全队列共同拟合一套四张模板。共享模板主窗的 ON−OFF 时长变化为 M2 {one(pooled,window='main',endpoint='M2').mean_change:+.2f} 秒、M3 {one(pooled,window='main',endpoint='M3').mean_change:+.2f} 秒、M4 {one(pooled,window='main',endpoint='M4').mean_change:+.2f} 秒，三项均通过 BH4。留出五折主窗的这三项均未通过。两种方法在固定 FD 窗都支持 M2 和 M4 缩短，也都支持 OFF 的 M4 长于 HC。共享模板的整体转移 P 在主窗和 FD 窗分别为 {prob(one(pooled_omni,window='main').raw_p)} 和 {prob(one(pooled_omni,window='fd_s1').raw_p)}。共享模板使用了被评分患者本人的影像进行训练，作为方法敏感性单独解释。[共享模板对照报告与图](Pooled_Sensitivity.md) · [四态数值逐项对照](../results/Pooled_Duration_ONOFF.csv)

![共享四模板与五折留出时长对照](../figures/Pooled_Sensitivity.png)

## 8. 解释范围与复核入口

25 对中 21 对的两种条件均能核到评分与扫描日期相同，能够确认两次均属同一次访视者为 0 对。24 对扫描先 ON 后 OFF，1 对顺序未知。15 名 HC 有影像，未找到可核实的逐人运动评估。窗口改变了影像纳入的帧，无法解决顺序和访视的限制。

- [输入与帧号核对](Input_Window_Audit.md) · [标签边界与固定模板敏感性](Boundary_Sensitivity.md) · [全队列共享四模板对照](Pooled_Sensitivity.md)
- [动力学六项结论与配套图](Dynamics_Audit.md) · [ON/OFF 及 OFF/HC 临床核查](Behavior_Audit.md) · [功能分离](Functional_Segregation.md) · [同窗 WEiDA](WEiDA_Comparison.md)
- [分析方案](../ANALYSIS_PLAN.md) · [独立核验与文件清单](../results/Run_Manifest.json) · [复现入口](../scripts/run_round6.py)

在本实验目录运行 `python -B -X utf8 scripts/run_round6.py` 可重做全套计算，`python -B -X utf8 scripts/run_round6.py --verify-only` 可独立复核既有结果。个体级记录、扫描身份与完整临床散点保存在本地 Git 忽略的 private 目录。
"""
    save("Senior105_Window_Report.md",text)


if __name__=="__main__":
    REPORTS.mkdir(parents=True,exist_ok=True)
    fs_report()
    weida_report()
    overall()

