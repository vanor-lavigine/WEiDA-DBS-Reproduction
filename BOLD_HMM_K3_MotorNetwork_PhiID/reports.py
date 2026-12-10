"""Chinese reports and machine-readable cross-references from verified group outputs."""
from shared import *
import scipy,matplotlib,statsmodels
NAMES=dict(zip(END+['delta_F32'],['总运动分','震颤','步态与平衡','强直','运动迟缓','ΔF32']))
def tbl(columns,rows):
    def line(r):
        return '| '+' | '.join(map(str,r))+' |'
    return '\n'.join([line(columns),line(['---']*len(columns))]+[line(r) for r in rows])
def put(name,content):
    (REP/(name+'.md')).write_text(content.strip()+'\n',encoding='utf-8')
def pv(v):
    return '—' if pd.isna(v) else f'{v:.6f}'.rstrip('0').rstrip('.') if v else '0'
def num(v,p=4):
    return f'{v:+.{p}f}' if abs(v)>=.5*10**(-p) else f'{v:+.2e}'
def ci(r,d=4):
    return f'[{num(r.CI95_lower,d)}, {num(r.CI95_upper,d)}]'
def pick(t,g,k,e=None):
    q=t[(t.network_group==g)&(t.feature==k)]
    if e:
        q=q[q.endpoint==e]
    check(len(q)==1,'single row')
    return q.iloc[0]
def group(t,g):
    return t[t.network_group==g]
def first(t,groups):
    return pd.concat([group(t,g).nsmallest(1,'p_permutation') for g in groups])
def pt(q,adjs=('holm16','holm48')):
    return tbl(['组','指标','OFF','ON','平均 Δ [95% CI]','dz','置换 p']+[v.capitalize() for v in adjs]+['逐人留出同向'],
      [[r.network_group,r.feature,f'{r.mean_OFF:.5f}',f'{r.mean_ON:.5f}',num(r.mean_delta,5)+' '+ci(r,5),num(r.Cohen_dz,3),
        pv(r.p_permutation)]+[pv(r[k]) for k in adjs]+[f'{r.loo_sign_agreement:.0%}'] for _,r in q.iterrows()])
def rt(q,adjs=('holm16','holm32','holm80','holm240')):
    return tbl(['组','指标','终点','ρ [95% CI]','置换 p']+[v.capitalize() for v in adjs]+['留一 ρ 范围','同向率'],
         [[r.network_group,r.feature,NAMES[r.endpoint],num(r.rho)+' '+ci(r,3),pv(r.p_permutation)]+[pv(r[k]) for k in adjs]+
           [f'{r.loo_rho_min:+.3f} 至 {r.loo_rho_max:+.3f}',f'{r.loo_sign_agreement:.0%}'] for _,r in q.iterrows()])
def spatial_table(z):
    return tbl(['原子','统计量','实际值','有符号百分位','绝对值百分位','参照中位数','参照 95% 范围'],
           [[r.feature,dict(mean_delta='平均变化',Cohen_dz='dz',rho_total='总分 ρ',rho_tremor='震颤 ρ')[r.metric],
             num(r.observed,5),f'{r.signed_percentile:.2f}%',f'{r.abs_percentile:.2f}%',num(r.ref_median),
             f'[{r.ref_lower:+.4f}, {r.ref_upper:+.4f}]'] for r in z.itertuples()])
def load(stem):
    return read(OUT/(stem+'.csv'))
def main():
    start=time.perf_counter()
    q=load('Network_PhiID_Paired_ON_OFF')
    m=load('Network_PhiID_Motor_Association')
    f=load('Network_PhiID_S3S2_Association')
    c=load('Network_Conditional_MI')
    cm=load('Network_Conditional_MI_Motor')
    s=load('Network_Spatial_Reference')
    l=load('Network_LeaveOneRegion_Out')
    qc=get(OUT/'Network_QC.json')
    check(qc['status']=='verified','statistics first')
    # Narrative is specific to this frozen cohort. Fail on a changed conclusion.
    for t in [q,m,f,cm]:
        check(not (t.filter(regex='^holm')<.05).any().any(),'changed inference')
    check(set(c[c.holm9<.05].feature)=={'B','C'} and (c.holm9<.05).sum()==6,'CMI')
    check((c.holm3<.05).sum()==8 and int((m.p_permutation<.05).sum())==3,'summary')
    syn=AT[15]
    uv=AT[5]
    sm=pick(q,'MM',syn)
    sg=pick(q,'GLOBAL',syn)
    ss=pick(q,'Specific',syn)
    tr=pick(m,'Specific',uv,'tremor')
    mm=pick(m,'MM',uv,'tremor')
    gg=pick(m,'GLOBAL',uv,'tremor')
    oo=pick(m,'OO',uv,'tremor')
    mt=pick(m,'MM',uv,'total')
    b=pick(cm,'MM','B','gait_balance')
    ref=s[(s.feature==uv)&(s.metric=='rho_tremor')].iloc[0]
    leave=l[l.feature==uv]
    mainq=first(q,MAIN)
    focus=m[(m.feature==uv)&((m.endpoint=='tremor')|((m.endpoint=='total')&m.network_group.isin(['Specific','MM'])))]
    spec=group(m,'Specific')
    top=pd.concat([spec[spec.endpoint==e].nsmallest(1,'p_permutation') for e in END])
    state=first(f,MAIN)
    sb=group(c,'Specific')
    cls=cm[(cm.network_group=='MM')&(cm.endpoint=='gait_balance')&(cm.feature.isin(['B','C']))]
    desc='25 名患者，脑指标按 ON − OFF，运动改善按 OFF − ON。双侧患者级置换 199,999 次。95% CI 为逐项未校正的 10,000 次患者 bootstrap 百分位区间。表中横线表示该校正范围不适用。'
    limitations=f"""相邻三帧窗口共享两个 TR，ξ 还使用整段扫描的观测。状态与 V 共享 BOLD 输入。原三帧 K=3 跨初始化 ARI 中位数为 {qc['ARI']['0.5']:.3f}，范围 {qc['ARI']['0.0']:.3f}–{qc['ARI']['1.0']:.3f}。结论限定于 seed 260812 的冻结状态。{qc['low_cells']}/450 个状态格支持不足，其中包括全部 300 个非对角格。低支持格的扫描概率质量中位数为 {qc['mass_median']:.2%}，最高为 {qc['mass_max']:.2%}。原表中 {qc['strict_both_same_day']}/25 人满足双条件严格同日标记，保留全部配对。结果描述同队列统计关联，因果方向和队列外复现仍待检验。"""
    put('MotorNetwork_PhiID_Main_Report',f"""# STN-DBS 三帧 K=3 感觉运动区域 ΦID

**ON 条件下，B、C 两项条件互信息在三个区域组均降低，联合 Holm9 校正后仍显著。运动区与其余区域的下降幅度相近。** 16 个 ΦID 原子的配对变化、运动改善关联和软转移关联中，校正后显著项均为 0。

最值得复核的探索性结果为 **U_V→U_V 的 ΔSpecific 与震颤改善正相关**。ρ = {tr.rho:.4f}，95% CI {ci(tr)}，置换 p = {pv(tr.p_permutation)}，单终点 Holm16 p = {pv(tr.holm16)}，两终点联合 Holm32 p = {pv(tr.holm32)}。

{desc}

MM 指双侧中央前回、辅助运动区、中央后回和中央旁小叶内部 28 对。MO 指这 8 区与其他 70 区之间的 560 对。OO 指其余 70 区内部的 2,415 对。Specific = MM − OO。原子箭头表示当前到下一时刻的信息结构，S3→S2 表示 HMM 状态转移。

## 1　各组哪些原子随 ON/OFF 改变

MM、MO、OO 分别有 8、8、9 项原始置换 p < 0.05。各组 Holm16 和联合 Holm48 后均为 0 项。下表展示每组原始置换 p 最小的原子，均值与变化单位为 nat。[全部配对检验](MotorNetwork_PhiID_Paired_Report.md)

{pt(mainq)}

## 2　运动区内 Syn→Syn 的方向

MM 从 {sm.mean_OFF:.5f} 降至 {sm.mean_ON:.5f}，平均变化 {num(sm.mean_delta,5)} nat，95% CI {ci(sm,5)}，dz = {sm.Cohen_dz:.3f}，置换 p = {pv(sm.p_permutation)}，Holm16 p = {pv(sm.holm16)}。全脑同向下降 {abs(sg.mean_delta):.5f} nat。MM 与 OO 的变化之差为 {num(ss.mean_delta,5)} nat，Holm16 p = {pv(ss.holm16)}。

## 3　运动区内 U_V→U_V 与总分和震颤

总分 ρ = {mt.rho:.4f}，震颤 ρ = {mm.rho:.4f}。震颤达到原始 p < 0.05，两项均未通过校正。正相关表示个体的脑指标变化越偏正，评分改善通常越大。

{rt(focus)}

## 4　哪些原子具有运动区特异性变化

直接检验 ΔMM − ΔOO 后，16 个原子的原始 p 均 ≥ {pv(group(q,'Specific').p_permutation.min())}，Holm16 均为 1。跨区、运动区内相对跨区及交互对比的 48 项补充检验也均未通过 Holm48。

## 5　特异性与五项运动改善

五项评分均无通过校正的原子。以下列出每个终点原始 p 最小的一项。总分、震颤为主要终点，五项合并为扩展分析。[全部临床关联和全脑复核](MotorNetwork_PhiID_Motor_Report.md)

{rt(top,('holm16','holm32','holm80'))}

## 6　与 S3→S2 软发生率的关系

四组共 64 项均未达到原始 p < 0.05。MM 中绝对值最大的相关为 {state.iloc[0].feature}，ρ = {state.iloc[0].rho:.4f}，置换 p = {pv(state.iloc[0].p_permutation)}，Holm16 和 Holm64 均为 1。[转移关联](MotorNetwork_PhiID_S3S2_Report.md)

## 7　条件互信息与全脑结果

已知当前状态后，脑区信号与下一状态之间的附加信息 B 减少。已知下一状态后，当前状态与下一时刻信号之间的附加信息 C 也减少。三个分组的 6 项均通过 Holm9，全脑 B、C 也通过 Holm3。D 的 MM 点估计降幅较大，MM−OO 的区间跨零。三项直接空间对比均未通过 Holm3。

{pt(c[(c.network_group.isin(['MM','MO','OO','GLOBAL']))&(c.feature.isin(['B','C']))],('holm3','holm9'))}

MM 的 ΔB 与步态和平衡改善 ρ = {b.rho:.4f}，95% CI {ci(b)}，置换 p = {pv(b.p_permutation)}，Holm15 p = {pv(b.holm15)}，联合 Holm45 p = {pv(b.holm45)}。所有条件信息与评分的关联均未通过校正。[条件互信息详表](MotorNetwork_Conditional_MI_Report.md)

## 8　与随机双侧集合相比的位置

U_V→U_V 的震颤相关处在 10,000 个随机集合的有符号第 {ref.signed_percentile:.2f} 百分位、绝对值第 {ref.abs_percentile:.2f} 百分位。其组均变化 dz 的绝对值百分位为 {s[(s.feature==uv)&(s.metric=='Cohen_dz')].iloc[0].abs_percentile:.2f}%。参照仅匹配双侧结构与区域数量，百分位用于空间描述。

## 9　是否依赖单个患者或一对脑区

逐人留出后，该震颤相关的 ρ 为 {tr.loo_rho_min:.3f}–{tr.loo_rho_max:.3f}，25 次均为正。每次移除一对双侧区域后，ρ 为 {leave.rho_tremor.min():.3f}–{leave.rho_tremor.max():.3f}，移除辅助运动区时最弱。方向稳定，幅度随区域构成变化。Syn→Syn 的特异性平均变化在留出区域后出现方向翻转。[空间及留一分析](MotorNetwork_PhiID_Spatial_Specificity.md)

## 10　全脑平均会稀释运动相关差异吗

有这种可能。MM 只占全脑脑区对的 0.93%，OO 占 80.42%。U_V→U_V 与震颤的 ρ 在 MM 为 {mm.rho:.3f}，OO 为 {oo.rho:.3f}，全脑为 {gg.rho:.3f}。ΔSpecific 与改善的相关直接使用患者内空间差，两个相关系数之间的差异尚未单独检验。B、C 在三个分组的降幅很接近，支持广泛分布的变化。

## 解释范围和材料

{limitations}

[方法](MotorNetwork_PhiID_Method_Report.md) · [质量核验](MotorNetwork_PhiID_QC_Report.md) · [31 页矢量图册](../figures/MotorNetwork_PhiID_Figures.pdf) · [复现步骤](../Run.md)

![各组配对效应](../figures/Paired_Effects.png)

![运动区特异性与评分](../figures/Motor_Specific.png)
""")
    detail=[]
    for g in GN:
        tab=group(q,g)
        if g in MAIN:
            detail.append(f'![{g} 原子图](../figures/Atoms_{g}.png)')
        detail.append('## '+g+'\n\n'+pt(tab))
    put('MotorNetwork_PhiID_Paired_Report',f"""# 各网络及空间对比的条件变化

{desc} 均值和 Δ 的单位为 nat。dz 是平均差除以配对差的样本标准差。同向率为每次留出一名患者后组平均变化与完整队列同向的比例。带符号原子上升可表现为负值接近零，生理含义需结合变量与其他原子理解。

主对比为 Specific 的 Holm16。MM、MO、OO 各自 Holm16 并另合并 Holm48。三个补充空间对比另用一组 Holm48。全脑单独 Holm16，仅作复核。各校正家族均无显著项。原始置换 p、双侧配对 t、方向人数、dz 区间和逐人留出范围均见[128 项原始统计表](../results/Network_PhiID_Paired_ON_OFF.csv)。

![森林图](../figures/Paired_Effects.png)

"""+'\n\n'.join(detail))
    put('MotorNetwork_PhiID_Motor_Report',f"""# ΦID 变化与运动改善

{desc} 所有预定家族通过项为零。下表列出所有原始 p < 0.05 的项目。三项均为脑区联合信号独特信息的跨时保留 U_V→U_V 与震颤改善的关系。

{rt(m[m.p_permutation<.05].sort_values('p_permutation'))}

## 主要临床检验

先对每位患者求 MM−OO，再做 ON−OFF，最后与评分改善作秩相关。ρ 描述空间差与改善的单调关系。相关系数相减对应另一个统计问题。每个主要终点做 Holm16，总分与震颤联合做 Holm32，五项评分联合做 Holm80。

{rt(spec[spec.endpoint.isin(END[:2])].sort_values(['endpoint','p_permutation']),('holm16','holm32','holm80'))}

## 各网络和全脑对照

MM、MO、OO 的 240 项检验按组和终点各做 Holm16，另做联合 Holm240。下表以 U_V→U_V 为例。全部 400 项含全脑和 Specific 均有 25 人，逐人留出 25 次。全脑总分和震颤作为历史复核，其他三项为探索。

{rt(m[m.feature==uv])}

原全脑 32 项的 ρ、9,999 次置换 p、Holm16 和 Holm32 已逐项复现。历史 U_V→U_V 与震颤的 ρ = {gg.rho:.4f}，原置换 p = 0.0667，本次 p = {pv(gg.p_permutation)}。两次使用不同置换种子与次数。

[新置换全部结果](../results/Network_PhiID_Motor_Association.csv) · [历史复现对照](../results/Global_Historical_Replication.csv)

"""+'\n\n'.join(f'![{g} 评分关联](../figures/Motor_{g}.png)' for g in MAIN))
    put('MotorNetwork_PhiID_S3S2_Report',f"""# ΦID 与 S3→S2 软发生率的变化

**64 项检验的最小原始 p 为 {pv(f.p_permutation.min())}。** 四个组的 Holm16 和合并 Holm64 均无通过项。每组绝对相关最大的一项如下。

{rt(state,('holm16','holm64'))}

每次扫描的 F32 为同段相邻中心联合后验 ξ(3,2) 之和除以该扫描全部有效相邻中心对数。保留全部九格参与 ΦID。两种脑指标统一按 ON − OFF，采用患者级双侧 Spearman 置换。95% CI 为逐项患者 bootstrap 区间。

[原转移报告](../../BOLD_HMM_K3_SoftTransition_PhiID/reports/SoftTransition_Motor_Association_Report.md)中，软 F32 的患者平均值从 OFF 0.5433% 降至 ON 0.0609%。软 ΔF32 与总分、震颤的 Holm9 p 分别为 0.0396、0.0495。本轮检验的是 ΔΦID 与 ΔF32。二者共享状态估计，低概率软转移的秩可能受极小权重影响。

[64 项明细](../results/Network_PhiID_S3S2_Association.csv)

"""+'\n\n'.join('## '+g+'\n\n'+rt(group(f,g),('holm16','holm64')) for g in MAIN))


    put('MotorNetwork_Conditional_MI_Report',f"""# 条件互信息及运动改善

**B、C 在 MM、MO、OO 中均随 ON 下降。** 三组的六项结果通过联合 Holm9。全脑 B、C 也通过单独的 Holm3。运动区内相对其余区域的 B、C、D 变化均未通过 Holm3。

{desc} 表中均值和变化以 nat 表示。

## 从每个脑区对的九项 MI 取差

令 V 为当前两个脑区的联合 BOLD，S 为当前状态，撇号表示下一中心。

- A = I(S; S′)。同一扫描的每对脑区共享同一个值，仅在全脑配对一次，评分单列 Holm5。空间差理论为零。
- B = I(V,S; S′) − A = I(V; S′ | S)。已知当前状态后，联合信号与下一状态之间的附加信息。
- C = I(S; V′,S′) − A = I(S; V′ | S′)。已知下一状态后，当前状态与下一信号之间的附加信息。
- D = I(V,S; V′,S′) − A − B − C = I(V; V′ | S,S′)。给定两个状态后，相邻联合信号间保留的信息。

## ON/OFF 配对

{pt(c,('holm1','holm3','holm9'))}

A 的原始 p = {pv(pick(c,'GLOBAL','A').p_permutation)}，仅一项检验。运动区内 D 的平均变化为 {num(pick(c,'MM','D').mean_delta,5)}，全脑为 {num(pick(c,'GLOBAL','D').mean_delta,5)}，MM−OO 的 dz = {pick(c,'Specific','D').Cohen_dz:.3f}，Holm3 p = {pv(pick(c,'Specific','D').holm3)}。

![条件互信息变化](../figures/Conditional_MI.png)

## 与五项评分改善的关联

各组 B、C、D 与五项评分共 15 项，分组校正后另合并三个网络为 Holm45。全脑和 Specific 各自校正。所有临床检验均未通过校正。下表为绝对相关达到 0.40 的探索性估计。

{rt(cm[cm.rho.abs()>=.40].sort_values('p_permutation'),('holm15','holm45'))}

## 误差检查

每个脑区对均核验 A+B+C+D 与总 MI 的一致性。B 有 2,717 个微负估计，绝对值均小于 10⁻¹² nat。C 有 6,180 个负估计，其中 52 个绝对值超过 10⁻¹² nat，最小值为 {qc['cmi'][2]['minimum']:.4g} nat。52 个值的绝对值均低于对应组成项积分 SE 之和，最大比值为 {qc['cmi'][2]['max_ratio_above_1e_12']:.3f}。全部保留原值。共用积分点会引入相关，SE 之和仅作保守的量级参照。A、D 没有负估计。负的组间差或 ON−OFF 差具有方向含义，另行解释。

[配对统计](../results/Network_Conditional_MI.csv) · [80 项运动检验](../results/Network_Conditional_MI_Motor.csv) · [数值审计](../results/Conditional_MI_Numerics.csv)
""")
    region_names={'Precentral':'中央前回','Supp_Motor_Area':'辅助运动区','Postcentral':'中央后回','Paracentral_Lobule':'中央旁小叶'}
    leave_table=tbl(['移除双侧区域','ΔSpecific','dz','总分 ρ','震颤 ρ'],[[region_names[r.drop],num(r.mean_delta,5),num(r.Cohen_dz),num(r.rho_total),num(r.rho_tremor)] for r in leave.itertuples()])
    put('MotorNetwork_PhiID_Spatial_Specificity',f"""# 解剖空间参照和双侧留一

**U_V→U_V 的特异性变化与震颤改善的正相关位于随机集合分布的上端。** 有符号百分位为 {ref.signed_percentile:.2f}%，绝对值百分位为 {ref.abs_percentile:.2f}%。对应的临床 Holm16 p 为 {pv(tr.holm16)}，主要两终点 Holm32 p 为 {pv(tr.holm32)}。

## 同规模随机参照

按照 AAL78 名称组成 39 对左右同名区，剔除 4 对运动区后剩余 35 对。从 52,360 种组合中无放回抽取 10,000 种。每组都将未选中的 70 区重新划入 O，其中包括原先的运动区。全部 25 人和两种条件逐次保持配对。经验百分位按低于实际值的比例加相等比例的一半计算。各随机集合存在空间重叠，区域距离、体积和空间自相关尚未控制。下表的百分位仅用于描述，统计显著性来自预定的患者检验。

{spatial_table(s[s.feature.isin([uv,syn])])}

![震颤关联的空间参照](../figures/Spatial_rho_tremor.png)

## 依次移除一对运动脑区

剩余 6 区组成 M，其他 72 区构成 O，MM、MO、OO 分别为 15、432、2,556 对。下表为 U_V→U_V 的变化。四次留一的平均空间差均为负，震颤相关均为正。移除辅助运动区后震颤相关由 {tr.rho:.3f} 降至 {leave.rho_tremor.min():.3f}。方向较稳，幅度受解剖组成影响。

{leave_table}

16 个原子中有 8 个的平均空间变化在四次留一中始终同向，7 个的震颤相关始终同向。Syn→Syn 的平均空间变化范围为 {l[l.feature==syn].mean_delta.min():+.5f} 到 {l[l.feature==syn].mean_delta.max():+.5f} nat。保留初始 8 区定义。

## 患者影响

U_V→U_V 的 ΔSpecific 与震颤改善在逐人留出时为 {tr.loo_rho_min:.4f} 至 {tr.loo_rho_max:.4f}。完整队列中 MM 的同一关联为 {mm.rho:.4f}，逐人留出为 {mm.loo_rho_min:.4f} 至 {mm.loo_rho_max:.4f}。同向率均为 100%。单例留出覆盖一名患者的影响，多例联合影响与外部泛化仍待研究。

[全部 64 个空间参照](../results/Network_Spatial_Reference.csv) · [四次留一的全部原子](../results/Network_LeaveOneRegion_Out.csv)

![平均变化](../figures/Spatial_mean_delta.png)

![配对效应](../figures/Spatial_Cohen_dz.png)

![总分关联](../figures/Spatial_rho_total.png)
""")
    put('MotorNetwork_PhiID_Method_Report',f"""# 方法与统计设计

本轮为同队列探索性后续实验。采用[预先冻结的分析方案](../Protocol.md)和[配置](../config.yaml)。参考提交为 {CFG['reference']}。历史输入与本轮统计分开保存。

## 1　复用三帧 K=3 的后验加权结果

原模型在 65 次扫描上拟合，包含 25 名患者的两种条件和 15 名对照。本轮仅纳入 25 名患者的 50 次扫描。三帧观测按前、中、后排列，共 234 维，状态归给中心。TR = 2.1 秒，lag = 1。每个有效相邻中心对使用同一连续段内的联合后验 ξ。扫描边界、头动缺口和片段末端均不产生相邻对。

V 由两个脑区在标准化前的实值 BOLD 中心帧组成，S 为离散 HMM 状态。原实验按 ξ 估计四维联合密度，λ = 0.10，相对岭参数 10⁻⁶。九项 MI 是 V、S、(V,S) 与下一时刻同序变量之间的组合，均以自然对数计算。原实验按 MMI 双冗余格进行 Möbius 反演。R、U_V、U_S、Syn 依次代表冗余、脑区联合信号独特、状态独特与协同信息。箭头从当前结构指向下一中心的结构。

## 2　按解剖位置划分

核心感觉运动集合覆盖初级运动、辅助运动、躯体感觉与中央旁小叶。双侧中央前回、辅助运动区、中央后回、中央旁小叶的零基索引分别为 0/1、18/19、52/53、64/65。本实验采用 AAL 解剖定义，与 Yeo 标准功能网络的划分方式不同。

![脑区对分组](../figures/ROI_Pair_Groups.png)

[78 区名称和半球](../results/Motor_ROI_Definition.csv) · [3,003 对映射](../results/Motor_ROI_Pair_Mapping.csv)

## 3　先取原子再做空间平均

每个脑区对原有的 16 个原子保留正负号，按 MM、MO、OO、GLOBAL 分别等权平均。MMI 的取最小值运算是非线性的，因而九项 MI 另行汇总。加权恒等式为 GLOBAL = (28 MM + 560 MO + 2415 OO) / 3003。

- Specific = MM − OO，直接刻画运动区内相对其余区内的差异。
- CrossSpecific = MO − OO，刻画跨区相对其余区内的差异。
- WithinSpecific = MM − MO，刻画运动区内相对跨区的差异。
- Interaction = MM − 2 MO + OO。若每对值可写成两个节点贡献之和，三组均值分别等于 2m、m+o、2o，组合后为零。

## 4　患者级推断

{desc} 符号翻转共享每位患者的符号，统计量为配对均值除以均值标准误。报告 dz = 平均差 / 配对差样本标准差。普通配对 t 仅作复核。相关按平均秩计算，整行打乱一名患者的五项改善，保留终点间相关结构。S3→S2 同样以整名患者为单位。每次 bootstrap 均在配对抽样后重新排名。留出一人后重算 24 人估计，方向按完整样本的符号判断。

双侧置换 p = (1 + 极端次数) / 200000。按各自家族将 p 升序排列，第 i 项乘以 m−i+1，再取截至该项的累计最大值并限定在 1 以内。家族边界详见[方案](../Protocol.md)。校正依据为置换 p。未校正区间只描述逐项不确定性。所有随机环节使用种子 {SEED}，独立启动对应随机数生成器。

## 5　结果范围

{limitations}

[原估计方法](../../BOLD_HMM_K3_SoftTransition_PhiID/reports/SoftPhiID_Method_Report.md) · [结果首页](MotorNetwork_PhiID_Main_Report.md)
""")
    stats=load('Network_Support')
    sup=tbl(['组','条件','有效扫描×脑区对','低支持格/225','非对角低支持格','低支持质量中位数','最大 SE'],
              [[r.network_group,r.condition,r.valid_pairs,r.low_cells,r.low_off_diagonal,f'{r.median_low_mass:.3%}',f'{r.max_se:.6f}'] for r in stats.itertuples()])
    e=qc['max_errors']
    checks=tbl(['检查','最大绝对误差'],[[k,f'{v:.3g}'] for k,v in e.items()])
    ranks=load('Network_Atom_Rank')
    deps=load('Network_Atom_Dependence')
    wide=deps.pivot(index=['network_group','feature_a'],columns='feature_b',values='pearson').reindex(
        index=pd.MultiIndex.from_product([GN,AT],names=['network_group','feature_a']),columns=AT)
    csv(wide.reset_index(),OUT/'Network_Atom_Correlations.csv')
    put('MotorNetwork_PhiID_QC_Report',f"""# 输入、数学与统计核验

**25/25 人、50/50 扫描、150,150/150,150 个扫描与脑区对组合通过。** 全部 1,250 张特征矩阵对称、对角线为 NA，顺序、上三角和下三角与原始数值相符。保留全部 3,003 对。OFF 为 4,434 个有效相邻中心对，ON 为 4,102 个。

[冻结记录](../results/Freeze.json)包含分支、Git 提交、原始输入清单摘要和配置。核对 58 个版本文件、{qc['frozen_files']} 个锁定文件和原流程 {qc['upstream_hashes']} 个上游输入。计算指纹为 {qc['fingerprint']}。50 份归档均核验扫描级 SHA256、特征与 ROI 顺序、正则化完成标志、SE、π 和支持状态。逐帧 ξ 与原完整后验完全相同。原 HMM、状态、后验、混合模型及积分均直接复用。

## 样本支持

{sup}

W 或 Kish 小于 10 沿用原模型低支持标记。相同扫描的分组共享同一九格，表内各组的低支持格数不可相加。最大积分 SE 为 {qc['max_se']:.6f} nat，最小协方差特征值 {qc['min_eigenvalue']:.6g}，最大条件数 {qc['max_condition']:.2f}。四次独立扰乱估计的 SE 衡量积分精度，患者抽样误差另由配对 bootstrap 给出。临床表中 date_verified 为真的有 {qc['date_verified']} 人，strict_both_same_day 为真的有 {qc['strict_both_same_day']} 人。各分析均为原有 25 人。

## 一致性

检验 GLOBAL 加权均值、总互信息重构、条件信息和及状态格关系。I(S; S′) 等于 R→R、R→U_S、U_S→R、U_S→U_S 四项之和，同一扫描的空间差应为零。MI 与原子的容差为 10⁻¹⁰ nat。逐对后验质量与边缘沿用 10⁻⁸ 容差。时间索引和硬标签要求完全一致。

{checks}

## 代数依赖与检验家族

ΔMM、ΔMO、ΔOO、ΔGLOBAL 的 25×16 变化矩阵数值秩均为 12。四类空间对比的秩均为 11，阈值 10⁻¹⁰。各组均有下列两组三元关系，等式按同一容差判定。

- R→U_V = U_S→R = −U_S→U_V
- R→U_S = U_V→R = −U_V→U_S

MMI 的最小值选择产生这些数据内的代数依赖。四个状态格原子的空间差之和还受共同状态 MI 约束。保留全部 16 项的预定校正范围。相关矩阵同时给出 Pearson 和 Spearman，下方链接包括逐项残差及奇异值范围。

[16×16 Pearson 矩阵](../results/Network_Atom_Correlations.csv) · [双相关矩阵长表](../results/Network_Atom_Dependence.csv) · [相同和相反组合](../results/Network_Atom_Identities.csv) · [矩阵秩](../results/Network_Atom_Rank.csv)

## 置换、bootstrap 和复现

独立核验 {qc['verified_paired']} 个配对检验和 {qc['verified_associations']} 个相关检验。按符号和的绝对值复算学生化检验，按中心化平均秩内积复算相关置换，按重抽患者频数构造经验秩复算 bootstrap。两类置换 p 和 Holm 校正的最大差均为 0。历史 32 项临床关联按旧种子及次数全部复现。无常量检验或无效 bootstrap 重复。首次复核发现 3 项留一同向率受零秩相关的舍入残差影响，已将绝对值低于 10⁻¹⁴ 的数值相关按精确零判断，全部留一结果与独立计算一致。原始 MI 和 ΦID 的符号和数值均保留。

空间参照从 {qc['spatial']['population']:,} 种组合抽取 {qc['spatial']['unique_draws']:,} 个独特集合。节点求和与直接划分的均值最大偏差为 {qc['spatial']['max_direct_error']:.3g} nat。独立抽查 8 组全部效应和相关，最大偏差为 {qc['inference_max_error']['reference_direct']:.3g}。

{limitations}

[核验明细](../results/Network_QC.json) · [条件信息数值误差](../results/Conditional_MI_Numerics.csv) · [返回主报告](MotorNetwork_PhiID_Main_Report.md)
""")
    stage('reports',start)
if __name__=='__main__':
    main()
