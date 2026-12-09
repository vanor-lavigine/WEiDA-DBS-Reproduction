from diagnostics import *
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

def save(name,body):(REP/(name+".md")).write_text("# "+name+"\n\n"+body,encoding="utf8")
def main():
    diag=pd.read_csv(OUT/"audit/Scope_diagnostics.csv")
    st=diag[~diag.scope.str.startswith("transition")]
    summ=st.groupby(["model","scope"]).agg(pairs=("n","sum"),scans=("eligible","sum"),mean_FO=("fo","mean"),runs=("runs","sum"),mean_dwell_s=("dwell","mean"),sts=("sts","mean"),rtr=("rtr","mean"),total_MI=("Total_MI","mean"),gaussian_flag_fraction=("p_normal_below_05","median"),ess_median=("median_ess","median")).reset_index()
    summ.to_csv(OUT/"statistics/Scope_summary.csv",index=False)
    peaks=pd.read_csv(OUT/"statistics/Spatial_peaks.csv")
    best=peaks[(peaks.metric=="sts")&(peaks["rank"]==1)]
    stability=pd.read_csv(OUT/"audit/Split_half.csv")
    stab=stability[stability.scope.str.startswith("state")].groupby(["model","atom"]).agg(n=("rho","count"),median_rho=("rho","median")).reset_index().sort_values(["model","median_rho"],ascending=[True,False])
    stab.to_csv(OUT/"statistics/Split_half_summary.csv",index=False)
    gs=pd.read_csv(OUT/"statistics/group_summary.csv");edge=pd.read_csv(OUT/"statistics/Edge_sensitivity.csv")
    null=pd.read_csv(OUT/"surrogate/Group_Null.csv")
    ms=pd.read_csv(OUT/"model_comparison/Matching.csv")
    comp=pd.read_csv(OUT/"statistics/Model_Comparison.csv")
    clinical=[];primary=[]
    for m,name in zip(MODELS,["SingleFrame","ThreeFrame"]):
        g=pd.read_csv(OUT/"statistics"/(name+"_Motor_Association.csv"));clinical.append(g.assign(model=m))
        p=pd.read_csv(OUT/"statistics"/(name+"_ON_OFF.csv"));primary.append(p[p.metric=="sts"].assign(model=m))
    clinical=pd.concat(clinical);primary=pd.concat(primary)
    mot=clinical[(clinical.endpoint=="total")&(clinical.metric=="sts")][["model","state","n","rho","p","q"]]
    grouptext="以人作为统计单位。每个模型、每个对比分别校正。扫描级、脑区对级检验结果如下。\n\n"+table(gs)+"\n\n持续协同的患者内 ON−OFF 结果（量纲 nats，效应为配对标准化差值）：\n\n"+table(primary[["model","state","n1","difference","effect","lo","hi","p","q"]])+"\n\nOFF−HC 中通过参数检验 Holm 校正的项及额外精确置换（exact_p 为未校正值）：\n\n"+table(edge)+"\n\n单帧三项位于同一脑区对，数值大小受同一分解约束；每项仅 3 名 HC，精确置换只有 286 或 364 种分组。其分辨率不足以支持与原脑区对家族相同的多重校正。这些位置在另一模型未重现。\n\n运动改善为总分 OFF−ON，信息量变化为 ON−OFF。持续协同结果如下；全部可检验的总分及次要终点均无 Holm 显著项。\n\n"+table(mot)
    save("06_Group_Statistics",grouptext)
    joint=pd.read_csv(OUT/"model_comparison/Matched_motor.csv")
    modeltext="在共同有效中心用四状态后验相关做一对一最大和匹配；按被试整组自助重抽 500 次，bootstrap_match 表示保持该匹配的比例。\n\n"+table(ms)+"\n\n单帧重算时将标签限制在三帧中心，使用相同扫描、原始时钟和可用配对范围。维护状态进一步按各自标签筛选。表中空间相似度为逐扫描脑区对 Spearman 的中位数。\n\n"+table(comp)+"\n\n全局同支持集的逐脑区对与逐原子结果一致，这是共同输入的校验。单帧 S2 对三帧 S3 的匹配最可重复；最高后验相关仍仅约 0.39。两模型对同一匹配状态均达标、且 ON 和 OFF 均达标的患者极少；不能据此判定两模型的临床效应等价。交集上的 OFF−HC、ON−OFF 和运动关联见 outputs/model_comparison/Matched_contrasts.csv 与 Matched_motor.csv。\n\n"+table(joint[(joint.metric=="sts")&(joint.model=="single")][["single","three","n"]])
    save("07_Model_Comparison",modeltext)
    labels={"r":"两区各自均可读出的冗余信息","x":"第一个脑区独有信息","y":"第二个脑区独有信息","s":"必须联合两区读出的协同信息"}
    atoms=pd.DataFrame([dict(编号=k,原子=a,过去=labels[a[0]],现在=labels[a[2]]) for k,a in enumerate(AT,1)])
    methods="""对每对 AAL 脑区建立四维样本 [i(t−1), j(t−1), i(t), j(t)]。估计样本协方差，互信息由 ½ ln(|ΣA||ΣB|/|ΣAB|) 得到，单位 nats。对过去和现在分别使用双源四节点信息格（r,x,y,s）。单侧冗余取对应两个平均互信息的较小值，双侧冗余取四个单变量跨时互信息最小值。对两侧累积信息分别作 Möbius 反演，得到下表 16 项，总和为两区过去与现在的联合互信息。保留带符号结果。交换两区时 x、y 标签一起互换；单一方向原子与对应交换原子互为转置，对称汇总与自身转置相等，对角线为空。

沿用 Luppi 的持续冗余 rtr 与持续协同 sts。Unique 专指独有信息在原区持续（xtx+yty），Information_Transfer 为两区独有信息的交叉传递（xty+ytx）。其他冗余、独有、协同之间的重组以各原子分别保存。四个汇总不是完备划分。使用文献 MATLAB 实现 a633cc1 对照信息格和命名，批量求解与参考 Python 6c5f2e9 的局部原子均值进行数值比对。没有复现 Luppi 的血流动力学去卷积；此处输入为冻结窄带 BOLD。[原论文](https://doi.org/10.1038/s41593-022-01070-0) · [MATLAB 求解器](https://github.com/pmediano/PhiID/blob/a633cc1354b83be513a80166bc7f6c39e7fc7394/PhiIDFull.m) · [验证用 Python 代码](https://github.com/Imperial-MIND-lab/integrated-info-decomp/tree/6c5f2e9d33c985efbdf875d45cb5a2a6a5cdbf44)

"""+table(atoms)+"""

单扫描、单范围至少 40 对相邻 TR 才估计。此项为分析前设置的操作门槛，尚无本队列 ΦID 精度校准。只计同一扫描相邻原始 TR，维持要求前后标签一致，转移要求指定方向。过去、现在均须有模型标签。占比为有效标签帧的比例，驻留为连续标签段帧数×2.1 秒。每范围保存四维协方差和极值特征值。非正定或条件数≥10¹⁰标记失败。Mardia 峰度近似 p 仅作描述；针对四维向量各分量的段内相邻样本估计 lag-1，给出高斯 AR(1) 方差估计的启发式有效样本量 n(1−ρ²)/(1+ρ²)，其适用对象与 ΦID 估计量不同。相邻样本过少时留缺失。

患者内用配对 t 检验，OFF−HC 用 Welch t 检验，95% 区间为原始均值差区间。标准化效应分母分别为配对差值标准差、两组方差均值的平方根。输出各组 Shapiro 与 Levene 诊断；不足三人或近乎零标准误的项目留缺失。按模型、对比分别 Holm 校正 4×19 项，边级家族再乘 3,003。两项别名以其原子行报告。总分、步态平衡、强直、运动迟缓、震颤分别以患者级 Spearman 和 9,999 次打乱评分置换检验，按模型、终点分别 Holm76。强偏态、零值集中及很小的独立组样本限制参数推断。

替代检验预设覆盖全部 78 区的 39 个随机不重叠脑区对，使用固定原始标签，在每段连续有效 BOLD 内逐 ROI 独立随机化 Fourier 相位，保留段内功率谱、DC 及 Nyquist 振幅。对 1,000 组替代的条件内跨人均值做双侧秩检验，同模型、同条件内 Holm80。零假设为保留各区段内功率谱、破坏跨区相位关系后仍可产生观测效应。短段、固定标签和窄带处理限制解释。完整流程重解码未实施。
"""
    save("03_PhiID_Methods",methods)
    for m,name in zip(MODELS,["04_SingleFrame_Report","05_ThreeFrame_Report"]):
        transition=diag[(diag.model==m)&diag.scope.str.startswith("transition")].groupby("scope").agg(pairs=("n","sum"),max_per_scan=("n","max"),eligible=("eligible","sum")).reset_index()
        save(name,table(summ[summ.model==m])+"\n\nFO、驻留为扫描描述均值。全局与状态的协同、冗余和总互信息为合格扫描等权估计。主要脑区对如下（群体空间图先在人内平均各合格条件，再跨人平均）。\n\n"+table(best[best.model==m])+"\n\n转移审计如下；没有单次扫描的单方向达到 40 对。\n\n"+table(transition)+"\n\n前后半段空间秩相关（每半段至少 40 对）。\n\n"+table(stab[stab.model==m]))
    fig,axes=plt.subplots(2,4,figsize=(11,6),layout="constrained")
    for ax,(m,s) in zip(axes.flat,((m,s) for m in MODELS for s in STATES)):
        v=np.load(OUT/"figures"/(m+"_"+s+".npz"))["group_means"][:,15]
        mat=np.full((78,78),np.nan);mat[I,J]=mat[J,I]=v
        im=ax.imshow(mat,vmin=.45,vmax=.85,cmap="viridis");ax.set_title(m+" "+s[-2:],fontsize=9)
    fig.colorbar(im,ax=axes,label="persistent synergy (nats)")
    fig.savefig(OUT/"figures/State_sts.png",dpi=150);plt.close(fig)
    body="""本实验检验两区 BOLD 从前一 TR 到当前 TR 的信息如何持续、传递或重组，以及这种结构是否随 DBS 条件和运动改善而变化。两套冻结 HMM 均完成计算。全脑平均信息指标未检出经 Holm 校正的 ON−OFF 或 OFF−HC 差异，运动改善也未见通过校正的关联。脑区对层面出现少数 OFF−HC 差异，跨模型的位置不同，且对小样本推断方法敏感。

## 输入、时间与方法

25 名 PD 配对 DBS ON/OFF，15 名 HC，共 65 次扫描。单帧为 11,900×78，三帧为 11,323×234，后者的状态属于中心 TR。两套模型的 ΦID 都在原始 AAL78 实值 BOLD 上测量滞后一个 TR（2.1 秒）的信息。单帧、三帧全局时间配对分别有 11,592、11,081 个。65/65 和 63/65 次扫描各自满足全局 40 对门槛。评分表中 21 人两次评估均符合严格同日标记；同日证据不保证同一访视时段。对应关系、模型 SHA 和所有 16 个原子的过去/现在含义见[输入审计](01_Input_Audit.md)、[时间对齐](02_Time_Alignment_Report.md)及[完整数学定义](03_PhiID_Methods.md)。

## 全局、状态维持与状态转移

"""+table(summ)+"""

pairs 统计全部扫描；scans 统计实际达到门槛的扫描。状态间合格扫描集合、配对数量及精度均不同。两套模型各有 780 个扫描×定向转移范围，均未达到单扫描门槛。完整逐向计数见[单帧](04_SingleFrame_Report.md)和[三帧](05_ThreeFrame_Report.md)。

![四种状态的持续协同](../outputs/figures/State_sts.png)

下列为各状态描述性持续协同最大脑区对。分半稳定性以同一扫描状态的前后半段在 3,003 对上的空间 Spearman 衡量。数值最大的几个原子也只有很弱的空间复现性，无法据此指定稳定脑区标志。

"""+table(best)+"\n\n"+table(stab.groupby("model").head(3))+"""

## 组间比较和临床关联

"""+grouptext+"""

## Gaussian 假设与替代检验

四维协方差的数值检查均通过，所有合格脑区对的最大信息重构误差为 4.45×10⁻¹⁶ nats 以内。各状态扫描的多元峰度标记比例中位数约 45%–60%，高斯假设缺乏普遍支持。该 p 值受序列自相关影响，峰度仅覆盖偏离正态的一类情形。模型给出的是高斯近似下的动态信息。

在预设的 39 对脑区上，各条件、两模型的全局 sts 均高于独立相位替代均值。完整 480 项中没有通过 Holm 校正的结果。双侧 1,000 次检验可达到的最小原始 p 为 2/1001；Holm80 的第一项阈值是 0.000625，本设计对该家族无法给出校正后的显著发现。此结果既不能证明 DBS 特异性，也不能证明观测与替代信号无区别。

"""+table(null[(null.scope=="global")&(null.atom=="sts")][["model","group","n","observed","null_mean","p","q"]])+"""

## 跨模型与后续工作

"""+modeltext+"""

共同时间范围的全局一致性不代表状态的一致性。三帧标签包含当前观测前后一帧的信息，因此状态内滞后依赖也受到窗口选择影响。固定标签、个体可用帧数不均、窄带 BOLD 和很少的临床配对均限制生物学解释。

相对相位扩展可先冻结同一批原始 TR 和头动边界，再把预设 ROI 对的相对相位按圆周变量处理。先用合成相位锁定、独立振荡及可控时滞验证估计器对相位环绕及相位替代的行为，再比较真实数据。跨模型关联和空间峰值应由独立数据复核。
"""
    sensitivity=OUT/"surrogate/independent_4000/Group_Null.csv"
    if sensitivity.exists():
        larger=pd.read_csv(sensitivity)
        original=null.sort_values(["model","group","scope","atom"])
        repeat=larger.sort_values(["model","group","scope","atom"])
        np.testing.assert_allclose(original.observed,repeat.observed,atol=1e-12,rtol=0)
        summary=larger.assign(pass_holm=larger.q<.05).groupby(["model","scope","atom"]).pass_holm.sum().reset_index()
        summary.to_csv(OUT/"statistics/Surrogate_resolution_summary.csv",index=False)
        global_sts=larger[(larger.scope=="global")&(larger.atom=="sts")]
        detail="为使双侧检验的数值分辨率低于 Holm80 首项阈值，在首轮完成后另用独立随机流重复 4,000 次。两轮使用相同的 480 个预定检验、脑区对、原始标签和校正家族；两轮均单独保留。补充轮最小 p=2/4001。"
        detail+=f"补充轮 {sum(larger.q<.05)}/480 项通过 Holm 校正，全局持续协同为 {sum(global_sts.q<.05)}/6 项。显著性针对保留单脑区功率谱的替代假设，不能直接归因于 DBS。逐项见 outputs/surrogate/independent_4000/Group_Null.csv。\n\n"+table(global_sts[["model","group","n","observed","null_mean","p","q"]])
        body=body.replace("## 跨模型与后续工作","### 独立补充轮的置换分辨率\n\n"+detail+"\n\n## 跨模型与后续工作")
        save("03_PhiID_Methods",methods+"\n\n"+detail)
    save("BOLD_HMM_PhiID_Main_Report",body)
    log(14,dict(reports=len(list(REP.glob("*.md"))),primary_scopes=len(diag),largest_reconstruction_error=float(diag.max_error.max()),edge_flags=len(edge),clinical_significant=int(sum(clinical.q<.05))))
if __name__=="__main__":main()
