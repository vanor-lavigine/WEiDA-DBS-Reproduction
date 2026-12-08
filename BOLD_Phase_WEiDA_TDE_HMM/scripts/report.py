from common import *
import numpy as np,pandas as pd
from itertools import combinations
from fit import SCENARIOS
from outcomes import selected,IDX,ROIS
REPORT=ROOT/'reports'


def md(rows,cols):
    def cell(v):
        if isinstance(v,(float,np.floating)): return f'{v:.4g}' if np.isfinite(v) else 'NA'
        return str(v)
    return '\n'.join(['| '+' | '.join(cols)+' |','|'+'|'.join(['---']*len(cols))+'|']+['| '+' | '.join(map(cell,row))+' |' for row in rows])


def save(name,msg): (REPORT/(name+'.md')).write_text(msg+'\n',encoding='utf8')


def run():
    base=OUT/'main'; summary=json.loads((ROOT/'data_manifest/Public_Audit.json').read_text())
    main,inp=selected('main'); hist=main['history'];seed=json.loads((base/'selected.json').read_text())['seed']
    g=pd.read_csv(base/'Group_Statistics.csv'); motor=pd.read_csv(base/'Motor_Spearman.csv')
    mot=motor[motor.decoder.eq('soft')].copy();total=mot[mot.endpoint.eq('total')].sort_values('p')
    sen=pd.read_csv(OUT/'Sensitivity.csv'); tm=pd.read_csv(PRIVATE/'Clinical_Timing.csv')
    eig=pd.read_csv(PRIVATE/'Eigenvector_Sign_Audit.csv');adj=eig[eig.adjacent]
    mat=pd.read_csv(ROOT/'data_manifest/Matrix_Audit.csv')
    w=np.load(base/'State_Spatial.npz'); phase=w['phase'];center=w['centers'];roi=w['roi']
    state=pd.read_csv(PRIVATE/'decoded/main/Scan_Dynamics.csv')
    edge=pd.read_csv(PRIVATE/'decoded/main/Scan_Transitions.csv')
    upper=np.triu_indices(78,1)
    labels=['状态','全组 FO','后验有效帧质量','先验权重','协方差条件数','中心绝对权重最大的 ROI','偏离四状态均值最大的相位边（Δcos）']
    rows=[]
    for k in range(4):
        v=center[k];idx=np.argsort(abs(v))[-3:][::-1]
        dv=phase[k]-phase.mean(0); peak=np.argsort(abs(dv[upper]))[-3:][::-1]
        texts=[f'{roi[upper[0][j]]} ↔ {roi[upper[1][j]]} ({dv[upper][j]:+.3f})' for j in peak]
        rows.append([k+1,main['fo'][k],main['count'][k],main['shrink'][k],main['condition'][k],', '.join(f'{roi[i]} ({v[i]:+.3f})' for i in idx),', '.join(texts)])
    desc=md(rows,labels);(base/'State_Description.md').write_text(desc,encoding='utf8')
    np.savez(base/'Selected_Model.npz',**{k:main[k] for k in ['mean','cov','centers','initial','transition','alpha','alpha_start','beta','nu','scale','fo','count','kish','shrink','condition','history']},standard_mean=inp['mean'],standard_sd=inp['sd'])
    st_summary=state.groupby(['condition','state'])[['FO','Dwell_s','Interval_s','switches_per_min']].agg(['count','mean','std'])
    st_summary.to_csv(base/'Dynamic_Summary.csv')
    match=pd.read_csv(base/'matches.csv')
    starts=pd.read_csv(base/'starts.csv')
    pilot=PRIVATE/'fits/pilot_identity'
    for file in ['matches.csv','starts.csv']:
        dest=OUT/'sensitivity/pilot_identity';dest.mkdir(parents=True,exist_ok=True)
        (dest/file).write_bytes((pilot/file).read_bytes())
    cols=['配置','有效中心','独立序列','合格/10','入选种子','与主解共同中心','硬路径 ARI','配对后验 r 范围']
    reliability=[]
    for tag in SCENARIOS:
        d=PRIVATE/'fits'/tag; data=np.load(d/'input.npz'); models=pd.read_csv(d/'starts.csv')
        sub=sen[sen.scenario.eq(tag)]
        winner=json.loads((d/'selected.json').read_text())['seed'] if (d/'selected.json').exists() else '无'
        vals=[int(sub.common.iloc[0]),sub.ARI.iloc[0],f'{sub.posterior_r.min():.3f} 至 {sub.posterior_r.max():.3f}'] if len(sub) else ['NA','NA','NA']
        reliability.append([tag,len(data['mapping']),len(data['lengths']),sum(models.eligible),winner,*vals])
    sens_table=md(reliability,cols)
    # Compare state-level FO changes over random starts after spatial assignment.
    match['fo_abs_delta']=abs(match.fo_a-match.fo_b)
    state_stability=match[['center_r','posterior_r','fo_abs_delta']].quantile([0,.25,.5,.75,1])
    state_stability.to_csv(base/'Initialization_Stability.csv',index_label='quantile')
    # Sensitivity of group and clinical inference, stored alongside full per-scenario tables.
    cross=[]
    for rec in reliability:
        tag=rec[0];folder=base if tag=='main' else OUT/'sensitivity'/tag
        if not (folder/'Group_Statistics.csv').exists():continue
        tab=pd.read_csv(folder/'Group_Statistics.csv'); mc=pd.read_csv(folder/'Motor_Spearman.csv').query("decoder=='soft' and endpoint=='total'")
        for (contrast,metric),t in tab.groupby(['contrast','metric']):
            cross.append([tag,contrast,metric,len(t),int(t.q.lt(.05).sum()),t.q.min()])
        cross.append([tag,'clinical','total',len(mc),int(mc.q_edges.lt(.05).sum()),mc.q_edges.min()])
    pd.DataFrame(cross,columns=['scenario','contrast','metric','tests','significant','min_q']).to_csv(OUT/'Sensitivity_Inference.csv',index=False)
    gaps=pd.read_csv(PRIVATE/'Eigengap.csv');counts=tm.pair_class.value_counts()
    maxerr=mat[['matrix_error','rank2_identity_error','sym_error','diag_error','tail_ratio']].max()
    validation=f"""# 输入与模型验证

逐文件 SHA-256 明细保存在本地 data_manifest/input_hashes.json。只读核对冻结输入，未再运行 Hilbert 变换。扫描原序按 G1 Scan_Index，病例逐一核对两个条件和临床端点。65×210={65*210} 个原始位置，物理存在 {summary['physical']}，原始缺失 {65*210-summary['physical']}，头动规则额外排除 {summary['fd_removed']}，有效 {summary['valid']}。三点中心 {len(inp['x'])}，共 {len(inp['lengths'])} 个独立段，段内相邻机会 {len(inp['x'])-len(inp['lengths'])}。

{md(mat.groupby('condition')[['physical','fd_removed','valid','near']].sum().reset_index().values,['条件','物理帧','FD 排除','有效帧','近简并帧'])}

逐帧与冻结 C 的最大绝对误差 {maxerr.matrix_error:.3g}，三角恒等式误差 {maxerr.rank2_identity_error:.3g}，对称误差 {maxerr.sym_error:.3g}，对角线最大误差 {maxerr.diag_error:.3g}，第三及以后特征值相对第一特征值最大绝对比 {maxerr.tail_ratio:.3g}。11900 帧均在 [-1,1]。每帧 78 个特征值见 private/Eigenvalues.csv，间隙见 private/Eigengap.csv；每扫描矩阵验证见 data_manifest/Matrix_Audit.csv。

两条特征向量相对原始 eigh 取向分别翻号 {eig.flip1.sum()}、{eig.flip2.sum()} 帧；相邻可比较 {len(adj)} 对，其中交换嫌疑 {adj.swap_candidate.sum()} 对。相邻两维子空间的最小主角余弦中位数 {adj.min_subspace_cosine.median():.3f}，最小 {adj.min_subspace_cosine.min():.3f}。近简并 {gaps.near.sum()} 帧（{100*gaps.near.mean():.2f}%），主分析均保留，排除后重新训练的结果见 no_near。交换嫌疑可能反映两个轴的相对旋转；不能据此断定发生数值错误。

五项单元测试覆盖秩二恒等式、双向量独立翻号、嵌入断点、无效转移和多序列 VB 库对照。运行时还逐扫描检查每个有效 ξ 的行列边缘、序列末端零计数、后验归一化、两种解码的转移机会一致及患者配对。有效 ξ 为相邻中心的联合后验。

## 初始化与敏感性

单位阵先验首轮 10/10 未达到最低 FO≥1% 门槛。修改收缩目标后主配置合格 {int(starts.eligible.sum())}/10，包括被排除模型的全部记录与参数均可审计。合格定义和模型调整见方法。主配置 45 对种子按中心匹配后的 180 个状态对中，中心相关中位数 {match.center_r.median():.3f}（范围 {match.center_r.min():.3f}–{match.center_r.max():.3f}），后验相关中位数 {match.posterior_r.median():.3f}（范围 {match.posterior_r.min():.3f}–{match.posterior_r.max():.3f}），FO 绝对差中位数 {match.fo_abs_delta.median():.3f}。不宜把四状态编号当作跨初始化稳定的生物学实体。

{sens_table}

ref2 更换参考 ROI；raw 保留 eigh 原始符号；five 为五点嵌入；no_near 为掩去近简并帧后重新分段。跨配置按共同中心上的后验相关进行 Hungarian 匹配，ARI 无须标签对齐。K 不等时只列可一一对应的部分；中心原单位相关和相位矩阵上三角相关见 [Sensitivity.csv](../results/Sensitivity.csv)。raw 的结果还可能随线性代数库的特征向量取向变化。所有配置十次初始化的完整匹配见各自 matches.csv。

扫描与评分两端均能确认同日 {counts.get('both_same_day',0)} 对，至少一端确认跨日 {counts.get('at_least_one_cross_day',0)} 对，其余无法完整确认 {counts.get('unconfirmed',0)} 对。同日不能替代同一次访视或精确同步；两端均确认同一次访视为 {int(((tm.ON_status=='Confirmed same visit')&(tm.OFF_status=='Confirmed same visit')).sum())} 对。"""
    save('WEiDA_TDE_HMM_Validation',validation)
    save('WEiDA_Validation_Report',validation.split('## 初始化')[0])
    cols=['指标','比较','标签','n A','n B','A 均值','A SD','B 均值','B SD','A−B','95%CI 下','95%CI 上','效应量','p','q']
    displayed=g[g.metric.ne('hard')]
    gr=md(displayed[['metric','contrast','label','n_a','n_b','mean_a','sd_a','mean_b','sd_b','mean_difference','ci95_low','ci95_high','standardized_effect','raw_p','q']].values,cols)
    clinical_table=md(total[['source','target','n','rho','p','q_bh16']].values,['起点','终点','完整配对数','ρ','双侧 p','BH16 q'])
    stats_text=f"""# 组间统计与运动评分

## 主要组间比较

ON−OFF 为患者内配对，OFF−HC 为独立组。FO 使用比例，dwell 使用秒，转移为行条件概率。FO 与 dwell 每个对比各 BH4，转移各 BH16。效应量配对为 d_z、独立为 Hedges g。置信区间对应原单位均值差。完整方法、正态性判断、零行及有效样本数见 [Group_Statistics.csv](../results/main/Group_Statistics.csv)。

{gr}

## 总运动评分与 16 条转移

影像 ON−OFF，评分 OFF−ON；每人每条边至多贡献一对变化。根据冻结档案使用 33 项总分。既有同日/跨日核查见验证报告。

{clinical_table}

四个次要分项共 {len(mot[mot.endpoint!='total'])} 个检验；各分项内部 BH16 后共 {int(mot[mot.endpoint!='total'].q_bh16.lt(.05).sum())} 项 q<0.05，二级统一 BH64 后共 {int(mot.q_secondary_bh64.lt(.05).sum())} 项通过。逐项系数、样本数和 p/q，以及硬转移敏感性见 [Motor_Spearman.csv](../results/main/Motor_Spearman.csv)。各配置通过数及最小 q 见 [Sensitivity_Inference.csv](../results/Sensitivity_Inference.csv)。"""
    save('WEiDA_TDE_HMM_Statistical_Report',stats_text)
    line=[]
    for (contrast,metric),part in displayed.groupby(['contrast','metric']):
        best=part.loc[part.raw_p.idxmin()]
        line.append([contrast,metric,len(part),int(part.q.lt(.05).sum()),best.label,best.raw_p,best.q])
    top=total.iloc[0]
    hard=edge[['soft','hard']].dropna(); diff=abs(hard.soft-hard.hard)
    main_text=f"""# STN-DBS 相对相位 WEiDA-TDE-HMM 主报告

**结论。** 25 名患者的两次 DBS 扫描与 15 名健康对照共同拟合了四状态模型。主模型中，OFF−HC、ON−OFF 的 FO、平均停留时间和软转移分别有 {int(displayed.q.lt(.05).sum())} 项通过预定家族校正。总运动改善与软转移变化的 16 项相关中有 {int(total.q_bh16.lt(.05).sum())} 项通过 BH16。随机起点改变后状态中心和后验时序的重复性不均，结果解释限于这套模型和队列。

## 模型与空间分布

冻结的 11,900 个 AAL78 相位帧保留了 {len(inp['x'])} 个三点中心。在 234 维标准化输入上以变分推断联合训练，使用完整状态特异性协方差和均值，未使用 PCA。每个连续段单独初始化前后向递推。十次主配置中选择种子 {seed}，{len(hist)} 次迭代，自由能 {(-hist[-1]):,.2f}，观测对数似然 {json.loads((base/'selected.json').read_text())['loglik']:,.2f}。单位阵先验首轮失败，改用收缩至共同协方差的经验先验；详见[验证报告](WEiDA_TDE_HMM_Validation.md)。

{desc}

每行列出后验加权 WEiDA 的代表节点及相对其他状态变化较大的耦合边，可定位到额叶、中央区或其他 AAL 解剖分区。表中 Δcos 相对四状态等权均值，仅作空间描述。节点的正负受两个特征向量定向影响，需结合原始相位余弦矩阵解读。没有将状态映射为标准功能网络或推断因果方向。

![四状态空间图](../figures/WEiDA_Spatial.png)

![状态相位余弦图](../figures/Phase_Matrices.png)

![四状态主要相位耦合边](../figures/Phase_Connectivity.png)

## 临床对比

{md(line,['对比','指标','检验数','q<0.05','最小 p 对应标签','p','q'])}

总分相关中原始 p 最小为 S{int(top.source)}→S{int(top.target)}，ρ={top.rho:.3f}，n={int(top.n)}，p={top.p:.4f}，BH16 q={top.q_bh16:.4f}。对角线包含在校正家族内。硬、软转移同时有定义的扫描×边共有 {len(diff)}/1040 格；其概率绝对差中位数 {diff.median():.4g}，95 分位 {diff.quantile(.95):.4g}。无出边的 Viterbi 行为缺失。逐患者配对线图保存在本地 private/Paired_Changes.png。

![三组完整转移概率](../figures/Transitions.png)

![患者内配对变化](../figures/ON_OFF_Paired_Change.png)

## 可靠性

{sens_table}

不同表征的 ELBO 因维度和中心帧不同，不能按数值跨配置排序。最低占据率和收敛门槛只说明模型有可用解，不能保证状态对初始化和定向稳定。每状态的停留、重访、切换以及匹配后空间/时序一致性见[验证报告](WEiDA_TDE_HMM_Validation.md)。不同 K 探索不替代 K4。

[方法与参数](WEiDA_TDE_HMM_Methods.md) · [所有主要检验和临床表](WEiDA_TDE_HMM_Statistical_Report.md) · [复现命令与产物索引](../README.md)"""
    if 'k5' in set(sen.scenario):
        five_k=pd.read_csv(OUT/'sensitivity/k5/Group_Statistics.csv')
        hits=five_k[(five_k.metric=='Dwell_s')&(five_k.contrast=='OFF-HC')&(five_k.q<.05)]
        for v in hits.itertuples():
            main_text+=f'\n\n探索性 K5：该模型 {v.label} 的 OFF−HC 停留时间差 {v.mean_difference:+.3f} 秒（95% CI {v.ci95_low:.3f} 至 {v.ci95_high:.3f}，p={v.raw_p:.5f}，BH5 q={v.q:.5f}）。这是另一个状态分辨率下的发现；跨配置选择本身没有进一步校正。'
    weak=int((edge.groupby(['scan_id','source']).soft_n.sum()<1).sum())
    main_text+=f'\n\n主模型 260 个扫描×来源状态行中，有 {weak} 行的软转移期望来源计数不足 1。极小的正分母能产生形式上有定义但信息很少的条件概率；保留所有行与原始计数，解释稀有状态的边应一并查看硬计数。'
    main_text+='\n\n**解剖解释。** 在本次选中的解中，S1 的加权中心突出双侧枕下回，部分额叶—辅助运动区边相对增强。S2 占据时间最多，中央前后回贡献较突出，双侧中央前回耦合相对增强。S3 同样含中央前回载荷，但右前扣带—左枕上回耦合相对减弱。S4 罕见，同一扣带—枕叶边相对增强。这里的增强或减弱以四状态等权均值为基准，不能解释为 DBS 效应；S4 的协方差尤其依赖先验收缩。'
    save('WEiDA_TDE_HMM_Main_Report',main_text)
if __name__=='__main__':run()
