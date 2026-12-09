"""Apply the WEiDA group and Table S4 clinical testing families to frozen HMM outputs."""
import numpy as np
import pandas as pd
from scipy.stats import false_discovery_control
from run import ROOT, PRIVATE, BEH, CONFIG
from analysis import group_test, adjust
from outcomes import PROTOCOL, ENDS, spearman_point


def run():
    out=ROOT/'results/weida_statistics'
    out.mkdir(parents=True,exist_ok=True)
    state=pd.read_csv(PRIVATE/'scan_states.csv',dtype={'subject':str})
    edges=pd.read_csv(PRIVATE/'scan_transitions.csv',dtype={'subject':str})
    scores=pd.read_csv(BEH/'round6_senior105_window/private/behavior/clinical_pairs.csv',dtype={'patient_id':str}).set_index('patient_id',verify_integrity=True)
    for side in ('ON','OFF'):
        scans=state.loc[state.condition.eq(side),['subject','scan_id']].drop_duplicates().set_index('subject',verify_integrity=True)
        assert set(scans.index)==set(scores.index) and len(scans)==25
        np.testing.assert_array_equal(scans.loc[scores.index].scan_id.str.lower(),scores[side.lower()+'_scan_id'].str.lower())
    for end in ENDS:
        np.testing.assert_allclose(scores[end+'_improvement'],scores[end+'_off']-scores[end+'_on'])
    rng=np.random.default_rng(CONFIG['stats_seed'])
    group=[];clinical=[];edge_tests=[]
    def correlations(part,col,label,mode):
        wide=part[part.condition!='HC'].pivot(index='subject',columns='condition',values=col).loc[scores.index]
        x=(wide.ON-wide.OFF).to_numpy()
        for end in ENDS:
            rho,p,n=spearman_point(x,scores[end+'_improvement'].to_numpy())
            clinical.append(dict(metric=col,label=label,mode=mode,endpoint=end,n=n,rho=rho,p=p))
    for metric in ('FO','Dwell_s'):
        for k,part in state.groupby('state'):
            for contrast in ('ON-OFF','OFF-HC','ON-HC'):
                group.append(dict(metric=metric,state=k,**group_test(part,metric,contrast,scores.index,rng,PROTOCOL)))
            correlations(part,metric,f'S{k}','posterior' if metric=='FO' else 'Viterbi')
    g=pd.DataFrame(group)
    g['q_bh4']=g.groupby(['metric','contrast']).raw_p.transform(adjust)
    g.to_csv(out/'Group_State_BH4.csv',index=False)
    for (i,j),part in edges[edges.source!=edges.target].groupby(['source','target']):
        for mode in ('soft','hard'):
            correlations(part,mode,f'S{i}→S{j}',mode)
            for contrast in g.contrast.unique():
                passed=g[(g.metric=='FO')&(g.contrast==contrast)&(g.q_bh4<.05)].state
                if i in set(passed) or j in set(passed):
                    edge_tests.append(dict(mode=mode,source=i,target=j,**group_test(part,mode,contrast,scores.index,rng,PROTOCOL)))
    pd.DataFrame(edge_tests,columns=['mode','source','target','contrast','test','n_a','n_b','mean_difference','standardized_effect','ci95_low','ci95_high','raw_p']).to_csv(out/'FO_Screened_Transitions.csv',index=False)
    c=pd.DataFrame(clinical)
    c['q_bh5']=c.groupby(['metric','label']).p.transform(adjust)
    for _,part in c.groupby(['metric','label']):
        assert len(part)==5
        ok=part.p.notna()
        np.testing.assert_allclose(part.q_bh5[ok],false_discovery_control(part.p.fillna(1))[ok],atol=1e-12)
    assert len(g)==24 and len(c)==160
    old=pd.read_csv(ROOT/'results/Motor_Spearman.csv')
    old=old[old.source!=old.target].copy()
    old['label']='S'+old.source.astype(str)+'→S'+old.target.astype(str)
    m=c[c.metric.isin(['soft','hard'])].merge(old,on=['label','endpoint'],suffixes=('','_old'))
    m=m[m.metric==m.decoder]
    assert len(m)==120
    for col in ('rho','p','n'):np.testing.assert_allclose(m[col],m[col+'_old'],atol=1e-12,equal_nan=True)
    c.to_csv(out/'Clinical_BH5.csv',index=False)
    import importlib.util
    spec=importlib.util.spec_from_file_location('three_frame_report',ROOT/'report.py')
    report=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(report)
    md=report.md
    minima=g.groupby(['contrast','metric']).q_bh4.min().unstack().reset_index()
    hits=c[c.q_bh5.lt(.05)]
    text=f"""# 三帧 BOLD-HMM 按 WEiDA 统计方法复算

沿用同一 K4 拟合、原时钟、FO、驻留和转移估计。主对比为 ON−OFF 和 OFF−HC，补列 ON−HC。按 Ye 等正文采用正态性分流；具体实施沿用项目既有 WEiDA 复现函数（Shapiro–Wilk 阈值 0.05，独立样本 Student t 或 Mann–Whitney，配对 t 或 Wilcoxon）。作者公开的 t 检验代码为示例，正式分析中具体正态判定细节未公开。

## 状态指标与组间转移

每个对比内 FO、驻留各做 BH4。下表为各家族的最小 q。

{md(minima)}

通过 BH4 的状态指标：

{md(g.loc[g.q_bh4.lt(.05),['contrast','metric','state','test','mean_a','mean_b','mean_difference','raw_p','q_bh4']])}

筛选后名义 p<0.05 的转移（均值差为概率单位）：

{md(pd.DataFrame(edge_tests,columns=['mode','source','target','contrast','mean_difference','raw_p']).query('raw_p<0.05'))}

只在同一对比中选择起点或终点涉及 FO q<0.05 状态的非自路径，报告双侧名义 p。实际入选 {len(edge_tests)//2} 个对比×路径，分别保留软、硬转移。全部结果见[状态检验](../results/weida_statistics/Group_State_BH4.csv)和[筛选后转移](../results/weida_statistics/FO_Screened_Transitions.csv)。

## 患者级临床相关

仿照补表 S4，对 4 个 FO、4 个驻留时间、12 条非自转移分别固定一个影像指标，以 ON−OFF 变化对五个 OFF−ON 评分改善做双侧 Spearman，按这五个终点做 BH5。组间 FO 筛选用于组间转移比较，临床表保留全部非自路径。HMM 主转移为 ξ 软转移，Viterbi 硬转移作敏感性。作者公开代码在 tTIS 示例中展示逐路径 BH5；这里对 DBS 的 HMM 指标应用相同校正方向。量表采用本队列冻结的 33 项总分及步态平衡、强直、震颤、运动迟缓，结果仅反映该队列。BH5 控制单个影像指标内的五个终点，未控制跨路径、跨状态或两种解码的整体错误率。

通过逐指标 BH5 的项目如下。若表内无数据行，表示无项目通过。

{md(hits[['metric','label','mode','endpoint','n','rho','p','q_bh5']])}

[逐项完整临床结果](../results/weida_statistics/Clinical_BH5.csv) · [原三帧主分析](BOLD_ThreeFrame_HMM_Main_Report.md) · [WEiDA 原文及补充材料](https://doi.org/10.1038/s41531-026-01354-3) · [作者临床示例](https://github.com/chenfei-ye/WEIDA-DBS/blob/main/dynamic_features.py)

验证了 25 对扫描与评分身份、每个家族的五个校正值，以及 120 个软硬非自路径相关的 n、ρ、原始 p 与原统计输出一致。复现命令为 `python -B weida_statistics.py`。
"""
    (ROOT/'reports/BOLD_ThreeFrame_HMM_WEiDA_Statistics.md').write_text(text,encoding='utf8')
    print(minima.to_string(index=False));print(hits.to_string(index=False));print('screened',len(edge_tests)//2)

if __name__=='__main__':run()
