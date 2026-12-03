"""Separate workbook exposure, temporal standardization, template estimation and FD effects."""
from itertools import combinations, product
import json
import os
from pathlib import Path
import sys

sys.dont_write_bytecode = True
ROOT = Path(__file__).resolve().parents[1]
MODULE = ROOT.parent
REPO = MODULE.parent
WORK = REPO.parent
OUT = ROOT / 'results'
PRIVATE = ROOT / 'private'
os.environ['MPLCONFIGDIR'] = str(PRIVATE / 'engine_runtime/mpl')
import a3_window_engine as engine
import numpy as np
import pandas as pd
from scipy.stats import false_discovery_control
from threadpoolctl import threadpool_limits

sys.path[:0]=[str(MODULE/'round4/transition/scripts'),str(MODULE/'round5/scripts')]
from transition_sources import measure_scan
from transition_stats import _raw_test, Resampling, standardized_effect
from transition_io import CFG as TRANSITIONS
import omnibus

OLD = 'frozen_original'
FIXED = 'excel_fixed_template'
MAIN = 'excel_refit'
S0 = 'excel_refit_new_s0_common'
INTERSECTION = 'excel_refit_old_s0_intersection'
BASE = [OLD,FIXED,MAIN,S0,INTERSECTION]
STATES = range(1,5)
CONTRASTS = ['OFF-HC','ON-OFF','ON-HC']
NEW_COLUMNS = {FIXED:'labels_fixed',MAIN:'labels',S0:'labels_common',INTERSECTION:'labels_legacy_common'}
TITLE = {OLD:'原冻结窗和原模板',FIXED:'Excel 全窗、原模板',MAIN:'Excel 全窗、重训模板',
         S0:'新窗重建 S0 共同窗',INTERSECTION:'Excel 与旧 S0 共同窗交集'}


def read_original(scan, frame, old_to_aligned):
    with np.load(engine.V4 / f'private/frames/A3/{scan.scan}.npz',allow_pickle=False) as archive:
        orig = archive['labels']
        gfp = archive['gfp']
        scores = archive['corr']
    allowed = orig>=0
    native = np.arange(210) >= scan.source_start_offset
    scale = np.mean(gfp[native]**2)
    qc = engine.model.temporal_labels(scores,gfp,allowed & frame['fd_keep'],0.04,normalization=scale)
    mask = native[:-2] & native[1:-1] & native[2:] & (gfp[1:-1]>gfp[:-2]) & (gfp[1:-1]>gfp[2:])
    peaks = np.zeros(210,bool)
    peaks[1:-1] = mask
    def canonical(x):
        return np.where(x>=0,old_to_aligned[x]+1,-1).astype(np.int8)
    return canonical(orig),canonical(qc),peaks,gfp


def scan_archive(scan, order):
    with np.load(PRIVATE/f'frames/{scan.scan}.npz',allow_pickle=False) as archive:
        old,old_qc,old_peaks,old_gfp = read_original(scan,archive,order[scan.fold])
        peaks = np.zeros(210,bool)
        peaks[archive['peaks_original_zero_based']] = True
        by = {OLD:old,OLD+'_fd':old_qc}
        for role,key in NEW_COLUMNS.items():
            by[role]=archive[key]
            by[role+'_fd']=archive[key+'_qc']
        new_gfp=archive['gfp']
    return by,old_peaks,peaks,old_gfp,new_gfp


def compare_labels(key_a,key_b,by,old_peaks,peaks,old_gfp,new_gfp):
    a,b=by[key_a],by[key_b]
    va,vb=a>0,b>0
    common=va&vb
    old_a,old_b=key_a.startswith(OLD),key_b.startswith(OLD)
    pa,pb=(old_peaks if old_a else peaks),(old_peaks if old_b else peaks)
    ga,gb=(old_gfp if old_a else new_gfp),(old_gfp if old_b else new_gfp)
    shared_peaks=pa&pb&common
    count=np.count_nonzero(common)
    n_peaks=int(shared_peaks.sum())
    ga,gb = ga[common],gb[common]
    same=int(np.count_nonzero((a==b)&common))
    peak_same=int(np.count_nonzero((a==b)&shared_peaks))
    return dict(comparator=key_a,comparison=key_b,frames_a=int(va.sum()),frames_b=int(vb.sum()),
                shared_valid_frames=int(count),matching_labels=same,agreement=same/count if count else np.nan,
                peaks_only_a=int((pa&~pb&common).sum()),peaks_only_b=int((pb&~pa&common).sum()),shared_peaks=n_peaks,
                shared_peak_matching_labels=peak_same,shared_peak_agreement=peak_same/n_peaks if n_peaks else np.nan,
                gfp_r_on_shared_valid_frames=float(np.corrcoef(ga,gb)[0,1]) if count>2 and np.ptp(ga)>0 and np.ptp(gb)>0 else np.nan)


def collect():
    public=engine.PUBLIC_V4/'results/Fold_Templates.csv'
    tables=pd.read_csv(public).sort_values(['fold','state'])
    original_to_aligned=np.argsort(tables.original_state.to_numpy().reshape(5,4)-1,axis=1)
    scans=pd.read_csv(PRIVATE/'scans.csv')
    original_features=pd.read_csv(engine.COHORT).set_index('scan')
    vectors,agreements=[],[]
    for scan in scans.itertuples():
        by,old_peaks,peaks,old_gfp,new_gfp=scan_archive(scan,original_to_aligned)
        keys=dict(participant_id=scan.subject,condition=scan.condition,scan=scan.scan)
        for variant,labels in by.items():
            zero=np.where(labels>0,labels-1,-1)
            tr=measure_scan(zero)
            item=dict(**keys,variant=variant,valid_frames=int(tr.frames.sum()))
            item.update({f'duration_{i}':tr.durations[i-1] for i in STATES})
            item.update({f'coverage_{i}':tr.coverages[i-1] for i in STATES})
            item.update({f'tp_{i}_{j}':tr.p_weida[i-1,j-1] for i,j in product(STATES,repeat=2)})
            if variant==OLD:
                row=original_features.loc[scan.scan]
                for col in [f'{metric}_{i}' for metric in ('duration','coverage') for i in STATES]:
                    np.testing.assert_allclose(item[col],row[col],rtol=0,atol=1e-12)
                np.testing.assert_equal(item['valid_frames'],row.valid_frames)
            vectors.append(item)
        for i,j in combinations(by.keys(),2):
            agreements.append(dict(**keys,**compare_labels(i,j,by,old_peaks,peaks,old_gfp,new_gfp)))
    return pd.DataFrame(vectors),pd.DataFrame(agreements)


def summarize_agreement(data):
    rows=[]
    for (a,b),subset in data.groupby(['comparator','comparison'],sort=False):
        groups=[(group,frame) for group,frame in subset.groupby('condition')]+[('ALL',subset)]
        for condition,frame in groups:
            # ALL: average paired scan fractions within person, then across the 40 people.
            people=frame.groupby('participant_id')
            shared=frame.shared_valid_frames.sum()
            shared_peaks=frame.shared_peaks.sum()
            rows.append(dict(comparator=a,comparison=b,condition=condition,n_scans=len(frame),n_subjects=people.ngroups,
                             shared_valid_frames=shared,frame_weighted_agreement=frame.matching_labels.sum()/shared,
                             subject_equal_agreement=people.agreement.mean().mean(),
                             scan_agreement_min=frame.agreement.min(),scan_agreement_median=frame.agreement.median(),
                             scan_agreement_max=frame.agreement.max(),shared_peaks=shared_peaks,
                             shared_peak_frame_weighted_agreement=frame.shared_peak_matching_labels.sum()/shared_peaks,
                             subject_equal_peak_agreement=people.shared_peak_agreement.mean().mean(),
                             only_a_peaks=frame.peaks_only_a.sum(),only_b_peaks=frame.peaks_only_b.sum(),
                             subject_equal_gfp_r=people.gfp_r_on_shared_valid_frames.mean().mean()))
    return pd.DataFrame(rows)


def samples(pivot, contrast):
    a,b=contrast.split('-')
    if contrast=='ON-OFF':
        sample=pivot[[a,b]].dropna()
        return sample[a].to_numpy(float),sample[b].to_numpy(float)
    return pivot[a].dropna().to_numpy(float),pivot[b].dropna().to_numpy(float)


def compare(x,y,paired,resampling):
    minimum=min(len(x),len(y))
    if minimum<3:
        return dict(n_a=len(x),n_b=len(y),test='unestimable',raw_p=np.nan,reason='insufficient observations')
    diagnostic,test=_raw_test(x,y,paired,TRANSITIONS['normality_alpha'])
    ix,iy=resampling.resample(len(x),len(y),paired)
    low,high=np.quantile(x[ix].mean(axis=1)-y[iy].mean(axis=1),[.025,.975])
    return dict(n_a=len(x),n_b=len(y),mean_a=x.mean(),mean_b=y.mean(),difference=x.mean()-y.mean(),
                ci95_low=low,ci95_high=high,hedges_g=standardized_effect(x,y,paired),
                reason='' if np.isfinite(test['raw_p']) else 'undefined statistic',**test)


def group_tests(data):
    resampling=Resampling(seed=TRANSITIONS['seed'],permutations=0,bootstrap=TRANSITIONS['bootstrap_draws'])
    rows=[]
    for key,frame in data.groupby('variant',sort=False):
        cols=[f'{family}_{i}' for family in ('duration','coverage') for i in STATES]
        cols.extend(f'tp_{i}_{j}' for i,j in product(STATES,repeat=2) if i!=j)
        for col in cols:
            family,endpoint=col.split('_',1)
            pivot=frame.pivot(index='participant_id',columns='condition',values=col).sort_index()
            for contrast in CONTRASTS:
                x,y=samples(pivot,contrast)
                row=compare(x,y,contrast=='ON-OFF',resampling)
                rows.append(dict(variant=key,family=family,endpoint=endpoint,contrast=contrast,
                                 unit='s' if family=='duration' else 'proportion',**row))
    out=pd.DataFrame(rows)
    def bh(series):
        corrected=false_discovery_control(series.fillna(1).to_numpy())
        return np.where(series.notna(),corrected,np.nan)
    for by,label in [(['variant','family','contrast'],'within_contrast'),(['variant','family'],'three_contrasts')]:
        g=out.groupby(by,sort=False).raw_p
        out['q_'+label]=g.transform(bh)
        out['m_'+label]=g.transform('size')
    return out


def paired_omnibus(data):
    cols=[f'tp_{i}_{j}' for i,j in product(STATES,repeat=2) if i!=j]
    rows=[]
    for key,frame in data.groupby('variant',sort=False):
        views=frame.pivot(index='participant_id',columns='condition',values=cols).sort_index()
        diff=views.xs('ON',axis=1,level='condition')[cols]-views.xs('OFF',axis=1,level='condition')[cols]
        diff=diff.dropna()
        if len(diff)!=25:
            rows.append(dict(variant=key,n_pairs=len(diff),raw_p=np.nan,reason='incomplete prespecified 25-pair 12-edge vectors'))
            continue
        observed,null,boots=omnibus.design(diff.to_numpy(),105)
        row=omnibus.omnibus_result(observed,null,boots,omnibus.CFG['ridge'],len(diff))
        rows.append(dict(variant=key,reason='',**row))
    return pd.DataFrame(rows)


def verify(stat,om):
    official=pd.read_csv(MODULE/'round5/results/Omnibus_Transition_Results.csv').iloc[0]
    replay=om.set_index('variant').loc[OLD]
    for col in ('wald_statistic','raw_p','extreme_permutations','vector_norm','permutations'):
        np.testing.assert_allclose(replay[col],official[col],rtol=0,atol=1e-10)
    archived=pd.read_csv(MODULE/'round4/transition/results/Transition_Statistical_Corrections.csv')
    archived=archived.loc[archived.method.eq('WEiDA')].copy()
    archived['endpoint']=archived.from_state.str[1:]+'_'+archived.to_state.str[1:]
    key=['contrast','endpoint']
    ref=archived.set_index(key).sort_index()
    here=stat.loc[stat.variant.eq(OLD)&stat.family.eq('tp')].set_index(key).sort_index()
    assert list(here.index)==list(ref.index)
    np.testing.assert_allclose(here.raw_p,ref.raw_p,rtol=0,atol=1e-12)
    np.testing.assert_allclose(here.q_three_contrasts,ref.fdr_q,rtol=0,atol=1e-12)
    on_off=pd.read_csv(MODULE/'results/Duration_Paired_Results.csv')
    on_off['state']=on_off.endpoint.str[1:].astype(int)
    off_hc_root=WORK/'WEiDA-Behavior-OFFHC/BOLD_Microstate_Behavior_OFF_HC/results'
    for key,contrast,df in [(OLD,'ON-OFF',on_off),(OLD,'OFF-HC',pd.read_csv(off_hc_root/'OFF_HC_Duration_Comparisons.csv')),
                           (OLD+'_fd','OFF-HC',pd.read_csv(off_hc_root/'OFF_HC_Duration_Quality.csv'))]:
        if 'state' not in df:
            df=df.assign(state=df.duration.str[-1].astype(int))
        t=stat.loc[stat.variant.eq(key)&stat.family.eq('duration')&stat.contrast.eq(contrast)].sort_values('endpoint')
        np.testing.assert_allclose(t.raw_p,df.sort_values('state').raw_p,rtol=0,atol=1e-12)
        np.testing.assert_allclose(t.q_within_contrast,df.sort_values('state').fdr_q,rtol=0,atol=1e-12)
    return dict(archived_frozen_omnibus_reproduced=True,all_36_raw_and_fdr_transition_p_reproduced=True,
                original_four_on_off_four_off_hc_q_and_fd_off_hc_q_reproduced=True,bootstrap_draws=TRANSITIONS['bootstrap_draws'],
                significance_families='within each variant, four state durations or coverages per contrast; all 36 directed edges across three contrasts and supplementary 12 per contrast',
                one_row_per_participant_and_condition=True,fits='no new model estimation or state rearrangement in this comparison')


def render(stat,om,agree):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    plt.rcParams.update({'font.family':['Microsoft YaHei','Microsoft JhengHei','DejaVu Sans'], 'axes.unicode_minus':False})
    selected=stat.set_index(['variant','contrast','family','endpoint'])
    base=list(reversed(BASE))
    fig,axs=plt.subplots(1,2,figsize=(11.0,4.9),layout='constrained',sharey=True)
    for ax,(family,endpoint,factor,label) in zip(axs,[('duration','4',1,'M4 平均持续时间（秒）'),('tp','4_1',100,'M4 → M1 转移概率（百分点）')]):
        ax.axvline(0,color='#63717b',linewidth=.9,linestyle='--')
        for fd,delta,color,marker,tag in [('',.10,'#18566a','o','该窗口'),('_fd',-.10,'#b96833','s','同窗加 FD 删帧')]:
            values=[selected.loc[(k+fd,'ON-OFF',family,endpoint)] for k in base]
            est=np.array([v.difference for v in values])*factor
            lo=np.array([v.ci95_low for v in values])*factor
            hi=np.array([v.ci95_high for v in values])*factor
            ax.errorbar(est,np.arange(len(base))+delta,xerr=[est-lo,hi-est],label=tag,fmt=marker,color=color,capsize=3,ms=5)
        ax.set_yticks(range(len(base)),[TITLE[k] for k in base]);ax.set_xlabel('ON 减 OFF');ax.set_title(label)
        ax.spines[['top','right']].set_visible(False)
    handles, labels = axs[1].get_legend_handles_labels()
    fig.legend(handles, labels, loc='outside lower center', ncol=2, frameon=False)
    fig.savefig(OUT/'Boundaries_ON_OFF_Effects.png', dpi=180)
    plt.close(fig)
    om=om.set_index('variant')
    def cell(k,c,f,s):
        row=selected.loc[(k,c,f,s)]
        factor=1 if f=='duration' else 100
        q=row.q_three_contrasts if f=='tp' else row.q_within_contrast
        return f'{row.difference*factor:+.2f} ({q:.4g})'
    lines=['# 标注窗口、模板和边界规则对结论的影响','',
           '同一批 25 名患者和 15 名健康对照都使用师姐 105 的同一份 ROI 时序。旧冻结窗保留原先全时序的标准化和原 G1 模板。其余四种方案均先按 Excel 在原始采集时钟取窗，在新窗重算每个 ROI 的均值、标准差及 GFP。固定旧模板这一列同时包含截窗和时间标准化的影响。它与其余条件相同的全窗重训方案之差反映模板重新估计的影响。','',
           '以 Excel 主窗口的重新训练模板和评分函数为共同基础，进一步比较两个边缘选择。新 S0 共同窗按新训 G0 和 G1 的峰间插值分别剔除首尾不完整驻留段后取交集。旧 S0 交集沿用历史首尾边界再与 Excel 相交。在每个新掩膜内分别重新进行 S1 动态规划。所有 FD 分支保留原窗口的归一尺度，并分开解码物理时钟上的各段。','',
           '持续时间的数字是组均值差（秒），覆盖率和转移概率是百分点。括号为该窗口的 BH q。持续时间和覆盖率使用同一对比四态族，逐路径使用三对比共 36 项族。整体一列为 12 条非对角配对路径的联合 Wald 原始置换 P，固定收缩 0.10，10,000 次随机化。','',
           '| 窗口 | OFF−HC M4 持续 | ON−OFF M2 持续 | ON−OFF M4 持续 | ON−OFF M4 覆盖 | ON−OFF M4→M1 | ON−OFF M3→M4 | 整体 P |',
           '| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |']
    for k in BASE:
        for suffix in ('','_fd'):
            which=k+suffix
            fields=[cell(which,'OFF-HC','duration','4'),cell(which,'ON-OFF','duration','2'),cell(which,'ON-OFF','duration','4'),
                    cell(which,'ON-OFF','coverage','4'),cell(which,'ON-OFF','tp','4_1'),cell(which,'ON-OFF','tp','3_4'),f'{om.at[which,"raw_p"]:.5f}']
            lines.append('| '+' | '.join([TITLE[k]+('，FD' if suffix else ''),*fields])+' |')
    all_people=agree.loc[agree.condition.eq('ALL')].set_index(['comparator','comparison'])
    def percentages(a,b):
        row=all_people.loc[(a,b)]
        return f'{row.frame_weighted_agreement:.2%}（{int(row.shared_valid_frames):,} 帧），两种方案均为 GFP 峰的帧上为 {row.shared_peak_frame_weighted_agreement:.2%}（{int(row.shared_peaks):,} 峰）'
    def statrow(k,contrast,family,endpoint):
        return selected.loc[(k,contrast,family,endpoint)]
    all_off_m4=stat.loc[stat.contrast.eq('OFF-HC')&stat.family.eq('duration')&stat.endpoint.eq('4')]
    main_m4=statrow(MAIN,'ON-OFF','duration','4')
    fixed_m4=statrow(FIXED,'ON-OFF','duration','4')
    qc_m4=statrow(MAIN+'_fd','ON-OFF','duration','4')
    main_edge=statrow(MAIN,'ON-OFF','tp','4_1')
    common_edge=statrow(S0,'ON-OFF','tp','4_1')
    lines+=['','![窗口敏感性下的 ON–OFF 均值差及 95% 区间](../results/Boundaries_ON_OFF_Effects.png)','',
            '### 对主要结论的影响','',
            f'- OFF 患者的 M4 持续时间在十个方案中都比 HC 长，均值差在 {all_off_m4.difference.min():.2f} 至 {all_off_m4.difference.max():.2f} 秒，四态 BH q 最大为 {all_off_m4.q_within_contrast.max():.4g}。',
            f'- ON 减 OFF 的 M4 持续时间在同一个 Excel 窗内用原模板为 {fixed_m4.difference:.2f} 秒（q={fixed_m4.q_within_contrast:.4g}），重训后为 {main_m4.difference:.2f} 秒（q={main_m4.q_within_contrast:.4g}）。重训加 FD 后为 {qc_m4.difference:.2f} 秒（q={qc_m4.q_within_contrast:.4g}）。',
            f'- 全窗重训的整体转换 P={om.at[MAIN,"raw_p"]:.5f}，FD 窗 P={om.at[MAIN+"_fd","raw_p"]:.5f}。M4→M1 的 36 项 BH q 在主窗为 {main_edge.q_three_contrasts:.4g}，在新 S0 共同窗为 {common_edge.q_three_contrasts:.4g}。单路径的校正结论对选取的边界敏感。','',
            f'旧冻结方案与 Excel 全窗固定旧模板在共同有效帧上标签一致 {percentages(OLD,FIXED)}。Excel 全窗固定旧模板与重新拟合模板的一致率为 {percentages(FIXED,MAIN)}。',
            '', '全部四态、两种多重比较口径、三组人数、效应量、区间和质量窗口结果保存在 [四态检验表](../results/Boundaries_State_Effects.csv) 和 [逐路径检验表](../results/Boundaries_Transition_Effects.csv)。[整体配对检验](../results/Boundaries_Transition_Omnibus.csv) 保存极端置换计数。[GFP 与标签汇总](../results/Boundaries_GFP_and_Label_Agreement.csv) 给出逐扫描范围、组内人数等权比例、帧数加权比例。逐个受试者的明细留在私有目录。各窗口使用同一批数据，不构成独立验证。']
    (ROOT/'reports/Boundary_Sensitivity.md').write_text('\n'.join(lines)+'\n',encoding='utf-8')


def main():
    with threadpool_limits(limits=1):
        data,individual=collect()
        stat=group_tests(data)
        om=paired_omnibus(data)
        checks=verify(stat,om)
        agreement=summarize_agreement(individual)
        for frame,file in [(stat.loc[stat.family.isin(['duration','coverage'])],'Boundaries_State_Effects.csv'),
                           (stat.loc[stat.family.eq('tp')],'Boundaries_Transition_Effects.csv'),
                           (om,'Boundaries_Transition_Omnibus.csv'),(agreement,'Boundaries_GFP_and_Label_Agreement.csv')]:
            frame.to_csv(OUT/file,index=False)
        detail=PRIVATE/'engine_runtime'
        data.to_csv(detail/'Boundaries_Per_Scan_Endpoints.csv',index=False)
        individual.to_csv(detail/'Boundaries_Per_Scan_Agreement.csv',index=False)
        checks.update(variants=data.variant.nunique(),participant_scan_variants=len(data),variant_pairs=individual.groupby(['comparator','comparison']).ngroups)
        (OUT/'Boundaries_Verification.json').write_text(json.dumps(checks,indent=2)+'\n',encoding='utf-8')
        render(stat,om,agreement)
    print('Verified and regenerated',len(om),'complete sensitivity branches.',flush=True)


if __name__=='__main__':
    main()
