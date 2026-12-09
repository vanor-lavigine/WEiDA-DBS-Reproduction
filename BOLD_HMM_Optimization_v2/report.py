from common import *
import shutil
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
def read(name):return pd.read_csv(OUT/(name+".csv"))
def table(df):return df.to_markdown(index=False,floatfmt=".4g")
def freeze(m,k,seed,allowed):
    f=np.load(fitfile(m,k,seed));a=load(m);x,c,lens=a["standardized"],a["clock"],a["lengths"]
    path0=MODELS[m]/"private"/f"fit_{seed}.npz"
    if k==4 and path0.exists():
        old=np.load(path0);g,v=old["gamma"],old["path"]
    else:
        model,h,conv=vb.train(x,lens,k,seed,150,.0001)
        assert conv
        _,g,_,_,v,_=vb.infer(model,x,lens,True)
        np.testing.assert_allclose(model._covars_,f["cov"],atol=1e-8,rtol=1e-6)
    np.testing.assert_array_equal(v,f["path"]);np.testing.assert_allclose(g.sum(1),1,atol=1e-10)
    folder=PR/(m+"_candidate_labels");folder.mkdir(exist_ok=True)
    for r in IDX.itertuples():
        keep=c[:,0]==r.Index;ts=c[keep,1];vtr=np.zeros(210,np.int16);gamma=np.full((210,k),np.nan)
        vtr[ts]=v[keep]+1;gamma[ts]=g[keep]
        save(folder/(r.scan_id+".npz"),tr=np.arange(1,211),valid=vtr>0,viterbi=vtr,gamma=gamma)
    save(OUT/(m+"_Candidate.npz"),**{key:f[key] for key in ["mean","cov","start","trans","rawmean"]},input_mean=a["mean"],input_sd=a["sd"],roi=ROI,k=k,seed=seed,phiid_gate=allowed)
def main():
    seeds=read("Seeds");pairs=read("Seed_pairs");w=read("Winners");cv=read("Holdout_likelihood")
    cli=read("Clinical");pred=read("Generalization");ss=read("State_summary");bc=read("Distribution_overlap");count=read("PhiID_count_audit")
    roi=read("ROI_profiles");net=read("Network_profiles")
    stats=seeds.groupby(["model","k"]).agg(starts=("seed","count"),eligible=("eligible","sum"),median_iter=("iterations","median"),min_elbo=("elbo","min"),median_elbo=("elbo","median"),max_elbo=("elbo","max")).reset_index()
    distribution=pairs.groupby(["model","k"])[["ARI","NMI","fo_corr","scan_fo_corr","mean_corr","cov_corr","cov_deviation_corr","viterbi"]].quantile([0,.25,.5,.75,1]).reset_index().rename(columns={"level_2":"quantile"})
    distribution.to_csv(OUT/"Stability_distribution.csv",index=False)
    summary=w.merge(stats.rename(columns={"eligible":"eligible_count"}),on=["model","k"]).merge(distribution[distribution["quantile"]==.5],on=["model","k"]).merge(cv.groupby(["model","k"]).ll_per_frame.agg(["mean","sem"]).reset_index(),on=["model","k"])
    # Merge only on model/k (the per-seed eligibility flag is distinct from counts).
    summary.to_csv(OUT/"Comparison.csv",index=False)
    records=[];texts=[]
    from sklearn.metrics import adjusted_rand_score
    for m in MODELS:
        d=summary[summary.model==m].copy()
        eligible=d[(d.eligible_count>=16)&(d.max_cond<1e6)]
        if eligible.empty:raise ValueError("No eligible configuration")
        ref=eligible.loc[eligible["mean"].idxmax()]
        short=eligible[eligible["mean"]>=ref["mean"]-ref["sem"]]
        chosen=short[short.ARI>=short.ARI.max()-.02].sort_values("k").iloc[0]
        k=int(chosen.k);seed=int(chosen.seed)
        stable=int(d.loc[d.ARI.idxmax(),"k"]);a=count[(count.model==m)&(count.k==k)]
        allowed=bool(chosen.ARI>=.60 and a.paired_patients.min()>=10)
        freeze(m,k,seed,allowed)
        chosen4=d[d.k==4].iloc[0]
        frozen=np.load(MODELS[m]/"results/State_Model.npz")
        path0=np.load(MODELS[m]/"private"/f"fit_{int(frozen['selected_seed'])}.npz")["path"]
        ar=adjusted_rand_score(path0,np.load(fitfile(m,4,int(chosen4.seed)))["path"])
        records.append(dict(model=m,recommended_k=k,most_stable_k=stable,seed=seed,phiid_gate=allowed,ARI=chosen.ARI,min_phiID_pairs=int(a.paired_patients.min()),K4_frozen_ARI=ar))
        intro=f"**推荐候选 K={k}，种子 {seed}。** 在每种 K 的 190 对随机初始化中，中位 ARI 最高的是 K={stable}。推荐配置的中位 ARI 为 {chosen.ARI:.3f}，中位逐帧一致率 {chosen.viterbi:.1%}。与 v1.0 对照，20 个初始化中选出的 K=4 与正式 K=4 的 Viterbi ARI 为 {ar:.3f}。"
        gate="达到预设的进一步探索门槛；是否支持临床效应仍需独立验证。" if allowed else "建议暂缓将其作为确认性 HMM-conditioned ΦID 的冻结标签。"
        groups=cli[(cli.model==m)&(cli.k==k)]
        ep=[]
        for con,group in groups.groupby("contrast"):
            for fam,block in group.groupby(group.feature.str.split("_").str[0]):
                top=block.dropna(subset=["p"]).nsmallest(1,"p")
                ep.append(top)
        focal=pd.concat(ep)[["contrast","feature","n1","n2","delta","effect","lo","hi","p","holm","holm_all_k"]]
        rates=cli[cli.model==m].assign(significant=lambda g:g.holm<.05,across_k=lambda g:g.holm_all_k<.05).groupby(["k","contrast"])[["significant","across_k"]].sum().reset_index()
        patterns=[]
        for i in range(1,k+1):
            v=roi[(roi.model==m)&(roi.k==k)&(roi.state==i)&(roi.lag==0)]
            z=net[(net.model==m)&(net.k==k)&(net.state==i)&(net.lag==0)&(~net.network.isin(["Subcortical","Unmapped Cortex"]))]
            patterns.append(dict(state=i,highest_ROIs=", ".join(v.nlargest(3,"BOLD").roi),lowest_ROIs=", ".join(v.nsmallest(3,"BOLD").roi),network_high=z.loc[z.BOLD.idxmax(),"network"],high=z.BOLD.max(),network_low=z.loc[z.BOLD.idxmin(),"network"],low=z.BOLD.min()))
        states=ss[(ss.model==m)&(ss.k==k)].merge(a)
        overlaps=bc[bc.model==m].groupby("k").agg(median_distance=("distance","median"),max_overlap=("overlap","max")).reset_index()
        cm=pred[pred.model==m]
        text="# "+m+" Gaussian HMM 优化 v2.0\n\n"+intro+f" 其 ΦID 可用性最差的状态有 {a.paired_patients.min()} 名患者在 ON/OFF 均达到至少 40 个状态维持对。"+gate+"\n\n## 模型拟合与留出预测\n\n每行是该 K 的代表种子。mean 和 sem 为 5 个留出折每帧对数似然及标准误；AIC、BIC 是正则化后点估计的近似。\n\n"+table(d[["k","seed","eligible_count","loglik","parameters","aic","bic","mean","sem","min_fo","max_cond"]])+"\n\n## 跨种子稳定性\n\n全部 20 个种子、190 对比较。ARI、NMI 对编号置换不敏感；其余指标采用 Hungarian 对齐。FO_corr 为状态占比向量相关，scan_fo_corr 为各状态逐扫描 FO 相关的均值。\n\n"+table(d[["k","ARI","NMI","fo_corr","scan_fo_corr","mean_corr","cov_corr","viterbi"]])+"\n\n分位数见 [Stability_distribution.csv](../results/Stability_distribution.csv)，全部收敛、条件数及 ELBO 见 [Seeds.csv](../results/Seeds.csv)。\n\n## 状态空间特征与参数可靠性\n\n"+table(states[["state","FO","MDT_s","condition","min_eigen","weighted_frames","frames_per_dim","eligible_scans","paired_patients"]])+"\n\n"+table(overlaps)+"\n\nBhattacharyya 系数越接近 1，点估计的发射分布重叠越大。加权帧数/维度未扣除窄带自相关，三帧还包含窗口重叠；正定性与收缩会改善条件数，不能保证完整协方差逐元素精确。\n\n"+table(pd.DataFrame(patterns))+"\n\n空间排名基于后验发射均值映回原 BOLD 量纲；三帧表展示中心，前、中、后三幅完整图见下。Yeo7 网络均值以每个 AAL 区的重叠占比加权，泛皮层或绝对值很小的对比应谨慎命名。\n\n![ROI 均值图](../results/"+m+"_Profiles.png)\n\n"+table(read("Transitions").query("model==@m and k==@k").pivot(index="source",columns="target",values="scan_mean_P").reset_index())+"\n\n表为扫描等权软转移概率。模型转移参数和所有 K 的扫描均值另存 [Transitions.csv](../results/Transitions.csv)。\n\n## 临床差异\n\n先列各 K 的 Holm 显著数，再列推荐 K 下每类指标原始 p 最小的一项，供定位效应。FO 与转移的差值按 0–1 概率，MDT 按秒；效应为标准化均值差。\n\n"+table(rates)+"\n\n"+table(focal)+"\n\n每项人数、差值、95% 区间、原始 p 和两种 Holm 结果见 [Clinical.csv](../results/Clinical.csv)。\n\n## 临床区分与局限\n\n"+table(cm[["k","contrast","auc","auc_lo","auc_hi","p_auc","q_auc","balanced_accuracy","ba_lo","ba_hi","p_ba","q_ba"]])+"\n\n在被试分组的训练折重新估计标准化、HMM 和分类器，测试折只做解码和评分。各 K 的留出表现属于固定配置的内部验证，选定配置后的独立外部性能尚未验证。小队列和扫描顺序、临床访视时点等因素限制 DBS 机制推断。"
        unmapped=pd.read_csv(NET).query("category=='Unmapped Cortex'").fraction_of_parcel.sum()/78
        text+=f"\n\n**网络注释覆盖。** 在 78 个 ROI 等权的口径下，已有重叠表中 {unmapped:.1%} 的份额为未映射皮层。网络排名仅描述已覆盖部分，状态解释以完整 ROI 图为主。"
        text+="\n\n## 协方差图的共同成分\n\n相同收缩目标及共同 BOLD 结构可抬高协方差图的相关。下表分别比较非对角元素、以及各状态扣除本次拟合占比加权平均协方差后的非对角元素；数值为跨种子中位数。\n\n"+table(d[["k","cov_corr","cov_deviation_corr"]])
        (ROOT/"reports"/(m+"_Optimization_Report.md")).write_text(text,encoding="utf8")
        texts.append(intro+" "+gate)
        fig,axs=plt.subplots(1,1 if m=="SingleFrame" else 3,figsize=(12,3.3),layout="constrained")
        subs=roi[(roi.model==m)&(roi.k==k)];lim=subs.BOLD.abs().max()
        for ax,(lag,panel) in zip(np.atleast_1d(axs),subs.groupby("lag")):
            mat=panel.pivot(index="state",columns="roi",values="BOLD").reindex(columns=ROI)
            im=ax.imshow(mat,aspect="auto",cmap="RdBu_r",vmin=-lim,vmax=lim);ax.set(title=f"{m}, lag {lag:+d}",xlabel="AAL78 ROI (zero based)",ylabel="State",yticks=range(k),yticklabels=range(1,k+1))
        fig.colorbar(im,ax=np.atleast_1d(axs).tolist(),label="BOLD");fig.savefig(OUT/(m+"_Profiles.png"),dpi=160);plt.close(fig)
    sel=pd.DataFrame(records);sel.to_csv(OUT/"Recommendation.csv",index=False)
    lines=[]
    for rec in records:
        m,k=rec["model"],rec["recommended_k"];cl=cli[(cli.model==m)&(cli.k==k)]
        for con,cg in cl.groupby("contrast"):
            row=cg.nsmallest(1,"p").iloc[0]
            p=pred[(pred.model==m)&(pred.k==k)&(pred.contrast==con)].iloc[0]
            lines.append(dict(model=m,k=k,contrast=con,min_p_feature=row.feature,delta=row.delta,effect=row.effect,CI_low=row.lo,CI_high=row.hi,holm=row.holm,AUC=p.auc,AUC_CI_low=p.auc_lo,AUC_CI_high=p.auc_hi,balanced_accuracy=p.balanced_accuracy,permutation_p_auc=p.p_auc))
    (ROOT/"reports/HMM_Model_Comparison_Report.md").write_text("# STN-BOLD-HMM Optimization v2.0\n\n65 次扫描，25 名患者配对、15 名 HC。两条路线均走完 4 个 K、每 K 20 个初始化，以及无患者泄漏的五折验证。两路线代表不同维度和不同时间支持集，原始对数似然、AIC/BIC 不作跨路线比较。\n\n"+table(sel)+"\n\n"+"\n\n".join(texts)+"\n\n"+table(pd.DataFrame(lines))+"\n\nK 的排序先看估计可靠性、留出预测和跨种子稳定性，临床效应及分类另行解释。若某些状态极少支持有效配对，即使群体层面能检出临床差异，也仍无法保证状态条件 ΦID 的被试层面精度。候选模型与映回原始 TR 的标签单独保存。正式 v1.0 保留，本次仅审计维持对计数。\n\n[单帧详报](SingleFrame_Optimization_Report.md) · [三帧详报](ThreeFrame_Optimization_Report.md) · [选择与分析口径](../Protocol.md)",encoding="utf8")
    interpretations=[]
    for rec in records:
        m,k=rec["model"],rec["recommended_k"]
        d=summary[summary.model==m];cvrow=d.loc[d["mean"].idxmax()]
        part=pred[(pred.model==m)&(pred.k==k)&(pred.contrast=="OFF-HC")].iloc[0]
        significant=cli[(cli.model==m)&(cli.holm<.05)]
        narrative=f"{m} 的留出每帧对数似然以 K={int(cvrow.k)} 最高，名义 BIC 以 K={int(d.loc[d.bic.idxmin(),'k'])} 最低。推荐 K={k} 的 OFF−HC 留出 AUC 为 {part.auc:.3f}（95% CI {part.auc_lo:.3f}–{part.auc_hi:.3f}，置换 p={part.p_auc:.3g}，Holm={part.q_auc:.3g}），固定阈值的平衡准确率为 {part.balanced_accuracy:.3f}（95% CI {part.ba_lo:.3f}–{part.ba_hi:.3f}，置换 p={part.p_ba:.3g}）。"
        if len(significant):
            for row in significant.itertuples():
                narrative+=f" K={row.k} 的 {row.contrast}、{row.feature} 差值为 {row.delta:.3f}（95% CI {row.lo:.3f}–{row.hi:.3f}），标准化效应 {row.effect:.2f}（95% CI {row.effect_lo:.2f}–{row.effect_hi:.2f}）。配置内 Holm={row.holm:.3g}，跨 K Holm={row.holm_all_k:.3g}。"
        else:narrative+=" 全部 K 的逐项临床比较均未通过配置内 Holm 校正。"
        targets=[ROOT/"reports"/(m+"_Optimization_Report.md"),ROOT/"reports/HMM_Model_Comparison_Report.md"]
        for path in targets:
            with path.open("a",encoding="utf8") as stream:stream.write("\n\n### "+m+" 的临床解释\n\n"+narrative+"\n")
if __name__=="__main__":main()
