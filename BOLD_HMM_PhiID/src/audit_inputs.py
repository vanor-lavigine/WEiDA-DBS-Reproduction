from common import *
from align_singleframe import original_clock
from align_threeframe import check_window_blocks
def main(audit_only=False):
    assert len(IDX)==65 and IDX.subject.nunique()==40
    mf=pd.read_csv(WS/"WEiDA_STN25_HC15_K4_20261117/input_manifest.csv").set_index("scan")
    scores=pd.read_csv(CLIN)
    assert len(scores)==25 and scores.patient_id.is_unique
    for r in scores.itertuples():
        for g in ["ON","OFF"]:
            y=IDX.set_index("scan_id").loc[getattr(r,g.lower()+"_scan_id")]
            assert (y.subject,y.condition)==(r.patient_id,g)
    rec=[]; datasets={}; descriptions=[]
    for m,rel in MODELS.items():
        h=WS/rel; priv=h/"private"; mp=h/"results/State_Model.npz"
        assert sha(mp)==sha(ROOT.parent/h.name/"results/State_Model.npz")
        d=np.load(mp); seed=int(d["selected_seed"]); f=np.load(priv/f"fit_{seed}.npz"); a=np.load(priv/"inputs.npz")
        z,c,raw=a["standardized"],a["clock"],a["raw"]
        np.testing.assert_array_equal(d["roi"],ROI)
        np.testing.assert_array_equal(d["standardized_mean"],f["mean"])
        np.testing.assert_array_equal(d["standardized_cov"],f["cov"])
        np.testing.assert_allclose(z*a["sd"]+a["mean"],raw,atol=1e-10)
        np.testing.assert_array_equal(d["standardization_sd"],a["sd"])
        np.testing.assert_array_equal(d["standardization_mean"],a["mean"])
        assert len(c)==len(z)==sum(a["lengths"]) and np.isfinite(z).all()
        audit=pd.read_csv(priv/"input_audit.csv").set_index("scan_id")
        descriptions.append(dict(model=m,seed=seed,shape=str(z.shape),model_sha256=sha(mp),input_sha256=sha(priv/"inputs.npz"),model_path=str(mp.relative_to(WS)),fit_sha256=sha(priv/f"fit_{seed}.npz")))
        if m=="threeframe":
            windows=pd.read_csv(priv/"windows.csv")
            np.testing.assert_array_equal(windows.scan_id,IDX.scan_id.to_numpy()[c[:,0]])
            for lag,col in enumerate(["prev_tr","center_tr","next_tr"]):np.testing.assert_array_equal(windows[col],c[:,1]+lag)
        data=[]
        for r in IDX.itertuples():
            scan=r.scan_id
            if m=="singleframe":
                p=WS/"STN-DBS_105_AAL78_20261117/PD_DBS_zcc/derivatives/fmripost"/scan/(scan+"_BOLD_AAL1ctx_MNI_basic36_sm6.csv")
                assert sha(p)==mf.loc[scan,"sha256"]
                np.testing.assert_array_equal(pd.read_csv(p,nrows=0).columns[1:],ROI)
            assert audit.loc[scan,"sha256"]==mf.loc[scan,"sha256"] and audit.loc[scan,"condition"]==r.condition
            dec=np.load(priv/"scans"/(scan+".npz"));valid=dec["valid"]
            sel,t=original_clock(c,r.Index,dec)
            np.testing.assert_array_equal(f["path"][sel]+1,dec["viterbi"][valid])
            np.testing.assert_array_equal(f["gamma"][sel],dec["gamma"][valid])
            np.testing.assert_allclose(f["gamma"][sel].sum(1),1)
            if m=="singleframe":
                x=np.full((len(valid),78),np.nan);x[t]=z[sel]
                rr=np.full_like(x,np.nan);rr[t]=raw[sel]
            else:
                rr=datasets["singleframe"][r.Index][4]
                x=datasets["singleframe"][r.Index][0]
                check_window_blocks(raw,sel,t,rr)
            data.append((x,dec["viterbi"],dec["gamma"],valid,rr))
        datasets[m]=data
    desc=pd.DataFrame(descriptions);desc.to_csv(OUT/"audit/models.csv",index=False)
    manifest=dict(models=descriptions,configuration=sha(ROOT/"config/config.yaml"),clinical_sha256=sha(CLIN),index_sha256=sha(MAN/"scans.csv"))
    lock=OUT/"audit/frozen_inputs.json"
    if lock.exists() and json.loads(lock.read_text(encoding="utf8"))!=manifest:
        raise RuntimeError("Frozen inputs or configuration changed; use a separate output directory.")
    dump(lock,manifest)
    dump(ROOT/"config/roi_mapping.json",ROI.tolist());dump(ROOT/"config/subject_mapping.json",IDX.to_dict("records"))
    visit=scores.groupby(["on_visit_status","off_visit_status"],dropna=False).size().rename("patients").reset_index()
    (REP/"01_Input_Audit.md").write_text("# 冻结输入审计\n\n"+table(desc)+"\n\n65 次扫描、25 名配对患者及 15 名 HC。已核对原始数据 SHA、两套导出代码、模型协方差和均值、冻结清单及逐 TR 后验。训练入口均为对应模型目录的 run.py，主报告位于各自 reports。按临床表的原始字段汇总评分与扫描时间证据如下。\n\n"+table(visit),encoding="utf8")
    log(1,descriptions)
    if audit_only:return
    for r in IDX.itertuples():
        x,v,g,valid,_=datasets["singleframe"][r.Index];_,w,h,cent,_=datasets["threeframe"][r.Index]
        assert np.all(~cent|valid)
        path=OUT/"aligned_data"/(r.scan_id+".npz")
        data=dict(subject=r.subject,scan=r.scan_id,condition=r.condition,tr=np.arange(1,len(x)+1),x=x,singleframe=v,threeframe=w,g_singleframe=g,g_threeframe=h,valid=valid,center=cent)
        if path.exists():
            with np.load(path) as existing:
                for key,val in data.items():np.testing.assert_array_equal(existing[key],val)
        else:atomic(path,**data)
        for m,tag in [("singleframe",v),("threeframe",w)]:
            rec.append(dict(scan=r.scan_id,model=m,labelled=sum(tag>0),pairs=sum((tag[:-1]>0)&(tag[1:]>0))))
    df=pd.DataFrame(rec);df.to_csv(OUT/"audit/clock.csv",index=False)
    (REP/"02_Time_Alignment_Report.md").write_text("# 原始时间轴\n\n主键为受试者、扫描、原始 TR。单帧 clock[:,1]+1 与 tr[valid] 一致；三帧 run.py 输出的 prev_tr、center_tr、next_tr 分别为 clock[:,1]+0、+1、+2。三块原始 BOLD 和单帧缓存逐数相等。两法均取同一标准化的原始 78 区 BOLD。全局分析也要求相邻两端均有该模型标签，使全局与状态分析使用同一支持集。\n\n"+table(df.groupby("model")[["labelled","pairs"]].sum().reset_index()),encoding="utf8")
    log(2,df.groupby("model").pairs.sum().to_dict())
if __name__=="__main__": main()
