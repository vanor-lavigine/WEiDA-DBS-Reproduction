from common import *
def main():
    locked=json.loads((ROOT.parent/"BOLD_HMM_PhiID/outputs/audit/frozen_inputs.json").read_text())
    assert sha(CLIN)==locked["clinical_sha256"] and sha(BASE/"data_manifest/scans.csv")==locked["index_sha256"]
    scores=pd.read_csv(CLIN);assert len(scores)==scores.patient_id.nunique()==25
    for r in scores.itertuples():
        for cond in ["ON","OFF"]:
            row=IDX.set_index("scan_id").loc[getattr(r,cond.lower()+"_scan_id")]
            assert (row.subject,row.condition)==(r.patient_id,cond)
    assert IDX[IDX.condition=="HC"].subject.nunique()==15 and IDX.subject.nunique()==40
    info=[]
    for m,locked_model in zip(MODELS,locked["models"]):
        h=MODELS[m];p=h/"private/inputs.npz";mp=h/"results/State_Model.npz";model=np.load(mp)
        assert sha(p)==locked_model["input_sha256"] and sha(mp)==locked_model["model_sha256"]
        np.testing.assert_array_equal(model["roi"],ROI)
        a=load(m);x,c,raw=a["standardized"],a["clock"],a["raw"]
        np.testing.assert_allclose(x*a["sd"]+a["mean"],raw,atol=1e-10)
        np.testing.assert_array_equal(a["lengths"],np.diff(np.r_[0,np.flatnonzero((np.diff(c[:,0])!=0)|(np.diff(c[:,1])!=1))+1,len(c)]))
        if m=="SingleFrame":
            physical={(s,t):v for (s,t),v in zip(c,raw)}
        else:
            win=pd.read_csv(h/"private/windows.csv")
            np.testing.assert_array_equal(IDX.scan_id.to_numpy()[c[:,0]],win.scan_id)
            for j,name in enumerate(["prev_tr","center_tr","next_tr"]):
                np.testing.assert_array_equal(win[name],c[:,1]+j)
                np.testing.assert_array_equal(raw[:,78*j:78*(j+1)],np.stack([physical[s,t+j-1] for s,t in c]))
        fit=np.load(h/"private"/f"fit_{int(model['selected_seed'])}.npz")
        for r in IDX.itertuples():
            d=np.load(h/"private/scans"/(r.scan_id+".npz"));mask=c[:,0]==r.Index
            np.testing.assert_array_equal(d["tr"][d["valid"]],c[mask,1]+1)
            np.testing.assert_array_equal(d["viterbi"][d["valid"]],fit["path"][mask]+1)
        info.append(dict(route=m,N=len(x),D=x.shape[1],segments=len(a["lengths"]),input_sha256=sha(p),model_sha256=sha(mp)))
    pd.DataFrame(info).to_csv(OUT/"Audit.csv",index=False)
    assert set(ROI)==set(pd.read_csv(NET).roi)
    import scipy,sklearn,platform
    provenance=dict(software={"python":platform.python_version(),"numpy":np.__version__,"scipy":scipy.__version__,"sklearn":sklearn.__version__},input_models=info,clinical_sha256=sha(CLIN),clinical_strict_same_day=int(scores.strict_both_same_day.sum()),scans_sha256=sha(BASE/"data_manifest/scans.csv"),vb_sha256=sha(BASE/"src/vb.py"),network_mapping_sha256=sha(NET))
    (OUT/"Provenance.json").write_text(json.dumps(provenance,indent=2),encoding="utf8")
    print(info,flush=True)
if __name__=="__main__":main()
