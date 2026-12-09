from common import *
from clinical import adjust
from scipy.stats import ttest_rel,ttest_ind
from sklearn.metrics import roc_auc_score,balanced_accuracy_score
def main():
    seeds=pd.read_csv(OUT/"Seeds.csv");pairs=pd.read_csv(OUT/"Seed_pairs.csv")
    assert (seeds.groupby(["model","k"]).size()==20).all() and len(seeds)==160
    assert (pairs.groupby(["model","k"]).size()==190).all() and len(pairs)==1520
    clinical=pd.read_csv(OUT/"Clinical.csv")
    assert len(clinical)==4*sum(k*k+2*k for k in range(3,7))
    for _,g in clinical.groupby(["model","k","contrast"]):
        np.testing.assert_allclose(g.holm,adjust(g.p),atol=1e-12,equal_nan=True)
    checks=[]
    for w in pd.read_csv(OUT/"Winners.csv").itertuples():
        f=np.load(fitfile(w.model,w.k,w.seed));k=w.k;metrics=f["metrics"];c=load(w.model)["clock"]
        assert metrics.shape==(65,k*k+2*k) and len(f["path"])==len(c)
        np.testing.assert_allclose(metrics[:,:k].sum(1),1)
        tr=metrics[:,2*k:].reshape(-1,k,k);rs=tr.sum(2);np.testing.assert_allclose(rs[np.isfinite(rs)],1)
        for con in ["ON-OFF","OFF-HC"]:
            a,b=con.split("-")
            va,vb=[metrics[IDX[IDX.condition==g].sort_values("subject").index,0] for g in [a,b]]
            p=ttest_rel(va,vb).pvalue if a=="ON" else ttest_ind(va,vb,equal_var=False).pvalue
            row=clinical.query("model==@w.model and k==@k and contrast==@con and feature=='FO_S1'").iloc[0]
            np.testing.assert_allclose(p,row.p,atol=1e-11)
        checks.append((w.model,k))
    pred=pd.read_csv(PR/"out_of_fold_predictions.csv");summ=pd.read_csv(OUT/"Generalization.csv")
    for (m,k,con),f in pred.groupby(["model","k","contrast"]):
        d=f.merge(IDX,left_on="scan",right_on="scan_id",validate="one_to_one")
        assert d.groupby("subject").fold.nunique().max()==1
        y=d.condition.eq(con.split("-")[0])
        row=summ.query("model==@m and k==@k and contrast==@con").iloc[0]
        np.testing.assert_allclose([row.auc,row.balanced_accuracy],[roc_auc_score(y,d.score),balanced_accuracy_score(y,d.score>=0)])
    for r in pd.read_csv(OUT/"Recommendation.csv").itertuples():
        f=np.load(fitfile(r.model,r.recommended_k,r.seed));c=load(r.model)["clock"]
        for scan in IDX.itertuples():
            d=np.load(PR/(r.model+"_candidate_labels")/(scan.scan_id+".npz"))
            use=c[:,0]==scan.Index;np.testing.assert_array_equal(np.flatnonzero(d["valid"]),c[use,1])
            np.testing.assert_array_equal(d["viterbi"][d["valid"]],f["path"][use]+1)
            np.testing.assert_allclose(d["gamma"][d["valid"]].sum(1),1)
    rec=dict(seed_fits=len(seeds),seed_pair_comparisons=len(pairs),cv_fold_models=len(pd.read_csv(OUT/"Holdout_likelihood.csv")),clinical_tests=len(clinical),verified_classifiers=len(summ),candidate_scan_exports=130)
    (OUT/"Verification.json").write_text(json.dumps(rec,indent=2),encoding="utf8")
    print(rec)
if __name__=="__main__":main()
