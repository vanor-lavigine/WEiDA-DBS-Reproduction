from statistical_analysis import *
from scipy.optimize import linear_sum_assignment

def matching():
    gs=[];hs=[]
    for r in IDX.itertuples():
        d=aligned(r.scan_id);keep=d["center"]
        gs.append(d["g_singleframe"][keep]);hs.append(d["g_threeframe"][keep])
    def corr(ids):
        return np.corrcoef(np.vstack([gs[k] for k in ids]).T,np.vstack([hs[k] for k in ids]).T)[:4,4:]
    c=corr(range(len(IDX)));_,mapping=linear_sum_assignment(-c)
    rng=np.random.default_rng(CFG["seed"]);agree=np.zeros(4)
    blocks=[g.index.to_list() for _,g in IDX.groupby("subject")]
    for _ in range(500):
        sample=np.concatenate([blocks[k] for k in rng.integers(len(blocks),size=len(blocks))])
        agree+=linear_sum_assignment(-corr(sample))[1]==mapping
    df=pd.DataFrame(dict(single=np.arange(1,5),three=mapping+1,posterior_r=c[np.arange(4),mapping],bootstrap_match=agree/500))
    df.to_csv(OUT/"model_comparison/Matching.csv",index=False)
    pd.DataFrame(c).to_csv(OUT/"model_comparison/Posterior_similarity.csv",index=False)
    return df
def main():
    match=matching(); rec=[];group=[];motorrows=[]
    scores=pd.read_csv(CLIN).set_index("patient_id");score=scores.total_off-scores.total_on
    for a,b in [(0,0)]+list(zip(match.single,match.three)):
        sf="global" if not a else STATES[a-1];tf="global" if not b else STATES[b-1]
        for r in IDX.itertuples():process(r,"singleframe",sf,True)
        banks=[bank("singleframe",sf,True),bank("threeframe",tf)]
        keys=set(banks[0])&set(banks[1])
        bs=[{k:v[k] for k in keys} for v in banks]
        for key in sorted(keys):
            l,r=[v[key] for v in bs]
            if not a:np.testing.assert_allclose(l,r,rtol=0,atol=1e-12)
            for j in [0,15]:
                rec.append(dict(single=a,three=b,subject=key[0],condition=key[1],metric=AT[j],spatial_r=stats.spearmanr(l[:,j],r[:,j]).statistic,single_mean=l[:,j].mean(),three_mean=r[:,j].mean()))
        for tag,bb in zip(["single","three"],bs):
            for cond in ["ON_OFF","OFF_HC"]:
                x,y=samples(bb,cond);test=contrast(x.mean(1),y.mean(1),cond=="ON_OFF")
                for j,ix in enumerate(TESTS):group.append(dict(single=a,three=b,model=tag,contrast=cond,metric=NAMES[ix],n1=len(x),n2=len(y),**{k:v[j] for k,v in test.items()}))
            for row in motor(bb,score):motorrows.append(dict(single=a,three=b,model=tag,**row))
    df=pd.DataFrame(rec);df.to_csv(OUT/"model_comparison/Individual.csv",index=False)
    agg=df.groupby(["single","three","metric"]).agg(scans=("spatial_r","size"),spatial_r_median=("spatial_r","median"),single_mean=("single_mean","mean"),three_mean=("three_mean","mean")).reset_index()
    agg.to_csv(OUT/"statistics/Model_Comparison.csv",index=False)
    for name,rows in [("Matched_contrasts",group),("Matched_motor",motorrows)]:
        d=pd.DataFrame(rows);d.to_csv(OUT/"model_comparison"/(name+".csv"),index=False)
    log(13,dict(matching=match.to_dict("records")))
if __name__=="__main__":main()
