from gaussian_phiid import *
from extract_bold_pairs import scope_index
from aggregate_matrices import pair_matrices
STATES=[f"state_S{k}" for k in range(1,5)]
TRANS=[f"transition_{a}_{b}" for a in range(1,5) for b in range(1,5) if a!=b]
def process(r,m,scope,shared=False):
    name=("common_"+scope) if shared else scope
    path=file(m,r.scan_id,name)
    if path.exists():return
    with aligned(r.scan_id) as d:
        x,z=d["x"],d[m]
        if shared:z=np.where(d["center"],z,0)
    t=scope_index(z,scope);n=len(t)
    info=dict(n=n,t=t,status="insufficient_pairs",subject=r.subject,scan=r.scan_id,condition_group=r.condition,scope=scope)
    if scope.startswith("state"):
        mask=z==int(scope[-1])
        runs=sum(mask&~np.r_[False,mask[:-1]])
        info.update(fo=mask.sum()/sum(z>0),runs=runs,dwell=mask.sum()*2.1/runs if runs else np.nan)
    info["pair_runs"]=sum(np.diff(t)!=1)+int(n>0)
    if n>=CFG["minimum_pairs"]:
        chunks=[evaluate(x,t,i,j) for i,j in zip(np.array_split(I,8),np.array_split(J,8))]
        info.update({key:np.concatenate([c[key] for c in chunks]) for key in chunks[0]})
        mat=pair_matrices(info["values"])
        dest=OUT/m/"subject_matrices";dest.mkdir(exist_ok=True)
        atomic(dest/(r.scan_id+"_"+name+".npz"),matrices=mat,metrics=NAMES)
        info["status"]="computed"
    atomic(path,**info)
def pilot_run():
    pilot=IDX[IDX.subject.isin([IDX[IDX.condition==g].subject.iloc[0] for g in ["HC","OFF"]])]
    for r in pilot.itertuples():
        for m in MODELS:
            for s in ["global"]+STATES+TRANS:process(r,m,s)
    from phyid.calculate import calc_PhiID
    for r in pilot.itertuples():
        for m in MODELS:
            d=np.load(file(m,r.scan_id,"global"));t=d["t"];x=aligned(r.scan_id)["x"]
            # First continuous block checked independently against reference; then verify saved full pair.
            block=np.split(t,np.flatnonzero(np.diff(t)!=1)+1)
            g=max(block,key=len)
            v=x[g[0]-1:g[-1]+1,:2]
            ref=calc_PhiID(v[:,0],v[:,1],1)[0]
            np.testing.assert_allclose(evaluate(x,g,[0],[1],False)[0,:16],[ref[a].mean() for a in AT],atol=1e-9)
            np.testing.assert_allclose(d["values"][0],evaluate(x,t,[0],[1],False)[0],atol=1e-9)
    log(4,dict(subjects=pilot.subject.nunique(),scans=len(pilot)))
def run():
    pilot_run()
    for n,m,scopes in [(5,"singleframe",["global"]),(6,"singleframe",STATES),(7,"threeframe",["global"]),(8,"threeframe",STATES)]:
        for r in IDX.itertuples():
            for s in scopes:process(r,m,s)
        log(n,dict(model=m,scans=len(IDX),scopes=scopes))
    for m in MODELS:
        for r in IDX.itertuples():
            for s in TRANS:process(r,m,s)
    log(9,dict(transition_scopes=65*12*2))
if __name__=="__main__":
    sys.path.insert(0,str(ROOT/"reference"));run()
