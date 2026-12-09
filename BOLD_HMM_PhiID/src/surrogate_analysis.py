from statistical_analysis import *
from concurrent.futures import ThreadPoolExecutor

def batchmetric(x,t,i,j):
    # x has replicate, TR, ROI axes. Covariance reductions run over selected pairs of TR.
    v=np.stack([x[:,t-1][:,:,i],x[:,t-1][:,:,j],x[:,t][:,:,i],x[:,t][:,:,j]],axis=-1).transpose(0,2,1,3)
    v-=v.mean(2,keepdims=True)
    c=v.transpose(0,1,3,2)@v
    sd=np.sqrt(c.diagonal(axis1=-2,axis2=-1))
    c/=sd[...,None]*sd[...,None,:]
    a,b,d,e,f,g=c[...,0,1],c[...,0,2],c[...,0,3],c[...,1,2],c[...,1,3],c[...,2,3]
    def det3(a,b,c):return 1+2*a*b*c-a*a-b*b-c*c
    src=1-a*a; trg=1-g*g
    first=det3(a,b,e);second=det3(a,d,f)
    cross=g*src-(b*d+e*f-a*(b*f+e*d))
    det=(first*second-cross**2)/src
    shape=a.shape
    p=np.empty((*shape,4,4))
    for q,h,h1 in [(1,b,e),(2,d,f)]:
        p[...,1,q]=-.5*np.log1p(-h*h);p[...,2,q]=-.5*np.log1p(-h1*h1)
    p[...,3,1]=.5*np.log(src/first);p[...,3,2]=.5*np.log(src/second)
    p[...,1,3]=.5*np.log(trg/det3(b,d,g));p[...,2,3]=.5*np.log(trg/det3(e,f,g))
    p[...,3,3]=.5*np.log(src*trg/det)
    p[...,0,1:]=p[...,1:3,1:].min(-2)
    p[...,:,0]=p[...,:,1:3].min(-1)
    atom=(M@p@M.T).reshape(*shape,16)
    if not np.isfinite(atom).all():raise ValueError("singular surrogate covariance")
    return atom.mean(1)
def make(r,folder,replicates,stream):
    path=folder/(r.scan_id+".npz")
    if path.exists():return
    pair=np.random.default_rng(CFG["seed"]).permutation(78).reshape(39,2)
    i,j=np.sort(pair,axis=1).T
    d=aligned(r.scan_id);x=d["x"];valid=d["valid"]
    tr=np.flatnonzero(valid);segments=np.split(tr,np.flatnonzero(np.diff(tr)!=1)+1)
    fft=[np.fft.rfft(x[g],axis=0) for g in segments]
    scopes=[(m,s,scope_index(d[m],s)) for m in MODELS for s in ["global"]+STATES]
    reps=replicates
    result=np.full((reps+1,len(scopes),16),np.nan)
    seed=[CFG["seed"],r.Index]+([stream] if stream else [])
    rng=np.random.default_rng(np.random.SeedSequence(seed))
    for start in range(0,reps+1,20):
        n=min(20,reps+1-start);xx=np.full((n,*x.shape),np.nan)
        for g,spec in zip(segments,fft):
            angle=rng.uniform(-np.pi,np.pi,(n,*spec.shape));angle[:,0]=0
            if len(g)%2==0:angle[:,-1]=rng.choice([0,np.pi],(n,78))
            zz=np.fft.irfft(spec*np.exp(1j*angle),n=len(g),axis=1)
            if start==0:np.testing.assert_allclose(abs(np.fft.rfft(zz[0],axis=0)),abs(spec),atol=1e-10)
            xx[:,g]=zz
        if start==0:xx[0]=x
        for h,(m,s,t) in enumerate(scopes):
            if len(t)<CFG["minimum_pairs"]:continue
            arr=batchmetric(xx,t,i,j)
            if start==0:
                expected=evaluate(x,t,i,j,False)[:,:16].mean(0)
                np.testing.assert_allclose(arr[0],expected,atol=1e-9)
            result[start:start+n,h]=arr
    atomic(path,atoms=result,i=i,j=j)
def main(replicates=None,stream=0):
    from functools import partial
    replicates=replicates or CFG["surrogates"]
    folder=OUT/"surrogate" if not stream else OUT/"surrogate"/f"independent_{replicates}"
    folder.mkdir(exist_ok=True)
    with ThreadPoolExecutor(4) as pool:
        for k,_ in enumerate(pool.map(partial(make,folder=folder,replicates=replicates,stream=stream),IDX.itertuples()),1):
            if k%10==0:print("surrogates",k,flush=True)
    cube=np.stack([np.load(folder/(s+".npz"))["atoms"] for s in IDX.scan_id])
    rows=[]
    for group in ["ON","OFF","HC"]:
        for h,(m,s) in enumerate((m,s) for m in MODELS for s in ["global"]+STATES):
            g=cube[IDX.condition==group,:,h];g=g[np.isfinite(g[:,0,0])]
            if not len(g):continue
            avg=g.mean(0);obs=avg[0];null=avg[1:]
            p=np.minimum(1,2*(1+np.minimum((null>=obs).sum(0),(null<=obs).sum(0)))/len(avg))
            for j,a in enumerate(AT):rows.append(dict(group=group,model=m,scope=s,atom=a,n=len(g),observed=obs[j],null_mean=null[:,j].mean(),p=p[j]))
    df=pd.DataFrame(rows);df["q"]=df.groupby(["model","group"]).p.transform(holm)
    df.to_csv(folder/"Group_Null.csv",index=False)
    record=dict(replicates=replicates,scans=len(IDX),roi_pairs=39,tests=len(df),stream=stream)
    if stream:dump(folder/"completion.json",record)
    else:log(12,record)
if __name__=="__main__":
    main()
    main(4000,1)
