"""Bilateral-set reference. Recompute the 70-region complement on every draw."""
from shared import *
from inference import rankz
from threadpoolctl import threadpool_limits

METRICS=['mean_delta','Cohen_dz','rho_total','rho_tremor']
def metrics(delta,y):
    return np.concatenate([delta.mean(1)[...,None],(delta.mean(1)/delta.std(1,ddof=1))[...,None],
             rankz(delta,1).transpose(0,2,1)@rankz(y)],axis=-1)
def qtile(z,value):
    return 100*((z<value).mean()+.5*(z==value).mean())
def main():
    start=time.perf_counter()
    data=np.load(P/'analysis.npz')
    raw=data['atoms']
    y=data['scores'][:,:2]
    mp=read(OUT/'Motor_ROI_Definition.csv')
    group={g:d.roi_index_zero_based.tolist() for g,d in mp.groupby('bilateral_name',sort=False)}
    real=list(mp[mp.membership=='M'].bilateral_name.unique())
    other=[k for k in group if k not in real]
    check(len(real)==4 and len(other)==35,'bilateral')
    allsets=list(itertools.combinations(other,4))
    nd=min(CFG['random_sets'],len(allsets))
    draw=np.random.default_rng(SEED).choice(len(allsets),nd,replace=False)
    selections=[allsets[i] for i in draw]
    ids=np.array([sum([group[k] for k in s],[]) for s in selections])
    check(len(set(map(tuple,ids)))==nd and not np.isin(ids,mp[mp.membership=='M'].roi_index_zero_based).any(),'unique controls')
    csv([dict(draw=i,regions='|'.join(names),indices='|'.join(map(str,m))) for i,(names,m) in enumerate(zip(selections,ids))],P/'bilateral_sets.csv')
    a,b=np.triu_indices(78,1)
    lookup=np.full((78,78),-1)
    lookup[a,b]=lookup[b,a]=np.arange(3003)
    incident=np.zeros((3003,78))
    incident[np.arange(3003),a]=1
    incident[np.arange(3003),b]=1
    rawpairs=np.ascontiguousarray(raw.transpose(2,0,1,3))
    node=(incident.T@rawpairs.reshape(3003,-1)).reshape(78,25,2,16)
    total=rawpairs.sum(0)
    def calc(sel):
        n=sel.shape[1]
        x,y=np.triu_indices(n,1)
        within=rawpairs[lookup[sel[:,x],sel[:,y]]].sum(1)
        mixed=node[sel].sum(1)-2*within
        outside=total-within-mixed
        return np.stack([within/len(x),mixed/(n*(78-n)),outside/((78-n)*(77-n)//2)],axis=3)
    def direct(sel):
        u=np.isin(a,sel).astype(int)+np.isin(b,sel)
        return np.stack([raw[:,:,u==k].mean(2) for k in [2,1,0]],axis=2)
    def specific(net):
        x=net[:,:,1]-net[:,:,0]
        return x[:,:,0]-x[:,:,2]
    m=mp[mp.membership=='M'].roi_index_zero_based.to_numpy()
    baseline=data['net'][:,:,:3,9:]
    actual=metrics(specific(baseline[None]),y)[0]
    deviations=[]
    for subset in [m,ids[0],ids[nd//2],ids[-1]]:
        deviations.append(float(np.max(abs(calc(subset[None])[0]-direct(subset)))))
    deviations.append(float(abs(calc(m[None])[0]-baseline).max()))
    check(max(deviations)<1e-10,'spatial means')
    stats=np.empty((nd,16,4))
    for i in range(0,nd,64):
        net=calc(ids[i:i+64])
        stats[i:i+len(net)]=metrics(specific(net),y)
    check(np.isfinite(stats).all(),'valid reference')
    np.savez(P/'spatial.npz',ref=stats,actual=actual,metrics=METRICS,regions=ids)
    rows=[]
    for j,k in np.ndindex(16,4):
        z=stats[:,j,k]
        v=actual[j,k]
        rows.append(dict(feature=AT[j],metric=METRICS[k],observed=v,draws=nd,population=len(allsets),
            signed_percentile=qtile(z,v),abs_percentile=qtile(abs(z),abs(v)),ref_median=np.median(z),
            ref_lower=np.percentile(z,2.5),ref_upper=np.percentile(z,97.5),abs_median=np.median(abs(z)),
            abs_lower=np.percentile(abs(z),2.5),abs_upper=np.percentile(abs(z),97.5)))
    csv(rows,OUT/'Network_Spatial_Reference.csv')
    leave=[]
    for k in real:
        keep=m[~np.isin(m,group[k])]
        net=direct(keep)
        deviations.append(float(np.max(abs(calc(keep[None])[0]-net))))
        est=metrics(specific(net[None]),y)[0]
        means=(net[:,1]-net[:,0]).mean(0)
        for i,f in enumerate(AT):
            row=dict(drop=k,feature=f,n=25,MM_pairs=15,MO_pairs=432,OO_pairs=2556,
                     delta_MM=means[0,i],delta_MO=means[1,i],delta_OO=means[2,i])
            for j,e in enumerate(METRICS):
                row[e]=est[i,j]
                row[e+'_full']=actual[i,j]
                row[e+'_change']=est[i,j]-actual[i,j]
                row[e+'_same_sign']=np.sign(est[i,j])==np.sign(actual[i,j])
            leave.append(row)
    check(max(deviations)<1e-10,'six-region complement')
    csv(leave,OUT/'Network_LeaveOneRegion_Out.csv')
    js(dict(unique_draws=nd,population=len(allsets),max_direct_error=max(deviations)),P/'spatial_checks.json')
    print('Spatial',len(allsets),nd,max(deviations))
    stage('spatial',start)
if __name__=='__main__':
    with threadpool_limits(limits=1):
        main()
