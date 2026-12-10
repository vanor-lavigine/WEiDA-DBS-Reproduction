"""Audit the saved posterior, scan archives, and clinical matches before aggregation."""
from shared import *
from scipy.special import xlogy
from scipy.stats import rankdata
from collections import defaultdict
err=defaultdict(float)

def near(key,x,y,tol=None):
    d=float(np.max(np.abs(np.asarray(x,float)-np.asarray(y,float))))
    check(d<=(CFG['atol'] if tol is None else tol),f'{key} {d}')
    err[key]=max(err[key],d)

def preflight():
    n=lockcheck()
    status=get(SRC/'run_status.json')
    source=get(SRC/'input_manifest.json')
    cfg=yaml.safe_load((BASE/'config.yaml').read_text(encoding='utf-8'))
    for k in ['model','estimator']:
        check(all(cfg[k][v]==x for v,x in CFG[k].items()),k)
    check(cfg['lag']==1 and cfg['atoms']==CFG['atoms'] and status['state']=='verified','input status')
    check(sha(CLIN)==source['clinical_sha256'],'clinical hash')
    check(sha(OLD/'input_sha256.csv')==source['inventory_sha256'],'parent manifest')
    paths=read(OLD/'input_sha256.csv')
    for r in paths.itertuples():
        check(sha(WS/r.file)==r.sha256,'upstream file '+r.file)
    cp=OLD/'complete_vb_posterior.npz'
    check(sha(cp)==status['posterior_sha256'],'posterior hash')
    code=[BASE/k for k in ['config.yaml','Protocol.md','information.py','mixture.cu','common.py','restore.py','transition.py','run.py','test_numerics.py']]
    fp=hashlib.sha256(''.join(sha(f) for f in code+[OLD/'build/mixture.dll',OLD/'input_sha256.csv',cp]).encode()).hexdigest()
    check(fp==status['fingerprint']==CFG['fingerprint'],'fingerprint')
    with np.load(cp) as h:
        check(int(h['k'])==3 and int(h['seed'])==260812 and str(h['fingerprint'])==source['inventory_sha256'],'frozen model')
        idx,xi,gam,vit,lens=[h[k] for k in ['clock','xi','gamma','path','lengths']]
    check(idx.shape==(11323,2) and len(lens)==242 and sum(lens)==len(idx),'clock')
    ok=np.ones(len(idx),bool)
    ok[np.cumsum(lens)-1]=False
    valid=np.flatnonzero(ok)
    check(np.all(idx[valid+1]-idx[valid]==[0,1]),'adjacency')
    near('xi_mass',xi[ok].sum((1,2)),1,1e-8)
    near('xi_source',xi[ok].sum(2),gam[valid],1e-8)
    near('xi_target',xi[ok].sum(1),gam[valid+1],1e-8)
    c=read(CLIN).sort_values('patient_id').reset_index(drop=True)
    cols=['patient_id','on_scan_id','off_scan_id']
    check(len(c)==c.patient_id.nunique()==25 and np.unique(c[cols[1:]]).size==50,'roster')
    inc,patient,delta=[read(OLD/(k+'.csv')).sort_values('patient_id').reset_index(drop=True) for k in ['included_patients','patient_changes','paired_phi_deltas']]
    for q in [inc,patient,delta]:
        check(q[cols].equals(c[cols]),'matched identities')
    check(inc.included.all() and (inc.valid_intersection==3003).all(),'retention')
    y=np.column_stack([c[e+'_off']-c[e+'_on'] for e in END]).astype(float)
    near('clinical_changes',y,patient[END],0)
    near('clinical_scores',y,c[[e+'_improvement' for e in END]],0)
    near('historical_endpoints',y[:,:2],delta[END[:2]],0)
    st=read(STAB).query("model=='ThreeFrame' and k==3")
    qc=dict(frozen_files=n,upstream_hashes=len(paths),fingerprint=fp,reference=CFG['reference'],
         posterior_sha256=status['posterior_sha256'],n_patients=len(c),n_scans=50,n_pairs=3003,
         scan_pairs=150150,matrices_checked=1250,global_common_pairs=3003,clinical_hash=sha(CLIN),
         strict_both_same_day=int(c.strict_both_same_day.sum()),date_verified=int(c.date_verified.sum()),
         ARI=dict(zip(st['quantile'].astype(str),st.ARI)),Viterbi_median=st.viterbi.median())
    return c,patient,delta,y,idx,xi,vit,ok,qc

def conditional(x):
    a=x[...,4]
    return np.stack([a,x[...,7]-a,x[...,5]-a,x[...,8]-x[...,7]-x[...,5]+a],axis=-1)

def algebra(x):
    near('atoms_total',x[...,9:].sum(-1),x[...,8])
    near('state_lattice',x[...,[9,11,17,19]].sum(-1),x[...,4])
    near('cmi_total',conditional(x).sum(-1),x[...,8])

def augment(net):
    a,b,c,_=np.moveaxis(net,2,0)
    return np.concatenate([net,np.stack([a-c,b-c,a-b,a-2*b+c],axis=2)],axis=2)

def main():
    start=time.perf_counter()
    c,patient,delta,y,idx,xi,vit,ok,qc=preflight()
    print('Verified upstream provenance and clinical pairs',flush=True)
    mapping=read(OUT/'Motor_ROI_Pair_Mapping.csv')
    roi=read(ROI).roi.to_numpy()
    ij=mapping[['index_a','index_b']].to_numpy()
    a,b=ij.T
    roster=read(ROI.with_name('scans.csv'))
    timings=read(OLD/'time_pairs.csv')
    transitions=read(OLD/'scan_transitions.csv')
    hashes=read(OLD/'scan_archive_hashes.csv').set_index('scan',verify_integrity=True)
    prev=read(OLD/'scan_brain_means.csv').set_index('scan_id',verify_integrity=True)
    mask=masks()
    ids=c[['off_scan_id','on_scan_id']].to_numpy()
    check(len(hashes)==len(prev)==50 and len(transitions)==450 and len(timings)==8536,'raw rows')
    raw=np.empty((25,2,3003,25))
    errors=np.empty_like(raw)
    freq=np.empty((25,2,9))
    support=[]
    for u,j in np.ndindex(25,2):
        sn=ids[u,j]
        cond=CONDS[j]
        pid=c.patient_id[u]
        row=roster.index[roster.scan_id==sn].item()
        h=timings.loc[timings.scan==sn]
        t=transitions.loc[transitions.scan==sn].sort_values(['source','target'])
        for fr in [roster.iloc[[row]],h,t,prev.loc[[sn]]]:
            check((fr.subject==pid).all() and (fr.condition==cond).all(),'identity')
        r=h.embedding_row_0.to_numpy()
        check(len(r)>0 and np.array_equal(r,np.flatnonzero(ok & (idx[:,0]==row))),'complete valid pairs')
        near('TR',idx[r,1]+1,h.center_tr,0)
        near('TR',idx[r+1,1]+1,h.next_center_tr,0)
        near('labels',vit[r]+1,h.source_hard,0)
        near('labels',vit[r+1]+1,h.target_hard,0)
        check(t.edge.to_list()==cross(['S1','S2','S3']) and (t.N==len(r)).all(),'edges')
        w=xi[r].reshape(len(r),9).sum(0)
        near('W',w,t.W)
        near('F',w/len(r),t.F_soft)
        freq[u,j]=t.F_soft.to_numpy()
        with np.load(OLD/'scans'/(sn+'.npz')) as inp:
            near('xi_full',xi[r],inp['xi'],0)
            near('center_rows',r,inp['center_row'],0)
            near('xi_pi',inp['pi'],w/len(r))
            check(np.array_equal(inp['low'],t.low_support),'support indicators')
        path=OLD/'scans'/(sn+'_PhiID.npz')
        check(sha(path)==hashes.loc[sn,'full_sha256'],'archive hash')
        with np.load(path,allow_pickle=False) as z:
            check(str(z['fingerprint'])==CFG['fingerprint'],'archive fingerprint')
            check(z['feature_names'].tolist()==FEAT and np.array_equal(z['roi'],roi),'features/ROI')
            check(np.array_equal(z['pairs'],ij),'pair mapping')
            v=z['value']
            se=z['se']
            check(v.shape==se.shape==(3003,25) and np.isfinite(v).all() and np.isfinite(se).all(),'values')
            check((se>=0).all() and (se<=np.maximum(.001,.01*np.abs(v))+1e-12).all(),'SE')
            check(z['computed_regularized'].shape==(3003,) and z['computed_regularized'].all() and (z['reason']=='').all(),'computed')
            mats=z['matrices']
            check(mats.shape==(25,78,78) and np.isnan(mats.diagonal(axis1=1,axis2=2)).all(),'diagonals')
            near('upper',mats[:,a,b],v.T,0)
            near('lower',mats[:,b,a],v.T,0)
            pi=z['pi']
            low=z['low_support']
            mass=float(z['low_support_mass'])
            check(pi.shape==low.shape==(9,) and np.array_equal(low,t.low_support),'support marker')
            near('pi',pi,freq[u,j])
            near('low_mass',mass,pi[low].sum())
            p=pi.reshape(3,3)
            mi_s=xlogy(p,p).sum()-xlogy(p.sum(0),p.sum(0)).sum()-xlogy(p.sum(1),p.sum(1)).sum()
            near('state_MI_shared',v[:,4],mi_s)
            algebra(v)
            raw[u,j]=v
            errors[u,j]=se
            near('original_scan_means',v.mean(0),prev.loc[sn,FEAT])
            support.append(dict(subject=pid,scan=sn,condition=cond,n=len(r),low=int(low.sum()),
                     low_non_diag=int(low.reshape(3,3)[~np.eye(3,dtype=bool)].sum()),mass=mass,
                     min_eig=z['min_eig'].min(),max_cond=z['condition'].max(),max_SE=se.max()))
    support=pd.DataFrame(support)
    csv(support,P/'scan_support.csv')
    qc.update(low_cells=int(support.low.sum()),low_non_diag=int(support.low_non_diag.sum()),low_scans=int((support.low>0).sum()),
              mass_median=support.mass.median(),mass_max=support.mass.max(),max_se=support.max_SE.max(),
              min_eigenvalue=support.min_eig.min(),max_condition=support.max_cond.max(),adjacent=support.groupby('condition').n.sum().to_dict())
    near('frequency_change',freq[:,1]-freq[:,0],patient[['soft_'+a for a in cross(['S1','S2','S3'])]])
    f32=patient['soft_S3→S2'].to_numpy()
    near('delta_F32',f32,delta.delta_F32,0)
    check(np.array_equal(rankdata(f32),rankdata(freq[:,1,7]-freq[:,0,7])),'F32 order')
    # Keep original ordering for the old full-brain arithmetic mean.
    net=np.stack([raw[:,:,m,:].mean(2) for m in mask],axis=2)
    near('global_weighted',np.einsum('ijkf,k->ijf',net[:,:,:3],[28,560,2415])/3003,net[:,:,3])
    algebra(net)
    near('A_equal',net[:,:,:,4],net[:,:,3:4,4])
    net=augment(net)
    near('Specific_four',net[:,:,4,[9,11,17,19]].sum(-1),0)
    cmi=conditional(raw)
    csum=augment(np.stack([cmi[:,:,m,:].mean(2) for m in mask],axis=2))
    near('cmi_network',csum,conditional(net))
    global_delta=net[:,1,3]-net[:,0,3]
    near('paired_original',global_delta[:,9:],delta[AT])
    before=read(SRC/'atom_means.csv')
    b0=read(SRC/'mi_means.csv')
    check(before.atom.tolist()==AT and b0.MI.tolist()==MI,'original feature names')
    for j,g in enumerate(CONDS):
        near('original_MI',net[:,j,3,:9].mean(0),b0[g])
        near('original_atoms',net[:,j,3,9:].mean(0),before['mean_'+g])
    near('original_MI_delta',global_delta[:,:9].mean(0),b0.delta)
    near('original_atom_delta',global_delta[:,9:].mean(0),before.mean_delta)
    near('original_atom_sd',global_delta[:,9:].std(0,ddof=1),before.sd_delta)
    near('original_atom_median',np.median(global_delta[:,9:],axis=0),before.median_delta)
    detail=[]
    negative=[]
    for k,cols in enumerate([[4],[7,4],[5,4],[8,7,5,4]]):
        z=cmi[...,k]
        e=errors[...,cols].sum(-1)
        neg=z<0
        meaningful=z < -1e-12
        defined=meaningful & (e>0)
        negative.append(dict(feature='ABCD'[k],minimum=z.min(),negative_n=int(neg.sum()),
             absolute_above_1e_12=int(meaningful.sum()),negative_zero_SE=int((neg & (e==0)).sum()),
             exceed_SE_plus_1e_12=int(((-z)>e+1e-12).sum()),
             max_ratio_above_1e_12=float(np.max(np.abs(z[defined])/e[defined])) if defined.any() else None,n=z.size))
        for u,j,i in np.argwhere(neg):
            detail.append(dict(scan=ids[u,j],condition=CONDS[j],pair_id=i,feature='ABCD'[k],value=z[u,j,i],SE_sum=e[u,j,i]))
    csv(negative,OUT/'Conditional_MI_Numerics.csv')
    csv(pd.DataFrame(detail,columns=['scan','condition','pair_id','feature','value','SE_sum']),P/'negative_cmi.csv')
    qc['cmi']=negative
    summaries=[]
    srows=[]
    for g,m in zip(GN,mask):
        for cd,fr in support.groupby('condition'):
            srows.append(dict(network_group=g,condition=cd,scans=len(fr),pairs_per_scan=m.sum(),valid_pairs=m.sum()*len(fr),
                   low_cells=fr.low.sum(),low_off_diagonal=fr.low_non_diag.sum(),low_scans=(fr.low>0).sum(),median_low_mass=fr.mass.median(),
                   max_low_mass=fr.mass.max(),max_se=errors[:,CONDS.index(cd),m,:].max()))
    csv(srows,OUT/'Network_Support.csv')
    for values,names,tag in [(net[...,9:],AT,'phi'),(net[...,:9],MI,'mi'),(csum,list('ABCD'),'cmi')]:
        scans=[]
        dif=[]
        for k,g in enumerate(GN):
            for l,f in enumerate(names):
                v=values[:,:,k,l]
                for u in range(25):
                    if k<4:
                        for j in range(2):
                            scans.append(dict(subject=c.patient_id[u],scan=ids[u,j],condition=CONDS[j],network_group=g,
                                              feature=f,value=v[u,j],pair_count=mask[k].sum()))
                    dif.append(dict(subject=c.patient_id[u],scan_OFF=ids[u,0],scan_ON=ids[u,1],network_group=g,
                                    feature=f,OFF=v[u,0],ON=v[u,1],delta=v[u,1]-v[u,0]))
                for cd,vec in zip(CONDS+['ON-OFF'],[v[:,0],v[:,1],v[:,1]-v[:,0]]):
                    summaries.append(dict(measure=tag,network_group=g,feature=f,condition=cd,n=len(vec),
                        mean=vec.mean(),sd=vec.std(ddof=1),median=np.median(vec),q25=np.quantile(vec,.25),q75=np.quantile(vec,.75)))
        csv(scans,P/f'network_{tag}_scan.csv')
        csv(dif,P/f'network_{tag}_patient_delta.csv')
    csv(summaries,OUT/'Network_PhiID_Descriptive.csv')
    np.savez(P/'analysis.npz',atoms=raw[...,9:],net=net,cm=csum,scores=y,f32=f32,old=delta[AT].to_numpy(),patients=c.patient_id.to_numpy(str))
    qc['max_errors']=dict(err)
    js(qc,P/'audit.json')
    print('Audited',qc['scan_pairs'],qc['adjacent'],qc['cmi'],max(err.values()),flush=True)
    stage('aggregate',start)
if __name__=='__main__':
    main()
