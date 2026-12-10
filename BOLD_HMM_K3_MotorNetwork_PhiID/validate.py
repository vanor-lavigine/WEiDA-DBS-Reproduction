"""Independent re-evaluation from the long private tables and independent formulas."""
from shared import *
from scipy import stats
from statsmodels.stats.multitest import multipletests
from threadpoolctl import threadpool_limits

diff={}
def verify(k,x,y,atol=1e-10):
    x=np.asarray(x,float); y=np.asarray(y,float)
    np.testing.assert_allclose(x,y,rtol=0,atol=atol,err_msg=k)
    diff[k]=max(diff.get(k,0.),float(np.nanmax(abs(x-y),initial=0)))
def correct(t,scope,n):
    v=t[scope]
    check(len(v)==n,'family size '+str(n))
    ref=multipletests(v.p_permutation,method='holm')[1]
    verify('Holm',v['holm'+str(n)],ref,1e-13)
def all_holm(a,b,c,m,f):
    for g in GN[:5]:
        correct(a,a.network_group==g,16)
        for e in END:
            correct(m,(m.network_group==g)&(m.endpoint==e),16)
        if g in ['GLOBAL','Specific']:
            correct(m,(m.network_group==g)&m.endpoint.isin(END[:2]),32)
            correct(m,m.network_group==g,80)
    for g in MAIN:
        correct(f,f.network_group==g,16)
    for grp in [GN[:3],GN[5:]]:
        correct(a,a.network_group.isin(grp),48)
    correct(m,m.network_group.isin(GN[:3]),240)
    correct(f,f.n==25,64)
    for fr,s in [(b,1),(c,5)]:
        for g in GN[:5]:
            correct(fr,(fr.network_group==g)&(fr.feature!='A'),3*s)
        correct(fr,fr.feature=='A',s)
        correct(fr,fr.network_group.isin(GN[:3]),9*s)

def main():
    start=time.perf_counter()
    lockcheck()
    a,b,c,m,f=[read(OUT/(s+'.csv')) for s in ['Network_PhiID_Paired_ON_OFF','Network_Conditional_MI',
        'Network_Conditional_MI_Motor','Network_PhiID_Motor_Association','Network_PhiID_S3S2_Association']]
    check([len(x) for x in (a,b,c,m,f)]==[128,16,80,400,64],'all planned rows')
    all_holm(a,b,c,m,f)
    stats_pair=pd.concat([a,b],ignore_index=True)
    stats_corr=pd.concat([m,f,c],ignore_index=True)
    check((stats_corr.n==25).all() and (stats_pair.n==25).all(),'sample size')
    values={}
    clinical=read(CLIN).sort_values('patient_id')
    patients=clinical.patient_id.tolist()
    for typ in ['phi','cmi']:
        z=read(P/('network_'+typ+'_patient_delta.csv'))
        for (g,h),fr in z.groupby(['network_group','feature']):
            fr=fr.set_index('subject').loc[patients]
            verify('long_deltas',fr.ON-fr.OFF,fr.delta)
            values[typ,g,h]=fr[['OFF','ON']].to_numpy()
    keys=[(r.measure,r.network_group,r.feature) for r in stats_pair.itertuples()]
    x=np.stack([values[k] for k in keys],-1)
    d=x[:,1]-x[:,0]
    sc=read(OLD/'scan_transitions.csv')
    u=sc[sc.edge=='S3→S2'].set_index('scan')
    fx=(u.W/u.N)
    df=fx.loc[clinical.on_scan_id].values-fx.loc[clinical.off_scan_id].values
    y=np.column_stack([clinical[e+'_improvement'].values for e in END]+[df])
    check(np.isfinite(d).all() and np.isfinite(y).all(),'finite deltas')
    verify('mean_OFF',x[:,0].mean(0),stats_pair.mean_OFF)
    verify('mean_ON',x[:,1].mean(0),stats_pair.mean_ON)
    verify('mean_delta',d.mean(0),stats_pair.mean_delta)
    verify('sd_delta',d.std(0,ddof=1),stats_pair.sd_delta)
    verify('direction',np.stack([(d>0).sum(0),(d<0).sum(0),(d==0).sum(0)],-1),stats_pair[['positive_delta_n','negative_delta_n','zero_delta_n']])
    test=stats.ttest_rel(x[:,1],x[:,0],axis=0)
    verify('t',test.statistic,stats_pair.t_statistic)
    verify('t_p',test.pvalue,stats_pair.p_paired_t)
    verify('dz',test.statistic/5,stats_pair.Cohen_dz)
    verify('historical_global',a[a.network_group=='GLOBAL'][['mean_delta','sd_delta']],read(SRC/'atom_means.csv')[['mean_delta','sd_delta']])
    i=np.array([keys.index((r.measure,r.network_group,r.feature)) for r in stats_corr.itertuples()])
    j=np.array([(END+['delta_F32']).index(r.endpoint) for r in stats_corr.itertuples()])
    use,rev=np.unique(i,return_inverse=True)
    z=d[:,use]
    def both(z,y):
        cor=stats.spearmanr(z,y,axis=0).statistic
        return cor[rev,z.shape[1]+j]
    rho=both(z,y)
    verify('spearman',rho,stats_corr.rho,1e-12)
    one=np.array([both(np.delete(z,k,0),np.delete(y,k,0)) for k in range(25)])
    verify('rho_loo',one.min(0),stats_corr.loo_rho_min)
    verify('rho_loo',one.max(0),stats_corr.loo_rho_max)
    verify('rho_sign',(np.sign(one)==np.sign(rho)).mean(0),stats_corr.loo_sign_agreement)
    v=(d.sum(0)-d)/24
    verify('mean_loo',v.min(0),stats_pair.loo_delta_min)
    verify('mean_loo',v.max(0),stats_pair.loo_delta_max)
    flip=np.random.default_rng(SEED)
    perm=np.random.default_rng(SEED)
    p_count=np.zeros(len(keys),np.int64)
    r_count=np.zeros((len(use),6),np.int64)
    rz=stats.rankdata(z,axis=0)-13
    ry=stats.rankdata(y,axis=0)-13
    observed=np.abs(rz.T@ry)
    denom=np.sqrt((rz**2).sum(0)[:,None]*(ry**2).sum(0))
    # For given sum of squares, |t| and |signed sum| have identical order.
    for start_ix in range(0,CFG['permutations'],2500):
        size=min(2500,CFG['permutations']-start_ix)
        draw=flip.integers(0,2,(size,25))
        cnt=abs(2.*(draw@d)-d.sum(0))
        p_count+=(cnt >= abs(d.sum(0))-1e-12*d.std(0,ddof=1)*5).sum(0)
        order=np.argsort(perm.random((size,25)),axis=1)
        for k in range(6):
            null=abs(ry[:,k][order]@rz)
            r_count[:,k]+=(null>=observed[:,k]-1e-12*denom[:,k]).sum(0)
    verify('permutation_t',(1+p_count)/(1+CFG['permutations']),stats_pair.p_permutation,1e-14)
    verify('permutation_rho',(1+r_count[rev,j])/(1+CFG['permutations']),stats_corr.p_permutation,1e-14)
    # Independent bootstrap via empirical rank CDF at each observation, retaining tied ranks.
    B=CFG['bootstrap']
    pick=np.random.default_rng(SEED).integers(25,size=(B,25))
    weights=np.zeros((B,25))
    np.add.at(weights,(np.arange(B)[:,None],pick),1)
    boot_mean=weights@d/25
    verify('mean_CI',np.percentile(boot_mean,[2.5,97.5],axis=0).T,stats_pair[['CI95_lower','CI95_upper']])
    dz=boot_mean/np.sqrt((weights@(d*d)-25*boot_mean**2)/24)
    verify('dz_CI',np.percentile(dz,[2.5,97.5],axis=0).T,stats_pair[['dz_CI_lower','dz_CI_upper']])
    def ranks(data):
        distance=np.sign(data[:,None,:]-data[None,:,:])
        score=(weights@distance.reshape(25,-1)).reshape(B,25,-1)
        score*=np.sqrt(weights)[:,:,None]
        return score/np.linalg.norm(score,axis=1,keepdims=True)
    score_y=ranks(y)
    batches=[]
    for k in range(0,z.shape[1],10):
        batches.append(ranks(z[:,k:k+10]).transpose(0,2,1)@score_y)
    rhos=np.concatenate(batches,axis=1)[:,rev,j]
    verify('invalid_resamples',np.isnan(rhos).sum(0),stats_corr.bootstrap_invalid)
    verify('rho_CI',np.nanpercentile(rhos,[2.5,97.5],axis=0).T,stats_corr[['CI95_lower','CI95_upper']])
    # Check direct patient/region contrasts against spatial output and direct draws.
    table=read(OUT/'Network_Spatial_Reference.csv')
    space=np.load(P/'spatial.npz')
    verify('spatial_observed',space['actual'].ravel(),table.observed)
    for k,h in enumerate(AT):
        verify('reference_effect',space['actual'][k,:2],a[(a.network_group=='Specific')&(a.feature==h)][['mean_delta','Cohen_dz']].iloc[0])
        verify('reference_motor',space['actual'][k,2:],m[(m.network_group=='Specific')&(m.feature==h)&m.endpoint.isin(END[:2])].set_index('endpoint').loc[END[:2]].rho)
    cols=read(OUT/'Motor_ROI_Pair_Mapping.csv')
    raw=np.load(P/'analysis.npz')['atoms']
    check(len(np.unique(space['regions'],axis=0))==10000,'unique draws')
    for k in [1,36,554,1908,2743,3810,7362,9128]:
        mask=np.isin(cols.index_a,space['regions'][k]).astype(int)+np.isin(cols.index_b,space['regions'][k])
        bal=raw[:,:,mask==2].mean(2)-raw[:,:,mask==0].mean(2)
        dd=bal[:,1]-bal[:,0]
        rr=stats.spearmanr(dd,y[:,:2],axis=0).statistic[:16,-2:]
        verify('reference_direct',np.column_stack([dd.mean(0),dd.mean(0)/dd.std(0,ddof=1),rr]),space['ref'][k])
    qc=get(P/'audit.json')
    qc.update(status='verified',spatial=get(P/'spatial_checks.json'),permutation_count=CFG['permutations'],
              bootstrap_count=B,bootstrap_invalid=int(stats_corr.bootstrap_invalid.sum()),constant_tests=int(stats_corr.rho.isna().sum()),
              verified_paired=len(stats_pair),verified_associations=len(stats_corr),replicated_original_tests=32,
              inference_max_error=diff,rank=read(OUT/'Network_Atom_Rank.csv').set_index('network_group')['rank'].to_dict(),
              families=CFG['families'],seed=SEED)
    js(qc,OUT/'Network_QC.json')
    print('Validated',len(stats_pair),len(stats_corr),'Max discrepancies',diff)
    stage('validate',start)
if __name__=='__main__':
    with threadpool_limits(limits=1):
        main()
