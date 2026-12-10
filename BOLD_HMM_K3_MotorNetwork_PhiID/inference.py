"""Patient-level tests. The permutation index and sign vectors are shared across features."""
from shared import *
from scipy.stats import rankdata,t as tdist
from threadpoolctl import threadpool_limits
NPERM=CFG['permutations']
NBOOT=CFG['bootstrap']

def rankz(x,ax=0):
    r=rankdata(x,axis=ax,method='average')
    r-=r.mean(axis=ax,keepdims=True)
    norm=np.sqrt((r*r).sum(axis=ax,keepdims=True))
    return np.divide(r,norm,out=np.full_like(r,np.nan),where=norm!=0)

def holm(p):
    p=np.array(p,float)
    v=np.where(np.isfinite(p),p,1.)
    idx=np.argsort(v,kind='stable')
    out=np.empty_like(p)
    out[idx]=np.minimum(1,np.maximum.accumulate(v[idx]*np.arange(len(p),0,-1)))
    return np.where(np.isfinite(p),out,np.nan)

def adjust(t,mask,size,field=None,p='p_permutation'):
    v=t.loc[mask,p]
    check(len(v)==size,f'family of {len(v)} instead of {size}')
    t.loc[mask,field or 'holm'+str(size)]=holm(v)

def perm_spearman(x,y,B=NPERM,seed=SEED):
    rx=rankz(x)
    ry=rankz(y)
    rho=rx.T@ry
    # A nonzero centred midrank dot product has magnitude >= 1/4.
    # A zero product after normalization can pick up round-off of order 1e-17.
    rho[np.abs(rho)<1e-14]=0.
    hits=np.zeros(rho.shape,np.int64)
    n=len(x)
    gen=np.random.default_rng(seed)
    for start in range(0,B,4096):
        m=min(4096,B-start)
        order=gen.random((m,n)).argsort(axis=1)
        null=(ry[order].transpose(0,2,1).reshape(-1,n)@rx).reshape(m,y.shape[1],-1)
        hits+=(np.abs(null)>=np.abs(rho.T)-1e-12).sum(0).T
    return rho,np.where(np.isfinite(rho),(hits+1)/(B+1),np.nan)

def tvalue(s,ss,n):
    with np.errstate(invalid='ignore',divide='ignore'):
        return s*np.sqrt(n-1)/np.sqrt(np.maximum(n*ss-s*s,0))

def sign_test(x):
    n=len(x)
    gen=np.random.default_rng(SEED)
    square=(x*x).sum(0)
    t=tvalue(x.sum(0),square,n)
    t[np.ptp(x,axis=0)==0]=np.nan
    hits=np.zeros(x.shape[1],np.int64)
    for start in range(0,NPERM,4096):
        sign=gen.integers(0,2,(min(NPERM-start,4096),n),dtype=np.int64)*2-1
        stat=tvalue(sign@x,square,n)
        hits+=(np.abs(stat)>=np.abs(t)-1e-12).sum(0)
    return t,np.where(np.isfinite(t),(hits+1)/(NPERM+1),np.nan)

def ci(x):
    return np.nanpercentile(x,[2.5,97.5],axis=0)
def ratio(x,y):
    return np.divide(x,y,out=np.full_like(x,np.nan),where=y!=0)
def loo_rows(n):
    return np.array([np.delete(np.arange(n),i) for i in range(n)])
def paired(x,keys,boot):
    off,on=x[:,0],x[:,1]
    d=on-off
    n=len(d)
    means=d.mean(0)
    sd=d.std(0,ddof=1)
    t,p=sign_test(d)
    dz=ratio(means,sd)
    np.testing.assert_allclose(dz*np.sqrt(n),t,atol=1e-12)
    lo=d[loo_rows(n)]
    lm=lo.mean(1)
    ldz=ratio(lm,lo.std(1,ddof=1))
    bm=np.empty((NBOOT,d.shape[1]))
    bs=np.empty_like(bm)
    for a in range(0,NBOOT,250):
        z=d[boot[a:a+250]]
        bm[a:a+len(z)]=z.mean(1)
        bs[a:a+len(z)]=z.std(1,ddof=1)
    blo,bhi=ci(bm)
    zl,zh=ci(ratio(bm,bs))
    frame=pd.DataFrame(keys,columns=['measure','network_group','feature'])
    return frame.assign(n=n,mean_OFF=off.mean(0),mean_ON=on.mean(0),median_OFF=np.median(off,axis=0),
        median_ON=np.median(on,axis=0),mean_delta=means,median_delta=np.median(d,axis=0),sd_delta=sd,
        Cohen_dz=dz,t_statistic=t,p_paired_t=2*tdist.sf(abs(t),n-1),p_permutation=p,
        CI95_lower=blo,CI95_upper=bhi,dz_CI_lower=zl,dz_CI_upper=zh,
        positive_delta_n=(d>0).sum(0),negative_delta_n=(d<0).sum(0),zero_delta_n=(d==0).sum(0),
        loo_delta_min=lm.min(0),loo_delta_max=lm.max(0),loo_dz_min=np.nanmin(ldz,0),loo_dz_max=np.nanmax(ldz,0),
        loo_sign_agreement=(np.sign(lm)==np.sign(means)).mean(0),bootstrap_invalid_dz=(bs==0).sum(0),
        bootstrap_issue=np.where((bs==0).any(0),'constant_resample',''),reason=np.where(np.ptp(d,axis=0)==0,'constant_delta',''))

def assoc(d,keys,y,boot):
    rho,p=perm_spearman(d,y)
    def resample(ix):
        v=rankz(d[ix],1).transpose(0,2,1)@rankz(y[ix],1)
        v[np.abs(v)<1e-14]=0.
        return v
    loo=resample(loo_rows(len(d)))
    values=np.concatenate([resample(boot[a:a+200]) for a in range(0,len(boot),200)])
    lower,upper=ci(values)
    invalid=(~np.isfinite(values)).sum(0)
    rows=[]
    for i,(typ,g,f) in enumerate(keys):
        for j,e in enumerate(END+['delta_F32']):
            if e=='delta_F32' and (typ!='phi' or g not in MAIN):
                continue
            lv=loo[:,i,j]
            lv=lv[np.isfinite(lv)]
            why='constant_feature' if np.ptp(d[:,i])==0 else 'constant_endpoint' if np.ptp(y[:,j])==0 else ''
            rows.append(dict(measure=typ,network_group=g,feature=f,endpoint=e,n=len(y),
                    rho=rho[i,j],p_permutation=p[i,j],CI95_lower=lower[i,j],CI95_upper=upper[i,j],
                    loo_rho_min=lv.min() if len(lv) else np.nan,loo_rho_max=lv.max() if len(lv) else np.nan,
                    loo_valid=len(lv),loo_sign_agreement=np.mean(np.sign(lv)==np.sign(rho[i,j])) if len(lv) else np.nan,
                    bootstrap_valid=NBOOT-invalid[i,j],bootstrap_invalid=invalid[i,j],
                    bootstrap_issue='constant_feature_or_endpoint_within_resample' if invalid[i,j] else '',reason=why))
    return pd.DataFrame(rows)

def families(p,a):
    q=p[p.measure=='phi'].copy()
    ng=q.network_group
    for g in GN[:5]:
        adjust(q,ng==g,16)
    adjust(q,ng.isin(GN[:3]),48)
    adjust(q,ng.isin(GN[5:]),48)
    q['family']=ng.map({**dict.fromkeys(GN[:3],'network'),**dict.fromkeys(GN[5:],'supplemental'),'Specific':'primary','GLOBAL':'reference'})
    csv(q,OUT/'Network_PhiID_Paired_ON_OFF.csv')
    csv(q[ng.isin(GN[4:])],OUT/'Network_PhiID_Specificity.csv')
    b=p[p.measure=='cmi'].copy()
    z=a[a.measure=='cmi'].copy()
    for frame,scale in [(b,1),(z,5)]:
        is_a=frame.feature=='A'
        adjust(frame,is_a,scale)
        for g in GN[:5]:
            adjust(frame,(~is_a)&(frame.network_group==g),3*scale)
        adjust(frame,frame.network_group.isin(GN[:3]),9*scale)
    csv(b,OUT/'Network_Conditional_MI.csv')
    csv(z,OUT/'Network_Conditional_MI_Motor.csv')
    m=a[(a.measure=='phi') & (a.endpoint!='delta_F32')].copy()
    tr=a[a.endpoint=='delta_F32'].copy()
    for g in GN[:5]:
        sel=m.network_group==g
        for e in END:
            adjust(m,sel & (m.endpoint==e),16)
        if g in ['GLOBAL','Specific']:
            adjust(m,sel & m.endpoint.isin(END[:2]),32)
            adjust(m,sel,80)
        else:
            adjust(tr,tr.network_group==g,16)
    # Specific is also part of the 64 F32 tests.
    adjust(tr,tr.network_group=='Specific',16)
    adjust(tr,tr.index==tr.index,64)
    adjust(m,m.network_group.isin(GN[:3]),240)
    m['family']=np.select([(m.network_group=='Specific')&m.endpoint.isin(END[:2]),m.network_group=='Specific',
          (m.network_group=='GLOBAL')&m.endpoint.isin(END[:2]),m.network_group=='GLOBAL'],
          ['Specific_primary','Specific_expanded','GLOBAL_repeat','GLOBAL_exploratory'],'networks_exploratory')
    csv(m,OUT/'Network_PhiID_Motor_Association.csv')
    csv(tr,OUT/'Network_PhiID_S3S2_Association.csv')
    print('Holm findings',[(k,int((t[k]<.05).sum())) for t in [q,m,tr,b,z] for k in t if k.startswith('holm')])
    return m

def historical(data,m):
    ref=read(SRC/'phi_motor_32.csv')
    hist=yaml.safe_load((BASE/'config.yaml').read_text(encoding='utf-8'))['statistics']
    r,p=perm_spearman(data['old'],data['scores'][:,:2],hist['permutations'],hist['seed'])
    cmp=pd.DataFrame([dict(feature=f,endpoint=e,rho_reproduced=r[i,j],p_reproduced=p[i,j],
                       h16_reproduced=holm(p[:,j])[i],h32_reproduced=holm(p.ravel())[2*i+j])
                       for i,f in enumerate(AT) for j,e in enumerate(END[:2])])
    for name in ['rho','p_perm','holm16','holm32']:
        ref.rename(columns={name:name+'_historical'},inplace=True)
    both=ref.merge(cmp,on=['feature','endpoint'],validate='one_to_one').merge(m[m.network_group=='GLOBAL'],on=['feature','endpoint'],validate='one_to_one',suffixes=('_old','_new'))
    check(len(both)==32,'old results')
    for orig,new in [('rho','rho_reproduced'),('p_perm','p_reproduced'),('holm16','h16_reproduced'),('holm32','h32_reproduced'),('rho','rho')]:
        np.testing.assert_allclose(both[orig+'_historical'],both[new],atol=1e-12,rtol=0)
    csv(both,OUT/'Global_Historical_Replication.csv')

def dependencies(x):
    rows=[]; pairs=[]; ranks=[]
    for k,g in enumerate(GN):
        a=x[:,k,:]
        sv=np.linalg.svd(a,compute_uv=False)
        ranks.append(dict(network_group=g,rank=int((sv>1e-10).sum()),centered_rank=int(np.linalg.matrix_rank(a-a.mean(0),tol=1e-10)),
                          tol=1e-10,smallest_singular_value=sv[-1],largest_singular_value=sv[0]))
        r=np.corrcoef(a.T)
        s=rankz(a).T@rankz(a)
        for i,j in np.ndindex(16,16):
            plus=np.max(abs(a[:,i]-a[:,j]))
            minus=np.max(abs(a[:,i]+a[:,j]))
            rel='same' if plus<=1e-10 else 'opposite' if minus<=1e-10 else 'distinct'
            row=dict(network_group=g,feature_a=AT[i],feature_b=AT[j],pearson=r[i,j],spearman=s[i,j],relation=rel,
                     max_difference=plus,max_sum=minus,rank=ranks[-1]['rank'])
            rows.append(row)
            if i<j and rel!='distinct':
                pairs.append(row)
    csv(rows,OUT/'Network_Atom_Dependence.csv')
    csv(pd.DataFrame(pairs,columns=rows[0].keys()),OUT/'Network_Atom_Identities.csv')
    csv(ranks,OUT/'Network_Atom_Rank.csv')
    print('Δ ranks',[r['rank'] for r in ranks],'identities',len(pairs))

def main():
    start=time.perf_counter()
    data=np.load(P/'analysis.npz')
    h=data['net'][...,9:]
    cm=data['cm']
    keys=[]
    values=[]
    for k,g in enumerate(GN):
        for i,f in enumerate(AT):
            keys.append(('phi',g,f))
            values.append(h[:,:,k,i])
        if k<5:
            for i,f in enumerate('ABCD'):
                if i or g=='GLOBAL':
                    keys.append(('cmi',g,f))
                    values.append(cm[:,:,k,i])
    values=np.stack(values,axis=-1)
    boot=np.random.default_rng(SEED).integers(0,25,size=(NBOOT,25))
    y=np.column_stack([data['scores'],data['f32']])
    check(np.isfinite(values).all() and np.isfinite(y).all(),'complete patient data')
    paired_table=paired(values,keys,boot)
    keep=np.array([g in GN[:5] for _,g,_ in keys])
    corr=assoc((values[:,1]-values[:,0])[:,keep],[k for k,b in zip(keys,keep) if b],y,boot)
    m=families(paired_table,corr)
    historical(data,m)
    dependencies(h[:,1]-h[:,0])
    stage('inference',start)
if __name__=='__main__':
    with threadpool_limits(limits=1):
        main()
