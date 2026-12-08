from common import *
import gzip, platform, subprocess
import numpy as np, pandas as pd, scipy, sklearn, hmmlearn
from features import orient, segments
from threadpoolctl import threadpool_limits
threadpool_limits(1)
PRIVATE.mkdir(exist_ok=True)
manifest=ROOT/'data_manifest'
idx=pd.read_csv(G1/'private/Scan_Index.csv',dtype={'subject':str})
assert idx.condition.value_counts().to_dict()=={'HC':15,'ON':25,'OFF':25} and idx.scan_id.is_unique
axis=np.load(G1/'private/roi_axis.npz')['roi_names']
order=pd.read_csv(WS/'WEiDA_Independent_20261207/AAL78_Order.csv')
np.testing.assert_array_equal(axis,order.roi)
arch=json.loads((MAT/'private/Input_Provenance.json').read_text())
fdfile=WS/'V100脑深部刺激WEiDA复现_20261118/代码与辅助/两套预处理对照/105处理阶段实时核验.json.gz'
assert digest(fdfile)==arch['fd_evidence']
clock_file=WS/'WEiDA_STN25_HC15_K4_20261117/input_manifest.csv'
assert digest(clock_file)==arch['roi_clock_manifest']
with gzip.open(fdfile,'rt',encoding='utf8') as f:
    fd={r['label']:r['confounds']['motion_fd'] for r in json.load(f)['scans'] if r.get('confounds')}
clinical=BEH/'round6_senior105_window/private/behavior/clinical_pairs.csv'
assert digest(clinical)==arch['clinical']
scores=pd.read_csv(clinical,dtype={'patient_id':str}).set_index('patient_id',verify_integrity=True)
timing_file=BEH/'private/round4/audit/Clinical_Scan_Visit_Matching.csv'
timing=pd.read_csv(timing_file,dtype={'patient_id':str}).set_index('patient_id',verify_integrity=True)
for side in ('ON','OFF'):
    identities=idx[idx.condition==side].set_index('subject',verify_integrity=True).scan_id
    assert set(identities.index)==set(scores.index)==set(timing.index)
    np.testing.assert_array_equal(identities.loc[scores.index].str.lower(),scores[side.lower()+'_scan_id'].str.lower())
    np.testing.assert_array_equal(identities.loc[timing.index].str.lower(),timing[side+'_scan_id'].str.lower())
for end in ['total','rigidity','tremor','bradykinesia','gait_balance']:
    np.testing.assert_allclose(scores[end+'_off']-scores[end+'_on'],scores[end+'_improvement'])
idx.to_csv(manifest/'scans.csv',index=False)
order.to_csv(manifest/'roi.csv',index=False)
hashes={str(p):digest(p) for p in [fdfile,clock_file,clinical,timing_file,G1/'private/Scan_Index.csv',G1/'private/roi_axis.npz',MAT/'private/Input_Provenance.json',WS/'WEiDA_Independent_20261207/AAL78_Order.csv']}
features={k:[] for k in ['aligned','raw','alternate']}
summ=[]; audit=[]; values=[]; gaps=[]
for r in idx.itertuples():
    phasepath=G1/'private/phases'/f'{r.scan_id}.npy'
    matpath=MAT/'private/matrices'/f'{r.scan_id}.npz'
    hashes[str(phasepath)]=digest(phasepath)
    assert hashes[str(phasepath)]==arch['records'][r.scan_id]['phase']
    hashes[str(matpath)]=digest(matpath)
    phase=np.load(phasepath)
    physical=np.isfinite(phase).all(1)
    assert phase.shape==(210,78) and phase.dtype==np.float64
    assert physical.sum()==r.physical_frames and np.flatnonzero(physical)[0]+1==r.source_first_tr
    motion=np.array(fd[r.scan_id],float)
    keep=np.ones(210,bool)
    for i in np.flatnonzero(motion>.5): keep[max(0,i-1):i+3]=False
    valid=physical & keep
    with np.load(matpath) as m:
        np.testing.assert_array_equal(m['original_tr'],np.flatnonzero(valid)+1)
        np.testing.assert_array_equal(m['physical'],physical)
        np.testing.assert_array_equal(m['valid'],valid)
        frozen=m['C']
    assert valid.sum()==r.valid_frames
    theta=phase[valid]
    c=np.cos(theta[:,:,None]-theta[:,None,:])
    error=np.max(abs(c-frozen))
    corr=np.max(abs(c-(np.cos(theta)[:,:,None]*np.cos(theta)[:,None,:]+np.sin(theta)[:,:,None]*np.sin(theta)[:,None,:])))
    sym=np.max(abs(c-c.swapaxes(1,2))); diag=np.max(abs(np.diagonal(c,axis1=1,axis2=2)-1))
    assert max(error,corr,sym,diag)<1e-12 and c.min()>=-1 and c.max()<=1
    eig,vec=np.linalg.eigh(c)
    eig=eig[:,::-1]; top=vec[:,:,-1:-3:-1]
    rank=np.max(abs(eig[:,2:])/eig[:,:1])
    assert rank<1e-12
    raw=np.full((210,78,2),np.nan); raw[valid]=top
    aligned=orient(raw,valid,0); alt=orient(raw,valid,1)
    weights=eig[:,:2]/eig[:,:2].sum(1)[:,None]
    for key,v in zip(features,(aligned,raw,alt)):
        arr=np.full((210,78),np.nan)
        arr[valid]=(v[valid]*weights[:,None,:]).sum(2); features[key].append(arr)
    rel=(eig[:,0]-eig[:,1])/eig[:,0]
    trs=np.flatnonzero(valid)
    for j,t in enumerate(trs):
        values.append([r.scan_id,t+1,*eig[j]])
        gaps.append([r.scan_id,t+1,eig[j,0]-eig[j,1],rel[j],rel[j]<.05])
        flip=(aligned[t]*raw[t]).sum(0)<0
        adjacent=t>0 and valid[t-1]
        overlap=raw[t-1].T@raw[t] if adjacent else np.full((2,2),np.nan)
        swap=adjacent and abs(overlap[0,1])+abs(overlap[1,0])>sum(abs(np.diag(overlap)))
        sub=np.linalg.svd(overlap,compute_uv=False).min() if adjacent else np.nan
        audit.append([r.scan_id,t+1,*flip,adjacent,*overlap.ravel(),swap,sub])
    dest=PRIVATE/'scans'/r.scan_id;dest.mkdir(parents=True,exist_ok=True)
    np.savez(dest/'vectors.npz',raw=raw,aligned=aligned,alternate=alt,physical=physical,fd_keep=keep,valid=valid,fd=motion)
    np.save(dest/'WEiDA_Features.npy',features['aligned'][-1])
    summ.append([r.scan_id,r.condition,int(physical.sum()),int((physical&~keep).sum()),int(valid.sum()),int((rel<.05).sum()),error,corr,sym,diag,rank])
assert sum(s[4] for s in summ)==11900
for key,rows in features.items(): np.save(PRIVATE/(key+'.npy'),rows)
pd.DataFrame(values,columns=['scan_id','tr']+[f'lambda{i+1}' for i in range(78)]).to_csv(PRIVATE/'Eigenvalues.csv',index=False)
pd.DataFrame(gaps,columns=['scan_id','tr','gap','relative','near']).to_csv(PRIVATE/'Eigengap.csv',index=False)
pd.DataFrame(audit,columns=['scan_id','tr','flip1','flip2','adjacent','dot11','dot12','dot21','dot22','swap_candidate','min_subspace_cosine']).to_csv(PRIVATE/'Eigenvector_Sign_Audit.csv',index=False)
df=pd.DataFrame(summ,columns=['scan_id','condition','physical','fd_removed','valid','near','matrix_error','rank2_identity_error','sym_error','diag_error','tail_ratio'])
df.to_csv(manifest/'Matrix_Audit.csv',index=False)
savejson(manifest/'input_hashes.json',hashes)
summary={'scans':65,'patients':25,'valid':11900,'near':int(df.near.sum()),'max_matrix_error':float(df.matrix_error.max()),'max_tail_ratio':float(df.tail_ratio.max()),'physical':int(df.physical.sum()),'fd_removed':int(df.fd_removed.sum()),'roi_order_sha256':digest(manifest/'roi.csv'),'hc':15,'on':25,'off':25}
savejson(manifest/'Public_Audit.json',summary)
from importlib.metadata import version
env=dict(python=sys.version,platform=platform.platform(),numpy=np.__version__,scipy=scipy.__version__,sklearn=sklearn.__version__,hmmlearn=hmmlearn.__version__,pandas=pd.__version__)
env.update({name:version(name) for name in ('matplotlib','statsmodels','threadpoolctl','Pillow')})
env['checkout_revision_at_prepare']=subprocess.check_output(['git','-c','safe.directory='+ROOT.parent.as_posix(),'rev-parse','HEAD'],cwd=ROOT).decode().strip()
savejson(ROOT/'logs/Environment.json',env)
print(summary)
