from common import *
import numpy as np,pandas as pd
import subprocess
from fit import SCENARIOS
from outcomes import selected
from PIL import Image
from scipy.stats import false_discovery_control
from threadpoolctl import threadpool_limits
threadpool_limits(2)

def verify():
    hashes=json.loads((ROOT/'data_manifest/input_hashes.json').read_text(encoding='utf8'))
    for file,value in hashes.items(): assert digest(Path(file))==value,file
    audit=pd.read_csv(ROOT/'data_manifest/Matrix_Audit.csv')
    scores=BEH/'results/Score_Item_Dictionary.json'
    resources=[scores,WS/'WEiDA_Independent_20261207/AAL1ctx_MNI.csv',OLD/'BOLD_Phase_LEiDA_Original_WEiDA_Statistics/scripts/analysis.py',OLD/'BOLD_Phase_LEiDA_Transition_Motor/scripts/transition_statistics.py',OLD/'BOLD_Phase_LEiDA_Transition_Motor/configs/protocol.json',MAT/'configs/protocol.json',G1/'results/Run_Manifest.json']
    savejson(ROOT/'data_manifest/auxiliary_hashes.json',{str(p):digest(p) for p in resources})
    max_ref=0.
    for scan in audit.scan_id:
        th=np.load(G1/'private/phases'/f'{scan}.npy')
        with np.load(PRIVATE/'scans'/scan/'vectors.npz') as d:
            th=th[d['valid']]
        a=th-th[:,0:1]; b=th-th[:,1:2]
        max_ref=max(max_ref,float(np.max(abs(np.cos(a[:,:,None]-a[:,None,:])-np.cos(b[:,:,None]-b[:,None,:])))))
    assert max_ref<1e-12
    checks=[]
    for tag,(variant,rad,k) in SCENARIOS.items():
        folder=PRIVATE/'fits'/tag
        starts=pd.read_csv(folder/'starts.csv')
        assert len(starts)==10 and starts.seed.tolist()==CONFIG['seeds']
        match=pd.read_csv(folder/'matches.csv')
        assert len(match)==45*k
        if not starts.eligible.any():
            assert not (folder/'selected.json').exists();continue
        model,data=selected(tag)
        off=data['mapping']; lens=data['lengths']; n=len(off);d=78*(2*rad+1)
        assert data['x'].shape==(n,d) and np.array_equal(data['raw'].shape,(n,d))
        fresh=np.load(PRIVATE/(variant+'.npy'))
        derived=fresh[off[:,0,None],off[:,1,None]+np.arange(-rad,rad+1)].reshape(n,d)
        np.testing.assert_allclose(data['raw'],derived,atol=1e-13,rtol=0)
        np.testing.assert_allclose(data['x'],(derived-data['mean'])/data['sd'],atol=1e-12,rtol=0)
        np.testing.assert_allclose(data['x'].mean(0),0,atol=1e-11)
        np.testing.assert_allclose(data['x'].std(0),1,atol=1e-11)
        split=np.r_[False,(np.diff(off[:,0])!=0)|(np.diff(off[:,1])!=1)]
        np.testing.assert_array_equal(np.where(split)[0],np.cumsum(lens)[:-1])
        assert len(set(off[:,0]))==65
        assert (model['fo']>=.01).all() and np.isfinite(model['cov']).all()
        np.linalg.cholesky(model['cov'])
        dest=OUT/('main' if tag=='main' else 'sensitivity/'+tag)
        groups=pd.read_csv(dest/'Group_Statistics.csv')
        assert len(groups)==2*(2*k+2*k*k)
        for _,part in groups.groupby(['metric','contrast']):
            p=part.raw_p.fillna(1).to_numpy()
            valid=part.raw_p.notna()
            np.testing.assert_allclose(part.q[valid],false_discovery_control(p)[valid],atol=1e-10)
        clinical=pd.read_csv(dest/'Motor_Spearman.csv')
        assert len(clinical)==2*5*k*k and clinical.n.max()<=25
        for _,part in clinical.groupby(['decoder','endpoint']):
            valid=part.p.notna()
            np.testing.assert_allclose(part.q_edges[valid],false_discovery_control(part.p.fillna(1))[valid],atol=1e-10)
        edges=pd.read_csv(PRIVATE/'decoded'/tag/'Scan_Transitions.csv')
        assert len(edges)==65*k*k and edges.hard_n.sum()==n-len(lens)
        for i,row in enumerate(audit.itertuples()):
            with np.load(PRIVATE/'decoded'/tag/f'{row.scan_id}.npz') as scan:
                np.testing.assert_array_equal(scan['original_tr'],np.arange(1,211))
                assert np.array_equal(scan['valid'],scan['viterbi']>0)
                np.testing.assert_array_equal(scan['valid'],np.isfinite(scan['gamma']).all(1))
                assert scan['soft_P'].shape==(k,k)
                for prefix in ('soft','hard'):
                    P=scan[prefix+'_P']; c=scan[prefix+'_counts'].sum(1)
                    assert np.isnan(P[c==0]).all();np.testing.assert_allclose(P[c>0].sum(1),1,atol=1e-11)
        checks.append(dict(scenario=tag,centers=n,segments=len(lens),adjacent=int(n-len(lens)),eligible=int(starts.eligible.sum()),passed=True))
    for file in [*(ROOT/'figures').glob('*.png'),PRIVATE/'Paired_Changes.png']:
        with Image.open(file) as im:im.verify()
    assert len(list((ROOT/'figures').glob('*.png')))==5
    assert len(list((ROOT/'reports').glob('*.md')))==5
    savejson(OUT/'Verification.json',dict(source_hashes=len(hashes),reference_phase_invariance_max_abs=max_ref,checks=checks))
    # Hash generated outputs as well as the private, non-exportable fit archives.
    files=sorted(p for p in ROOT.rglob('*') if p.is_file() and not any(part in ('.deps','__pycache__') for part in p.parts) and p.name not in ('SHA256.csv','verify.log'))
    pd.DataFrame([(str(p.relative_to(ROOT)),p.stat().st_size,digest(p)) for p in files],columns=['file','bytes','sha256']).to_csv(ROOT/'data_manifest/SHA256.csv',index=False)
    print(OUT/'Verification.json',len(files),'checksummed artifacts')
if __name__=='__main__':verify()
