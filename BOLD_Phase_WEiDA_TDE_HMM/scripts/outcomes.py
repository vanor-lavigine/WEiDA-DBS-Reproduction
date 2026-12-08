from common import *
import numpy as np,pandas as pd
from features import segments
from fit import SCENARIOS
from scipy import stats
from scipy.optimize import linear_sum_assignment
from sklearn.metrics import adjusted_rand_score
from threadpoolctl import threadpool_limits
threadpool_limits(2)
sys.path[:0]=[str(OLD/'BOLD_Phase_LEiDA_Transition_Motor/scripts'),str(OLD/'BOLD_Phase_LEiDA_Original_WEiDA_Statistics/scripts')]
from transition_statistics import group_test,spearman_point
from analysis import adjust
IDX=pd.read_csv(ROOT/'data_manifest/scans.csv',dtype={'subject':str})
ROIS=pd.read_csv(ROOT/'data_manifest/roi.csv').roi.to_numpy()
PROTOCOL=dict(conditions={'ON':25,'OFF':25,'HC':15},normality_alpha=.05,bootstrap_draws=9999)
ENDS=['total','gait_balance','rigidity','tremor','bradykinesia']


def normalize(counts):
    total=counts.sum(1,keepdims=True)
    return np.divide(counts,total,out=np.full_like(counts,np.nan,dtype=float),where=total>0)


def metrics(path,gamma,xi,valid):
    k=gamma.shape[1];hard=np.zeros((k,k),int);soft=np.zeros((k,k))
    dwell=[[] for _ in range(k)]; gap=[[] for _ in range(k)]
    for lo,hi in segments(valid):
        v=path[lo:hi];np.add.at(hard,(v[:-1],v[1:]),1); soft+=xi[lo:hi-1].sum(0)
        for s in range(k):
            runs=list(segments(v==s))
            dwell[s].extend(b-a for a,b in runs)
            gap[s].extend(runs[j+1][0]-runs[j][1] for j in range(len(runs)-1))
    assert round(soft.sum())==hard.sum()
    avg=lambda data:np.mean(data)*2.1 if len(data) else np.nan
    out=[(s+1,gamma[valid,s].mean(),avg(dwell[s]),avg(gap[s]),len(dwell[s])) for s in range(k)]
    return out,soft,hard


def selected(tag):
    base=PRIVATE/'fits'/tag
    chosen=json.loads((base/'selected.json').read_text())
    return np.load(base/f"{chosen['seed']}.npz"),np.load(base/'input.npz')


def extract(tag,phase_maps=True):
    m,inp=selected(tag);mapping=inp['mapping'];k=m['centers'].shape[0]
    g=m['gamma'];xi=m['xi'];path=m['viterbi']; weight=g.sum(0)
    np.testing.assert_allclose(g.sum(1),1,atol=1e-11)
    state=[];edges=[];pc=np.zeros((k,78,78));gl=[];hl=[]
    dest=PRIVATE/'decoded'/tag;dest.mkdir(parents=True,exist_ok=True)
    for i,r in enumerate(IDX.itertuples()):
        active=mapping[:,0]==i; ts=mapping[active,1];valid=np.zeros(210,bool);valid[ts]=True
        pp=np.full(210,-1);pp[ts]=path[active]
        gamma=np.full((210,k),np.nan);gamma[ts]=g[active]
        joints=np.zeros((210,k,k));joints[ts]=xi[active]
        data,soft,hard=metrics(pp,gamma,joints,valid)
        adjacent=valid[:-1]&valid[1:]
        if adjacent.any():
            joint=joints[:-1][adjacent]
            np.testing.assert_allclose(joint.sum(2),gamma[:-1][adjacent],atol=2e-9)
            np.testing.assert_allclose(joint.sum(1),gamma[1:][adjacent],atol=2e-9)
        np.testing.assert_allclose(joints[np.r_[~adjacent,True]],0)
        softp,hardp=normalize(soft),normalize(hard)
        # Memory storage uses 1-based state numbers, 0 for no decoding.
        np.savez(dest/f'{r.scan_id}.npz',original_tr=np.arange(1,211),seconds=np.arange(210)*2.1,valid=valid,gamma=gamma,viterbi=pp+1,xi=joints,soft_counts=soft,hard_counts=hard,soft_P=softp,hard_P=hardp)
        common=dict(scan_id=r.scan_id,subject=r.subject,condition=r.condition)
        switches=(hard.sum()-hard.trace())
        for s,fo,d,it,n in data:
            state.append(dict(**common,state=s,FO=fo,Dwell_s=d,Interval_s=it,visits=n,switches_per_min=60*switches/(hard.sum()*2.1) if hard.sum() else np.nan,centers=len(ts),opportunities=int(hard.sum())))
        for a,b in np.ndindex(k,k):
            edges.append(dict(**common,source=a+1,target=b+1,soft=softp[a,b],hard=hardp[a,b],soft_n=soft[a,b],hard_n=hard[a,b]))
        if phase_maps:
            with np.load(MAT/'private/matrices'/f'{r.scan_id}.npz') as archive:
                ix=np.searchsorted(archive['original_tr'],ts+1)
                np.testing.assert_array_equal(archive['original_tr'][ix],ts+1)
                c=archive['C'][ix].reshape(len(ts),-1);pc+=(g[active].T@c).reshape(k,78,78)
        gl.append(gamma);hl.append(pp)
    if phase_maps:
        pc/=weight[:,None,None]
        np.testing.assert_allclose(np.diagonal(pc,axis1=1,axis2=2),1,atol=1e-10)
        np.save(dest/'phase_maps.npy',pc)
    st=pd.DataFrame(state);ed=pd.DataFrame(edges);st.to_csv(dest/'Scan_Dynamics.csv',index=False);ed.to_csv(dest/'Scan_Transitions.csv',index=False)
    return st,ed,np.array(gl),np.array(hl),pc,m['centers']


def tests(st,ed,folder):
    scores=pd.read_csv(BEH/'round6_senior105_window/private/behavior/clinical_pairs.csv',dtype={'patient_id':str}).set_index('patient_id')
    ids=scores.index
    rng=np.random.default_rng(CONFIG['stats_seed'])
    group=[]
    for col in ['FO','Dwell_s','soft','hard']:
        parts=st.groupby('state') if col in ('FO','Dwell_s') else ed.groupby(['source','target'])
        for key,part in parts:
            name=f'S{key}' if isinstance(key,(int,np.integer)) else f'S{key[0]}-S{key[1]}'
            for contrast in ['ON-OFF','OFF-HC']:
                group.append(dict(metric=col,label=name,**group_test(part,col,contrast,ids,rng,PROTOCOL)))
    tab=pd.DataFrame(group)
    tab['q']=tab.groupby(['metric','contrast']).raw_p.transform(adjust)
    tab.to_csv(folder/'Group_Statistics.csv',index=False)
    clinical=[]
    for (a,b),part in ed.groupby(['source','target']):
        for decoder in ['soft','hard']:
            pair=part.query("condition!='HC'").pivot(index='subject',columns='condition',values=decoder).loc[ids]
            for e in ENDS:
                rho,p,n=spearman_point((pair.ON-pair.OFF).values,scores[e+'_improvement'].values)
                clinical.append(dict(decoder=decoder,source=a,target=b,endpoint=e,n=n,rho=rho,p=p))
    clinical=pd.DataFrame(clinical);clinical['q_edges']=clinical.groupby(['decoder','endpoint']).p.transform(adjust)
    family=ed[['source','target']].drop_duplicates().shape[0]
    clinical['edge_family_size']=family
    clinical['q_bh16']=clinical.q_edges if family==16 else np.nan
    clinical['q_secondary_all_edges']=np.nan
    other=clinical.endpoint.ne('total')
    clinical.loc[other,'q_secondary_all_edges']=clinical[other].groupby('decoder').p.transform(adjust)
    clinical['q_secondary_bh64']=clinical.q_secondary_all_edges if family==16 else np.nan
    clinical.to_csv(folder/'Motor_Spearman.csv',index=False)
    return tab,clinical


def audit_timing():
    path=BEH/'private/round4/audit/Clinical_Scan_Visit_Matching.csv'
    df=pd.read_csv(path,dtype={'patient_id':str});out=pd.DataFrame({'patient_id':df.patient_id})
    for s in ['ON','OFF']:
        days=pd.to_numeric(df[s+'_calendar_date_difference_days'],errors='coerce')
        status=df[s+'_visit_match_status']
        out[s+'_status']=status;out[s+'_day_gap']=days
        out[s+'_date_class']=np.select([days.eq(0)|status.eq('Confirmed same day'),days.notna()&days.ne(0)],['same_day','cross_day'],'unknown')
    out['pair_class']=np.select([out.ON_date_class.eq('same_day')&out.OFF_date_class.eq('same_day'),out.ON_date_class.eq('cross_day')|out.OFF_date_class.eq('cross_day')],['both_same_day','at_least_one_cross_day'],'unconfirmed')
    out.to_csv(PRIVATE/'Clinical_Timing.csv',index=False)
    return out


def run():
    audit_timing();base=None;checks=[]
    for tag in SCENARIOS:
        dest=OUT/('main' if tag=='main' else 'sensitivity/'+tag);dest.mkdir(parents=True,exist_ok=True)
        fits=PRIVATE/'fits'/tag
        for file in ['starts.csv','matches.csv','selected.json']:
            if (fits/file).exists(): (dest/file).write_bytes((fits/file).read_bytes())
        if not (fits/'selected.json').exists():continue
        st,ed,g,v,pc,cent=extract(tag)
        if tag=='main':
            base=g,v,pc,cent
        if base is None: raise RuntimeError('no primary model')
        tests(st,ed,dest)
        np.savez(dest/'State_Spatial.npz',phase=pc,centers=cent,roi=ROIS.astype(str))
        for state in range(len(cent)):
            pd.DataFrame(pc[state],index=ROIS,columns=ROIS).to_csv(dest/f'Phase_State_{state+1}.csv')
        pd.DataFrame(cent.T,index=ROIS,columns=[f'S{i+1}' for i in range(len(cent))]).to_csv(dest/'WEiDA_Centers.csv',index_label='ROI')
        v0=base[1];common=(v0>=0)&(v>=0); k=len(cent)
        g0=base[0][common];g1=g[common]
        r=np.corrcoef(g0.T,g1.T)[:4,4:]
        ai,bi=linear_sum_assignment(-r)
        for a,b in zip(ai,bi):
            tri=np.triu_indices(78,1)
            checks.append(dict(scenario=tag,common=int(common.sum()),main_state=a+1,matched_state=b+1,posterior_r=r[a,b],center_r=np.corrcoef(base[3][a],cent[b])[0,1],phase_edges_r=np.corrcoef(base[2][a][tri],pc[b][tri])[0,1],FO_main=g0[:,a].mean(),FO_other=g1[:,b].mean(),ARI=adjusted_rand_score(v0[common],v[common])))
        print('Analyzed',tag,flush=True)
    pd.DataFrame(checks).to_csv(OUT/'Sensitivity.csv',index=False)

if __name__=='__main__':run()
