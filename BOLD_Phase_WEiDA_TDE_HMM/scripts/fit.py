from common import *
import argparse, traceback, time
import numpy as np,pandas as pd
from threadpoolctl import threadpool_limits
from features import embed
from vb import train,infer,loglik
from scipy.optimize import linear_sum_assignment
threadpool_limits(3)
SCENARIOS={'main':('aligned',1,4),'ref2':('alternate',1,4),'raw':('raw',1,4),'five':('aligned',2,4),'k3':('aligned',1,3),'k5':('aligned',1,5),'no_near':('aligned',1,4)}
five=json.loads((ROOT/'configs/five_point.json').read_text())
assert five['offsets']==list(range(-2,3)) and five['dimensions']==390
SCENARIOS['five']=(five['feature'],max(five['offsets']),five['states'])

def execute(tag):
    pilot=tag=='pilot_identity'
    variant,r,k=SCENARIOS['main' if pilot else tag]; folder=PRIVATE/'fits'/tag; folder.mkdir(parents=True,exist_ok=True)
    f=np.load(PRIVATE/(variant+'.npy'))
    ids=pd.read_csv(ROOT/'data_manifest/scans.csv').scan_id.tolist()
    if tag=='no_near':
        for row in pd.read_csv(PRIVATE/'Eigengap.csv').query('near').itertuples():
            f[ids.index(row.scan_id),row.tr-1]=np.nan
    raw,lengths,mapping=embed(f,r); mean=raw.mean(0);sd=raw.std(0); assert (sd>0).all()
    x=np.ascontiguousarray((raw-mean)/sd)
    np.savez(folder/'input.npz',raw=raw,mean=mean,sd=sd,x=x,lengths=lengths,mapping=mapping)
    rows=[]
    for seed in CONFIG['seeds']:
        start=time.monotonic()
        path=folder/f'{seed}.npz'; receipt=folder/f'{seed}.json'
        if path.exists() and receipt.exists():
            rows.append(json.loads(receipt.read_text()));continue
        try:
            m,h,conv=train(x,lengths,k,seed,CONFIG['max_iter'],CONFIG['convergence_elbo_per_frame'],pooled=not pilot)
            _,g,_,_,v,xi=infer(m,x,lengths,True)
            occ=g.mean(0); count=g.sum(0)
            centers=(g.T@raw[:,78*r:78*(r+1)])/count[:,None]
            cond=np.linalg.cond(m._covars_)
            record=dict(seed=seed,converged=conv,iterations=len(h),elbo=h[-1],free_energy=-h[-1],loglik=loglik(m,x,lengths),min_fo=float(min(occ)),max_condition=float(max(cond)),eligible=bool(conv and min(occ)>=CONFIG['min_fraction'] and np.isfinite(cond).all()),seconds=time.monotonic()-start)
            np.savez(path,history=h,gamma=g,viterbi=v,xi=xi,centers=centers,fo=occ,mean=m.means_posterior_,cov=m._covars_,condition=cond,count=count,kish=count**2/(g*g).sum(0),shrink=m.dof_prior_/m.dof_posterior_,transition=m.transmat_,initial=m.startprob_,alpha=m.transmat_posterior_,alpha_start=m.startprob_posterior_,beta=m.beta_posterior_,nu=m.dof_posterior_,scale=m.scale_posterior_)
        except Exception as e:
            record=dict(seed=seed,eligible=False,error=repr(e))
            (folder/f'{seed}.error').write_text(traceback.format_exc())
        savejson(receipt,record);rows.append(record);print(tag,record,flush=True)
    eligible=[row for row in rows if row['eligible']]
    pd.DataFrame(rows).to_csv(folder/'starts.csv',index=False)
    matches=[]
    from itertools import combinations
    for a,b in combinations([row['seed'] for row in rows if 'error' not in row],2):
        with np.load(folder/f'{a}.npz') as u,np.load(folder/f'{b}.npz') as v:
            cc=np.corrcoef(u['centers'],v['centers'])[:k,k:]
            ai,bi=linear_sum_assignment(-cc)
            gp=np.corrcoef(u['gamma'].T,v['gamma'].T)[:k,k:]
            for i,j in zip(ai,bi):
                matches.append([a,b,i,j,cc[i,j],gp[i,j],u['fo'][i],v['fo'][j]])
    table=pd.DataFrame(matches,columns=['a','b','state_a','state_b','center_r','posterior_r','fo_a','fo_b'])
    table.to_csv(folder/'matches.csv',index=False)
    if not eligible:
        print('No eligible model:',tag,flush=True)
        return
    best=max(row['elbo'] for row in eligible)
    candidates=[row for row in eligible if row['elbo']>=best-1]
    chosen=max(candidates,key=lambda row:table.loc[(table.a==row['seed'])|(table.b==row['seed']),'posterior_r'].median())
    savejson(folder/'selected.json',chosen)
    pd.DataFrame(rows).to_csv(folder/'starts.csv',index=False)

if __name__=='__main__':
    parser=argparse.ArgumentParser(); parser.add_argument('scenario',nargs='*',default=list(SCENARIOS));args=parser.parse_args()
    for tag in args.scenario:execute(tag)
