from common import *
import numpy as np,pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
FIG=ROOT/'figures'
SPATIAL=OUT/'main/State_Spatial.npz'


def run():
    spatial=np.load(SPATIAL);pc=spatial['phase'];cent=spatial['centers'];roi=spatial['roi']
    atlas=pd.read_csv(WS/'WEiDA_Independent_20261207/AAL1ctx_MNI.csv').set_index('Name').loc[roi]
    xy=atlas[['R','A']].to_numpy()
    disp=xy
    def outline(ax):
        ax.set_aspect('equal');ax.set_xlim(-84,84);ax.set_ylim(-110,82);ax.set_xticks([]);ax.set_yticks([])
        for spine in ax.spines.values():spine.set_visible(False)
        ax.text(.01,.02,'L',transform=ax.transAxes);ax.text(.94,.02,'R',transform=ax.transAxes)
    for kind in ['WEiDA_Spatial','Phase_Connectivity','Phase_Matrices']:
        fig,axes=plt.subplots(2,2,figsize=(10,9),layout='constrained')
        for k,ax in enumerate(axes.flat):
            ax.set_title(f'State {k+1}')
            if kind=='Phase_Matrices':
                artist=ax.imshow(pc[k],vmin=-1,vmax=1,cmap='RdBu_r',interpolation='nearest')
                ax.set(xlabel='AAL78 ROI index (zero-based)',ylabel='AAL78 ROI index')
            elif kind=='WEiDA_Spatial':
                outline(ax);lim=np.max(abs(cent))
                artist=ax.scatter(*disp.T,c=cent[k],s=47,cmap='RdBu_r',vmin=-lim,vmax=lim,edgecolors='#555555',linewidths=.3)
            else:
                outline(ax);diff=pc[k]-pc.mean(0);a,b=np.triu_indices(78,1);top=np.argsort(abs(diff[a,b]))[-30:]
                lim=np.max(abs(pc-pc.mean(0)))
                artist=LineCollection(np.stack([xy[a[top]],xy[b[top]]],axis=1),cmap='RdBu_r',linewidths=1.2)
                artist.set_array(diff[a[top],b[top]]);artist.set_clim(-lim,lim)
                ax.add_collection(artist);ax.scatter(*xy.T,s=9,c='#555555')
        label={'Phase_Matrices':'Mean cosine of relative phase','WEiDA_Spatial':'Posterior-weighted WEiDA component','Phase_Connectivity':'Deviation from equal-state mean (top 30 absolute edges)'}[kind]
        fig.colorbar(artist,ax=axes,label=label,shrink=.7);fig.savefig(FIG/(kind+'.png'),dpi=170);plt.close(fig)
    src=PRIVATE/'decoded/main'
    ed=pd.read_csv(src/'Scan_Transitions.csv');s=pd.read_csv(src/'Scan_Dynamics.csv',dtype={'subject':str})
    fig,axes=plt.subplots(1,3,figsize=(11,3.6),layout='constrained')
    for ax,cond in zip(axes,['HC','OFF','ON']):
        mat=ed[ed.condition==cond].pivot_table(index='source',columns='target',values='soft').to_numpy()
        im=ax.imshow(mat,vmin=0,vmax=1,cmap='Blues')
        for a,b in np.ndindex(4,4):ax.text(b,a,f'{mat[a,b]:.2f}',ha='center',va='center',color='white' if mat[a,b]>.6 else 'black')
        ax.set(xticks=range(4),yticks=range(4),xticklabels=range(1,5),yticklabels=range(1,5),xlabel='Destination',ylabel='Source',title=cond)
    fig.colorbar(im,ax=axes,label='Mean scan probability',shrink=.7);fig.savefig(FIG/'Transitions.png',dpi=170);plt.close(fig)
    fig,axes=plt.subplots(2,4,figsize=(12,6),layout='constrained')
    for row,metric in enumerate(['FO','Dwell_s']):
        for k,ax in enumerate(axes[row]):
            wide=s[(s.state==k+1)&s.condition.isin(['ON','OFF'])].pivot(index='subject',columns='condition',values=metric)[['OFF','ON']].dropna()
            ax.plot([0,1],wide.T,color='#377087',alpha=.32,linewidth=1)
            ax.plot([0,1],wide.mean(),color='#ac4319',linewidth=2)
            ax.set(xticks=[0,1],xticklabels=['OFF','ON'],title=f'State {k+1} (n={len(wide)})',ylabel='Fraction' if row==0 else 'Dwell (s)')
    fig.savefig(PRIVATE/'Paired_Changes.png',dpi=170);plt.close(fig)
    # Mean paired difference per path, each cell uses complete patient pairs.
    wide=ed[ed.condition.isin(['ON','OFF'])].pivot(index=['subject','source','target'],columns='condition',values='soft')
    delta=(wide.ON-wide.OFF).groupby(['source','target']).mean().unstack().to_numpy()
    fig,ax=plt.subplots(figsize=(5,4),layout='constrained');lim=np.nanmax(abs(delta));im=ax.imshow(delta,cmap='RdBu_r',vmin=-lim,vmax=lim)
    for a,b in np.ndindex(4,4):ax.text(b,a,f'{delta[a,b]:+.3f}',ha='center',va='center',color='white' if abs(delta[a,b])>.7*lim else 'black')
    ax.set(xticks=range(4),yticks=range(4),xticklabels=range(1,5),yticklabels=range(1,5),xlabel='Destination',ylabel='Source',title='Mean paired change in transition probability')
    fig.colorbar(im,ax=ax,label='ON minus OFF');fig.savefig(FIG/'ON_OFF_Paired_Change.png',dpi=170);plt.close(fig)
if __name__=='__main__':run()
