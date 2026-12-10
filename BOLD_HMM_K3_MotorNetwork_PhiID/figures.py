"""Publication figures. Individual lines never enter the group atlas."""
from shared import *
os.environ['MPLCONFIGDIR']=str(P/'mpl_cache')
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap,LinearSegmentedColormap
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.patches import Rectangle
from matplotlib.ticker import MaxNLocator

plt.rcParams.update({'font.family':'Microsoft YaHei','font.size':10,'pdf.fonttype':42,
 'axes.unicode_minus':False,'axes.spines.top':False,'axes.spines.right':False,
 'axes.edgecolor':'#C6D5DE','axes.titleweight':'bold','text.color':'#18344a',
 'axes.labelcolor':'#315169','xtick.color':'#315169','ytick.color':'#315169',
 'xtick.major.size':0,'ytick.major.size':0,'figure.facecolor':'white'})
COL=['#00796e','#3674ad','#738396','#a34a24']
DIV=LinearSegmentedColormap.from_list('contrast',['#195791','#81b2cf','#f7f8f5','#efab82','#ac3b24'])
DIV.set_bad('#e1e7e9')
LABEL=['MM   运动区内','MO   跨区','OO   其余区内','Specific   运动区内 − 其余区内']
NAMES=['总分','震颤','步态平衡','强直','迟缓']
records=[]
def panel(w,h,title,caption,tag):
    fig=plt.figure(figsize=(w,h))
    fig.text(.042,1-.32/h,'STN-DBS    /    三帧 K=3    +    AAL78     •     '+tag,fontsize=10,color='#00796e',weight='bold')
    fig.text(.04,1-.75/h,title,fontsize=17,weight='bold')
    fig.text(.042,.22/h,caption,fontsize=9,color='#37566a')
    return fig
def save(fig,name,pdf,folder=FIG):
    png=folder/(name+'.png')
    fig.savefig(png,dpi=300,facecolor='white')
    if pdf is not None:
        pdf.savefig(fig)
        records.append(dict(page=len(records)+1,name=name,PNG=png.name))
    plt.close(fig)
def mesh(ax,arr,v,names,annot=True,fmt='.3f',txtsize=9,markers=None):
    a=np.asarray(arr)
    ax.pcolormesh(a,cmap=DIV,vmin=-v,vmax=v,edgecolors='white',linewidth=.7)
    ax.set(xlim=(0,len(a)),ylim=(len(a),0),aspect='equal')
    ax.set_xticks(np.arange(len(a))+.5,names)
    ax.set_yticks(np.arange(len(a))+.5,names)
    ax.spines[:].set_visible(False)
    if annot:
        for (i,j),z in np.ndenumerate(a):
            label='—' if np.isnan(z) else format(z,fmt)
            if label.startswith('-') and float(label)==0:
                label=label[1:]
            if markers is not None:
                label+=markers[i,j]
            ax.text(j+.5,i+.5,label,ha='center',va='center',fontsize=txtsize,color='white' if abs(z)>.72*v else '#193346')
def keybar(fig,ax,v,y=.125):
    r=ax.get_position()
    axis=fig.add_axes([r.x0+.07*r.width,y,.86*r.width,.016])
    # Vector rectangles, including the gradient legend.
    zz=np.linspace(-v,v,96)[None,:]
    axis.pcolormesh(np.linspace(-v,v,97),[0,1],zz,cmap=DIV,vmin=-v,vmax=v,edgecolors='face',linewidth=.08)
    axis.set_yticks([])
    axis.set_xticks([-v,0,v],[f'{-v:.3g}','0',f'{v:.3g}'],fontsize=8)
    axis.spines[:].set_visible(False)
def grouping(pdf):
    f=panel(11.7,7.4,'8 个感觉运动区与另外 70 个皮层区','每对脑区只计一次。图中上下三角镜像展示，对角线留空。左右半球成对排列。','空间分组')
    ax=f.add_axes([.07,.13,.49,.71])
    u=np.arange(78)<8
    z=2-u[:,None].astype(float)-u[None,:]
    np.fill_diagonal(z,np.nan)
    ax.pcolormesh(z,cmap=ListedColormap(COL[:3]),vmin=0,vmax=2)
    ax.set(xlim=(0,78),ylim=(78,0),aspect='equal')
    for m in [ax.set_xticks,ax.set_yticks]:
        m([.5,7.5,19.5,39.5,59.5,77.5],['1','8','20','40','60','78'])
    ax.axhline(8,color='white',lw=1.2)
    ax.axvline(8,color='white',lw=1.2)
    for i,(x,y,t) in enumerate([(4,4,'MM'),(43,4,'MO'),(43,43,'OO')]):
        ax.text(x,y,t,ha='center',va='center',color='white',weight='bold',fontsize=10 if i==0 else 14,
                bbox={'facecolor':COL[i],'edgecolor':'none','pad':1.5})
    ax.spines[:].set_visible(False)
    f.text(.59,.78,'预定义解剖分区',fontsize=14,weight='bold')
    for i,t in enumerate(['中央前回   Precentral','辅助运动区   Supp_Motor_Area','中央后回   Postcentral','中央旁小叶   Paracentral_Lobule']):
        f.text(.59,.711-i*.057,f'{2*i+1}–{2*i+2}     '+t,fontsize=10.5)
    for i,t in enumerate(['MM     感觉运动区域内部             28 对','MO     感觉运动区与其他区域    560 对','OO     其余区域内部               2,415 对']):
        f.add_artist(Rectangle((.59,.401-.079*i),.021,.032,transform=f.transFigure,color=COL[i]))
        f.text(.626,.403-.079*i,t,fontsize=11)
    f.text(.59,.14,'全脑共 3,003 个无序脑区对',color='#00796e',fontsize=12,weight='bold')
    save(f,'ROI_Pair_Groups',pdf)

def atom_grids(pdf,q):
    gset=q[q.network_group.isin(MAIN[:3])]
    for k,g in enumerate(MAIN):
        tab=q[q.network_group==g].set_index('feature').loc[AT]
        scale=gset if k<3 else tab
        v=abs(scale[['mean_ON','mean_OFF']].to_numpy()).max()
        d=abs(scale.mean_delta).max()
        cap='行表示当前，列表示下一中心。单位 nat。* 为原始置换 p < 0.05，† 为 Holm16 通过'
        cap+='，‡ 为 Holm48 通过。' if k<3 else '。差值为 ΔMM − ΔOO。'
        f=panel(13.2,6.30,LABEL[k]+'   |   16 个带符号信息原子',cap,'配对变化    /    25 人')
        for j,(field,title) in enumerate(zip(['mean_OFF','mean_ON','mean_delta'],['OFF','ON','ON − OFF'])):
            ax=f.add_axes([.072+j*.322,.228,.25,.55])
            marks=None
            if j==2:
                marks=np.select([tab.holm48<.05,tab.holm16<.05,tab.p_permutation<.05],['‡','†','*'],'').reshape(4,4)
            lim=v if j<2 else d
            mesh(ax,tab[field].to_numpy().reshape(4,4),lim,CFG['atoms'],fmt='.4f' if k==3 else '.3f',txtsize=8.9,markers=marks)
            ax.set_title(title,pad=11)
            keybar(f,ax,lim,.14)
        save(f,'Atoms_'+g,pdf)

def forest(pdf,q):
    f=panel(14,8,'各组 ON − OFF 的标准化配对效应','点为 Cohen dz，横线为患者级 10,000 次 bootstrap 逐项 95% 区间。虚线表示零。各列横轴相同。','配对效应    /    25 人')
    use=q[q.network_group.isin(MAIN)]
    lim=np.ceil(abs(use[['dz_CI_lower','dz_CI_upper']]).max().max()*5)/5
    for i,g in enumerate(MAIN):
        ax=f.add_axes([.132+.22*i,.123,.193,.706])
        tab=use[use.network_group==g].set_index('feature').loc[AT]
        for t in range(0,16,2):
            ax.axhspan(t-.5,t+.5,color='#eef4f6')
        ax.axvline(0,c='#597587',ls='--',lw=.85)
        ax.hlines(np.arange(16),tab.dz_CI_lower,tab.dz_CI_upper,color=COL[i],lw=1.5)
        ax.scatter(tab.Cohen_dz,np.arange(16),s=28,color=COL[i],edgecolors='white',linewidths=.7,zorder=3)
        ax.set(xlim=(-lim,lim),ylim=(15.5,-.5))
        ax.set_yticks(range(16),AT if i==0 else ['']*16)
        ax.set_title(g,color=COL[i],pad=12)
        ax.spines[:].set_visible(False)
    save(f,'Paired_Effects',pdf)

def motor(pdf,m):
    for k,g in enumerate(MAIN):
        adj='Holm32（总分和震颤）或 Holm80（五项）' if g=='Specific' else 'Holm240（三个分组与五项评分）'
        f=panel(8.7,9.9,LABEL[k]+'   |   运动改善相关','* 原始置换 p < 0.05      † 通过 Holm16      ‡ 通过 '+adj,'Spearman ρ    /    25 人')
        q=m[m.network_group==g].set_index(['feature','endpoint']).loc[pd.MultiIndex.from_product([AT,END])]
        ax=f.add_axes([.205,.104,.66,.749])
        mat=q.rho.to_numpy().reshape(16,5)
        broad=(q.holm32<.05)|(q.holm80<.05)|(q.holm240<.05)
        marks=np.select([broad,q.holm16<.05,q.p_permutation<.05],['‡','†','*'],'').reshape(16,5)
        ax.pcolormesh(mat,cmap=DIV,vmin=-.65,vmax=.65,linewidth=1,edgecolors='white')
        for (i,j),v in np.ndenumerate(mat):
            ax.text(j+.5,i+.5,f'{v:+.3f}'+marks[i,j],ha='center',va='center',fontsize=10,color='white' if abs(v)>.46 else '#193346')
        ax.set(xlim=(0,5),ylim=(16,0))
        ax.set_yticks(np.arange(16)+.5,AT)
        ax.set_xticks(np.arange(5)+.5,NAMES)
        ax.xaxis.tick_top()
        ax.spines[:].set_visible(False)
        keybar(f,ax,.65,.077)
        save(f,'Motor_'+g,pdf)

def cmi_plot(pdf,b):
    f=panel(12.9,6.2,'B、C、D 的配对平均变化','单位 nat。横线为逐项 95% 区间。† 组内 Holm3 通过，‡ 三组联合 Holm9 通过。虚线为零。','条件互信息    /    ON − OFF')
    for i,title in enumerate(["B    当前信号与下一状态","C    当前状态与下一信号","D    相邻时刻的信号"]):
        ax=f.add_axes([.123+.305*i,.19,.255,.546])
        sel=MAIN[:3]+['GLOBAL','Specific']
        for j,g in enumerate(sel):
            r=b[(b.network_group==g)&(b.feature=='BCD'[i])].iloc[0]
            c=(COL[:3]+['#494572',COL[-1]])[j]
            ax.plot([r.CI95_lower,r.CI95_upper],[j,j],c=c,lw=2)
            ax.scatter(r.mean_delta,j,c=c,s=53,edgecolor='white',zorder=4)
            mark='†‡' if r.holm9<.05 else '†' if r.holm3<.05 else ''
            ax.text(r.CI95_upper+.001,j,mark,va='center',color=c,weight='bold')
        ax.axvline(0,lw=1,ls='--',c='#71919a')
        ax.set(xlim=(-.05,.03),ylim=(4.6,-.6))
        ax.set_yticks(range(5),sel if i==0 else ['']*5)
        ax.set_title(title,pad=14,fontsize=11)
        ax.set_xticks([-.04,-.02,0,.02])
        ax.spines['left'].set_visible(False)
    save(f,'Conditional_MI',pdf)


def pair_maps(pdf,data):
    subset=list(CFG['motor'].values())
    idx=np.array(subset)
    ids=read(OUT/'Motor_ROI_Pair_Mapping.csv')
    ids=ids[ids.network_group=='MM']
    order={a:i for i,a in enumerate(idx)}
    a=ids.index_a.map(order).to_numpy()
    b=ids.index_b.map(order).to_numpy()
    raw=data['atoms'][:,:,ids.pair_id.to_numpy(),:]
    means=raw.mean(0)
    dat=np.concatenate([means,means[1:]-means[:1]],axis=0)
    labels=['前 L','前 R','辅 L','辅 R','后 L','后 R','旁 L','旁 R']
    for k,feature in enumerate(AT):
        f=panel(16.7,7.2,'运动区内脑区对   /   '+feature,
           '前、辅、后、旁依次为中央前回、辅助运动区、中央后回、中央旁小叶。L/R 为左右半球。单位 nat，灰色对角线为 NA。每格为 25 人均值，仅作描述。','双侧运动区域    /    '+f'{k+1:02d} of 16')
        v=abs(dat[:2,:,k]).max()
        d=abs(dat[2,:,k]).max()
        for j,title in enumerate(['OFF','ON','ON − OFF']):
            matrix=np.full((8,8),np.nan)
            matrix[a,b]=matrix[b,a]=dat[j,:,k]
            ax=f.add_axes([.047+j*.327,.227,.284,.60])
            lim=v if j<2 else d
            mesh(ax,matrix,lim,labels,fmt='.4f' if lim<.1 else '.3f',txtsize=7.2)
            ax.tick_params(labelsize=8.4)
            ax.set_title(title,pad=9)
            keybar(f,ax,lim,.145)
        save(f,f'MM_Pairs_{k+1:02d}',pdf)
def reference(pdf):
    dat=np.load(P/'spatial.npz')
    for k,title in enumerate(['平均变化（nat）','配对效应量 dz','与总分改善的相关 ρ','与震颤改善的相关 ρ']):
        f=panel(13.4,9.25,'运动区内相对其余区域   |   '+title,
          '蓝色为 10,000 组非运动双侧集合的分布，橙线为真实 8 区。百分位采用绝对值。参照仅匹配区域数量和双侧结构。','空间参照    /    ΔSpecific')
        axes=f.subplots(4,4)
        f.subplots_adjust(left=.06,right=.966,top=.836,bottom=.096,hspace=.86,wspace=.23)
        for i,ax in enumerate(axes.flat):
            x=dat['ref'][:,i,k]
            obs=dat['actual'][i,k]
            perc=100*((abs(x)<abs(obs)).mean()+.5*(abs(x)==abs(obs)).mean())
            ax.hist(x,32,color='#7faec3',edgecolor='white',linewidth=.25)
            ax.axvline(obs,c='#b44820',lw=2)
            ax.set_yticks([])
            ax.spines['left'].set_visible(False)
            ax.tick_params(labelsize=8)
            if k>=2:
                ax.set_xlim(-.9,.9)
            ax.xaxis.set_major_locator(MaxNLocator(4))
            ax.set_title(AT[i],loc='left',fontsize=9.3)
            ax.set_title(f'{perc:.1f}%',loc='right',fontsize=9.2,color='#a74520')
        save(f,'Spatial_'+str(dat['metrics'][k]),pdf)
def individual(data):
    for i,g in enumerate(MAIN):
        f=panel(13.5,7.6,LABEL[i]+'   |   个体配对变化','每条线连接同一名患者的 OFF 和 ON。黑色菱形为组均值。纵轴单位为 nat，各原子单独定标。','本地私有    /    25 人')
        axes=f.subplots(2,4)
        f.subplots_adjust(left=.074,right=.967,top=.8,bottom=.118,hspace=.55,wspace=.39)
        for k,ax in zip([15,5,7,13,6,9,10],axes.flat):
            x=data['net'][:,:,GN.index(g),9+k]
            ax.plot([0,1],x.T,lw=1,c=COL[i],alpha=.39,marker='o',ms=2.7)
            ax.plot([0,1],x.mean(0),lw=2.1,c='#142932',marker='D',ms=5)
            ax.set_xticks([0,1],CONDS)
            ax.set_xlim(-.17,1.17)
            ax.set_title(AT[k],fontsize=11)
            ax.tick_params(labelsize=8.5)
        axes[-1,-1].axis('off')
        axes[-1,-1].text(.04,.49,'患者级连线\n仅供本地核验',fontsize=15,c='#416882')
        save(f,'Patients_'+g,None,P/'figures')
def main():
    start=time.perf_counter()
    q=read(OUT/'Network_PhiID_Paired_ON_OFF.csv')
    m=read(OUT/'Network_PhiID_Motor_Association.csv')
    b=read(OUT/'Network_Conditional_MI.csv')
    data=np.load(P/'analysis.npz')
    with PdfPages(FIG/'MotorNetwork_PhiID_Figures.pdf',metadata={'Title':'STN-DBS 三帧 K=3 感觉运动区域 ΦID','Author':'STN-DBS'}) as pdf:
        grouping(pdf)
        atom_grids(pdf,q)
        forest(pdf,q)
        motor(pdf,m)
        cmi_plot(pdf,b)
        pair_maps(pdf,data)
        reference(pdf)
    individual(data)
    csv(records,OUT/'Figure_Index.csv')
    stage('figures',start)
if __name__=='__main__':
    main()
