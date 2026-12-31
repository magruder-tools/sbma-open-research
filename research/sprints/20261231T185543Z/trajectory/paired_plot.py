"""A visual check on possible control pairing and its influence."""
from pathlib import Path
import sys
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap,TwoSlopeNorm
from matplotlib.patches import Rectangle
import numpy as np
import pandas as pd
from pair_specificity import FOCUS

def plot(out,preview=None):
    mpl.rcParams.update({'svg.hashsalt':'h3773','svg.fonttype':'none','font.family':'DejaVu Sans','axes.unicode_minus':True})
    path=Path(out)
    t=pd.read_csv(path/'mouse_pair_all_individual.csv')
    u=pd.read_csv(path/'disjoint_whole.csv').query("model=='primary'").set_index('comparison')
    fig=plt.figure(figsize=(11.5,8.35),facecolor='white')
    navy='#132f42';muted='#4b6576';bar='#b95736';teal='#006a64'
    def txt(x,y,s,size=11,c=navy,weight='normal',ha='left'):
        fig.text(x,y,s,ha=ha,va='center',color=c,fontsize=size,fontweight=weight)
    txt(.052,.956,'MOUSE SPINAL CORD     /     POSTNATAL DAY 7',10,teal,'bold')
    txt(.052,.908,'Do controls match across the two deposits?',21,weight='bold')
    txt(.052,.86,'Each group mean has been removed. Cells show similarity across 14,713 genes (cosine).',12,muted)
    txt(.052,.826,'Rows are GSE261519 and columns are GSE286003. Numbers are the submitted replicate labels.',10.7,muted)
    cmap=LinearSegmentedColormap.from_list('coldwarm',['#bd6144','#fbe7e1','#f6f8f8','#a7d9d1','#00665e'])
    norm=TwoSlopeNorm(vmin=-.55,vcenter=0,vmax=.55)
    for j,((a,b),title) in enumerate(zip(FOCUS,['Wild type','Untreated 97Q','Scramble controls'])):
        p=t[(t['first']==a)&(t['second']==b)].pivot(index='sample_a',columns='sample_b',values='cos').sort_index()
        m=p.to_numpy()
        assert m.shape==(3,3) and (m.argmax(0)==np.arange(3)).all() and (m.argmax(1)==np.arange(3)).all()
        left=.078+.309*j
        ax=fig.add_axes([left,.54,.233,.185]);ax.set_axis_off()
        ax.set_xlim(0,3);ax.set_ylim(3,0)
        txt(left+.1165,.78,title,13,navy,'bold','center')
        for i in range(3):
            ax.text(i+.5,-.20,'%02d'%(i+1),ha='center',va='center',color=muted,fontsize=10)
            ax.text(-.19,i+.5,'%02d'%(i+1),ha='center',va='center',color=muted,fontsize=10)
            for l in range(3):
                w=m[i,l]
                ax.add_patch(Rectangle((l,i),1,1,facecolor=cmap(norm(w)),edgecolor='white',lw=2))
                ax.text(l+.5,i+.51,('%+.2f'%w).replace('-','−'),ha='center',va='center',
                    fontweight='bold' if i==l else 'normal',fontsize=12,color='white' if w>.385 else navy)
    txt(.052,.501,'The closest match is on the diagonal for every row and every column.',12,teal,'bold')
    txt(.052,.443,'What changes if paired controls came from the same animals?',15.6,weight='bold')
    txt(.052,.403,'Mean cross-product divided by the full reference squared length. Each row uses its own reference.',10.7,muted)
    ax=fig.add_axes([.424,.13,.485,.225]);ax.set_ylim(-.52,3.52);ax.set_xlim(-.50,.68)
    ax.spines[:].set_visible(False);ax.set_yticks([]);ax.set_xticks(np.arange(-.4,.65,.2))
    ax.tick_params(colors=muted,labelsize=10,length=0,pad=3);ax.axvline(0,lw=1.1,color='#b7c8d3',zorder=0)
    for j,(k,what) in enumerate([('A_to_B','97Q vs WT across deposits'),('A_to_T_vs_97Q','Testosterone vs genotype pattern'),
                                     ('B_to_ASO_vs_97Q','AR-ASO vs genotype pattern'),('Rest4_to_Rest3','REST comparisons vs each other')]):
        a=u.loc[k,'original_projection'];b=u.loc[k,'projection_fixed_length']
        y=3-j
        ax.text(-.767,y,what,va='center',transform=ax.get_yaxis_transform(),color=navy,fontsize=11)
        ax.plot([a,b],[y,y],lw=2.5,color='#b3c3c9')
        ax.scatter(a,y,facecolor='white',edgecolor=bar,lw=1.8,s=60,zorder=4)
        ax.scatter(b,y,color=teal,s=69,zorder=4)
        for val,other,color in [(a,b,bar),(b,a,teal)]:
            sign=1 if val>=other else -1
            ax.text(val+.029*sign,y,('%+.2f'%val).replace('-','−'),ha='left' if sign>0 else 'right',va='center',fontsize=10.2,color=color,bbox=dict(fc='white',ec='none',pad=.3))
    txt(.052,.071,'○   All pairings',10.7,bar,'bold')
    txt(.257,.071,'●   Matched products removed',10.7,teal,'bold')
    txt(.052,.028,'Sensitivity analysis of RNA levels. Animal identity is unconfirmed. The values do not measure clinical benefit.',10,muted)
    fig.savefig(path/'paired.svg',metadata={'Date':None,'Title':'Sample matching in two SBMA mouse spinal cord series'})
    if preview:fig.savefig(preview,dpi=110)
    plt.close(fig)
if __name__=='__main__':plot(*sys.argv[1:])
