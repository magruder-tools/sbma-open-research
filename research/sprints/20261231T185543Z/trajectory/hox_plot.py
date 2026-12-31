"""Compact descriptive view of the Hox check. Source CSVs are in results."""
from pathlib import Path
import sys
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
def draw(out,preview=None):
    mpl.rcParams.update({'svg.hashsalt':'sbma_hox','svg.fonttype':'none','font.family':'DejaVu Sans'})
    out=Path(out)
    d=pd.read_csv(out/'hox_scores.csv').query("subset=='no5'")
    p=pd.read_csv(out/'segment_scores.csv').query('exclude_Hox and n_each==100')
    labels={'A_P7_WT':'WT','A_P7_AR97Q':'97Q','A_P7_ARASO':'AR ASO','A_P7_ScrambleASO':'Scramble','A_P7_Rest4ASO':'Rest4',
            'B_P7_WT':'WT','B_P7_AR97Q':'97Q','B_P7_AR24Q':'24Q','B_P7_T':'T','B_P7_Scramble':'Scramble','B_P7_RestASO3':'Rest3',
            'A_W13_WT':'WT','A_W13_AR97Q':'97Q','A_W13_ARASO':'AR ASO'}
    assert set(d.arm)==set(labels)
    fig=plt.figure(figsize=(11.3,7),facecolor='white')
    navy='#162D45';gray='#456070';coral='#AB4325';teal='#006D67';grid='#DAE4E7'
    def text(a,b,s,sz=10,c=navy,w='normal'):
        fig.text(a,b,s,fontsize=sz,color=c,fontweight=w,va='center')
    text(.05,.954,'SBMA MOUSE SPINAL CORD     /     GSE261519  +  GSE286003',10,teal,'bold')
    text(.05,.898,'The Hox pattern holds within one gene family',20,navy,'bold')
    text(.05,.839,'Other genes associated with spinal level give mixed results. Age and tissue composition could also matter.',11,gray)
    ax=fig.add_axes([.161,.159,.286,.558])
    text(.05,.762,'01   Expressed Hox genes except Hoxa5',12,navy,'bold')
    y=0;ticks=[];yl=[]
    for i,(name,lab) in enumerate(labels.items()):
        if i in [5,11]:
            ax.axhline(y+.1,color=grid);y-=.5
        a=d[d.arm==name].score.values
        c=coral if lab in ('Rest4','Rest3','T') else teal
        ax.plot([a.min(),a.max()],[y,y],lw=1.5,color=c,alpha=.7)
        ax.scatter(a,[y-.16,y,y+.16],s=25,color=c,zorder=6)
        ticks.append(y);yl.append(lab);y-=1
    ax.set_yticks(ticks,yl)
    ax.set_ylim(y+.45,.6);ax.axvline(0,c=grid,lw=.85)
    ax.set_xlabel('Within-sample score (log₂)',fontsize=10,labelpad=7,color=gray)
    ax.tick_params(length=0,labelsize=9,colors=navy,pad=6);ax.spines[:].set_visible(False)
    for y,s in [(.625,'A · P7'),(.40,'B · P7'),(.207,'A · W13')]:
        fig.text(.053,y,s,rotation=90,ha='center',va='center',size=9,color=gray,weight='bold')
    text(.498,.762,'02   Which contrasts move together?',12,navy,'bold')
    head=['Rest4','Rest3','T']
    for i,h in enumerate(head):fig.text(.731+.088*i,.693,h,fontsize=10,ha='center',weight='bold',color=gray)
    ref={'Hox':'Hox except Hoxa5','P8_B':'P8 brachial','P8_L_reverse':'P8 lumbar, reversed','adult':'Adult cord','V2a_neg':'P0–1 V2a−','V2a_pos':'P0–1 V2a+','concordant':'Concordant genes'}
    hox=pd.read_csv(out/'hox_influence.csv').query("subset=='no5' and method=='base' and cluster_removed=='none'").set_index('arm')
    for i,(k,lab) in enumerate(ref.items()):
        y=.646-i*.056-(.032 if i else 0)
        text(.498,y,lab,10,navy,'bold' if not i else 'normal')
        v=hox if k=='Hox' else p[p.reference==k].set_index('arm')
        for j,h in enumerate(head):
            a=v.loc[h,'score'];c=coral if a<0 else teal
            fig.text(.731+.088*j,y,('%+.3f'%a).replace('-','−'),color=c,va='center',ha='center',fontsize=10.5,weight='bold' if not i else 'normal')
    text(.498,.225,'Other rows exclude all Hox genes. Each uses 100 genes',9.6,gray)
    text(.498,.196,'per direction. Negative values were predicted in all three',9.6,gray)
    text(.498,.167,'columns. Scores give half the log₂ difference of contrasts.',9.6,gray)
    text(.05,.062,'Three libraries per arm. Each dot shows half the difference between mean log₂ expression of Hox groups 3–5 and 9–11.',9,gray)
    text(.05,.032,'A and B may share controls. Rest4 and Rest3 use their own scramble control. T uses untreated 97Q. P = day, W = week.',9,gray)
    fig.savefig(out/'hox.svg',metadata={'Date':None,'Title':'Mouse Hox expression and external spinal-level comparisons'})
    if preview:fig.savefig(preview,dpi=101)
    plt.close(fig)
if __name__=='__main__':draw(*sys.argv[1:])
