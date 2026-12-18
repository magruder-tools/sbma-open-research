"""M09c. Show means for conventional markers and the frozen comparison."""
from pathlib import Path
import sys
import pandas as pd,numpy as np
import matplotlib
matplotlib.use('Agg')
matplotlib.rcParams['svg.hashsalt']='SBMA-20261218'
from matplotlib import pyplot as plt
def plot(folder):
 m=pd.read_csv(folder/'state_effects.csv')
 z=pd.read_csv(folder/'state_conventional.csv')
 a=m.merge(z,on=['study','cohort','exposed','reference'],validate='1:1').set_index(['cohort','exposed'])
 shown=[
 ('surgery14','denervation','Denervation, day 14'),
 ('dn21ta','DEN','Denervation, day 21'),
 ('dn21edl','DEN','Isolated fibers, day 21'),
 ('injury_stage','PX','Injury, day 4'),
 ('injury_stage','DX','Injury, day 7'),
 ('injury_stage','MX','Injury, day 14'),
 ('cachexia','KIC','Cancer cachexia'),
 ('cachexia','fasted','Fasting, 48 h'),
 ('march2','AR100Q','AR100Q, 8 weeks'),
 ('ar45','disease','AR100Q, 11 weeks (A)'),
 ('bmp','disease','AR100Q, 11 weeks (B)'),
 ('amir','treated','T minus D, 13 weeks')]
 x=a[a.reference.ne('fasted')].loc[[(k,p) for k,p,l in shown]]
 assert len(x)==len(shown) and x.index.is_unique and x.index[-1]==('amir','treated')
 assert x.reference.tolist()==['control','sham','sham','U','U','U','control','control','WT','WT','WT','disease']
 rows=np.arange(len(shown))
 fig,axes=plt.subplots(1,2,figsize=(10.75,5.90),sharey=True)
 fig.subplots_adjust(left=.255,bottom=.17,top=.77,right=.976,wspace=.14)
 fig.text(.033,.919,'Four common markers rise after injury and denervation',weight='bold',fontsize=17,color='#113048')
 fig.text(.033,.862,'Mouse skeletal muscle   /   Difference in group means, log₂ units',fontsize=11,color='#486276')
 for i,(ax,k,lab,lim,xt,col) in enumerate(zip(axes,['conventional','delta'],['Four markers vs reference genes','Denervation minus injury panels'],[(-.4,7.4),(-4.55,3.02)],[[0,2,4,6],[-4,-2,0,2]],['#1a6598','#167069'])):
  vals=x[k].to_numpy()
  ax.set_ylim(len(rows)-.47,-.62)
  ax.set_xlim(*lim);ax.set_xticks(xt)
  ax.set_yticks(rows,[v[2] for v in shown])
  ax.set_title(lab,fontsize=11,weight='bold',color='#113048',pad=12,loc='left')
  ax.tick_params(axis='both',length=0,pad=8,labelsize=9.6,labelcolor='#304861')
  ax.spines[:].set_visible(False)
  ax.grid(axis='x',color='#d6e0e7',linewidth=.8,zorder=0)
  ax.axvline(0,color='#687e90',lw=1.15,zorder=1)
  ax.axhspan(rows[-1]-.46,rows[-1]+.46,color='#ffefe4',zorder=0)
  for r,val in enumerate(vals):
   c=col if r<len(vals)-1 else '#a3460c'
   ax.plot([0,val],[r,r],lw=2.0,color=c,zorder=2,alpha=.48)
   ax.scatter([val],[r],color=c,s=35,zorder=3)
   ax.text(val+(.21 if val>=0 else -.21),r,f'{val:+.2f}',fontsize=9.6,va='center',ha='left' if val>=0 else 'right',color=c)
  for j in [2.5,5.5,7.5,10.5]:ax.axhline(j,lw=.75,color='#d6e0e7')
 axes[0].get_yticklabels()[-1].set_weight('bold')
 fig.text(.033,.071,'T and D are the nominal treatment and disease comparison groups in GSE193539. A and B are GSE166655 and GSE185977.',fontsize=9,color='#486276')
 fig.text(.033,.034,'Markers are Myog, Ncam1, Chrng and Runx1. Each comparison uses its own study controls. The two panels have different scales.',fontsize=9,color='#486276')
 fig.savefig(folder/'state_markers.svg',dpi=140,metadata={'Date':None,'Creator':'Matplotlib'})
 plt.close(fig)
if __name__=='__main__':plot(Path(sys.argv[1]))
