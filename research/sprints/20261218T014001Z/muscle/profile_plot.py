"""M08. Summarize held-out gains without implying independent specimens or identity."""
from pathlib import Path
import sys
import numpy as np,pandas as pd
import matplotlib
matplotlib.use('Agg')
matplotlib.rcParams['svg.hashsalt']='SBMA-20261218'
import matplotlib.pyplot as plt
def plot(dest):
 frame=pd.read_csv(dest/'profile_improvement.csv')
 cv=frame.held_study.ne(0)
 g=frame['query'].str[0]
 a=cv&frame.expected.eq('neural_line');b=cv&frame.expected.eq('limb_muscle')
 names=[('W    Nominal wild type',~cv&g.eq('W')),('D     Disease control',~cv&g.eq('D')),('T     Treated',~cv&g.eq('T')),
  ('Neural cell lines',a),('Limb muscle',b),('Other references',cv&~a&~b)]
 rows=[5.8,4.9,4.,2.1,1.2,.3]
 fig=plt.figure(figsize=(12.0,6.8),facecolor='white')
 title='#182B3B';mute='#425567';grid='#DCE3E7'
 fig.text(.045,.94,'What helped predict the RNA on held-out chromosomes?',size=20,weight='bold',color=title)
 fig.text(.045,.885,'Percent decrease in prediction error when a class of mouse references was available',size=12,color=mute)
 for j,(kind,sub,color) in enumerate([('neural_line','Neural cell lines added','#734F9B'),('limb_muscle','Limb muscle added','#08716B')]):
  x=.276+j*.359
  ax=fig.add_axes([x,.208,.33,.538])
  ax.set(xlim=(-6,134),ylim=(-.05,6.45),xticks=np.arange(0,101,25),yticks=[])
  for tick in [0,25,50,75,100]:ax.axvline(tick,color=grid if tick else '#8A9AA4',lw=1,zorder=0)
  ax.axhline(3.5,color=grid,lw=1)
  ax.tick_params(axis='x',length=0,pad=6,labelcolor=mute,labelsize=10)
  for s in ax.spines.values():s.set_visible(False)
  fig.text(x,.779,sub,size=13,weight='bold',color=color)
  for k,(label,ix) in enumerate(names):
   vals=np.sort(frame.loc[ix,kind+'_cv_gain'].to_numpy()*100)
   # Stagger close points vertically for visibility. Rows are descriptive groups.
   offsets=np.array([0.,.09,-.09,.18,-.18,.27,-.27])
   off=offsets[np.arange(len(vals))%len(offsets)]
   ax.scatter(vals,rows[k]+off,s=38 if k<=2 else 21,c=color if k<=2 else '#637786',
     edgecolors='white',linewidths=.55,alpha=.95 if k<=2 else .72)
   def number(v):
    s=f'{v:.1f}' if abs(v)<10 else f'{v:.0f}'
    return s.replace('-0.0','0.0').replace('-','−')
   txt='≈0' if max(abs(vals))<.05 else number(min(vals))+'–'+number(max(vals))
   ax.text(134,rows[k],txt,fontsize=10,color=title if k<3 else mute,ha='right',va='center')
   if j==0:
    y=.208+.538*(rows[k]+.05)/6.5
    fig.text(.045,y,label,ha='left',va='center',size=11,color=title)
    fig.text(.25,y,f'{len(vals)}',ha='right',va='center',size=11,color=mute)
 fig.text(.045,.779,'GSE193539',size=11,color=title,weight='bold')
 fig.text(.25,.779,'n',size=11,color=mute,ha='right')
 fig.text(.045,.451,'Study held out',size=11,color=title,weight='bold')
 fig.text(.045,.099,'Each point represents a library in the top rows or a held-out reference group below. Ranges show observed values.',color=mute,size=10)
 fig.text(.045,.06,'Gains measure changes in squared Hellinger error. They cannot establish cell fractions or specimen identity.',color=mute,size=10)
 fig.savefig(dest/'profile_gains.svg',dpi=155,facecolor='white',metadata={'Date':None,'Creator':'Matplotlib'})
 plt.close(fig)
if __name__=='__main__':plot(Path(sys.argv[1]))
