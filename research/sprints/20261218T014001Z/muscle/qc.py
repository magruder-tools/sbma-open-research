"""Descriptive QC. No sample exclusions based on the target scores."""
import numpy as np,pandas as pd,sys
from pathlib import Path
from matrices import load
from train import ot,cpm
def qc(study):
 x=study.X;ab=cpm(x) if study.mode=='counts' else x
 z=np.log2(ab[ab.median(axis=1)>=1]+.5)
 cc=z.corr().to_numpy();np.fill_diagonal(cc,np.nan)
 y=z.T.values;y=y-y.mean(axis=0)
 vals,v=np.linalg.eigh(y @ y.T)
 pc=v[:,::-1][:,:2]*np.sqrt(vals[::-1][:2])
 pcs=np.sum(pc**2,axis=0)/np.sum(vals)
 nearest=np.nanargmax(cc,axis=1)
 z1=dict(study=study.name,mode=study.mode,groups='|'.join(f'{k}={v}' for k,v in sorted(study.group.value_counts().to_dict().items())),n_libraries=len(study.group),n_units=study.unit.nunique(),n_features=len(x),
         min_total=x.sum().min(),max_total=x.sum().max(),min_detected=(x>0).sum().min(),max_detected=(x>0).sum().max(),median_pair_r=np.nanmedian(cc),lowest_pair_r=np.nanmin(cc),lowest_best_r=np.nanmin(np.nanmax(cc,axis=1)),min_group_neighbors=(study.group.values[nearest]==study.group.values).sum(),pc1=pcs[0],pc2=pcs[1],most_extreme_pc12=np.linalg.norm(pc,axis=1).max()/np.sqrt(np.sum(pc**2)/len(pc)))
 return z1,pc
def main(folder,dest,figpath=None):
 out=[]
 if figpath:
  import matplotlib as mpl
  mpl.use('Agg')
  import matplotlib.pyplot as plt
  fig,axs=plt.subplots(5,4,figsize=(15,18),layout='constrained')
 for i,st in enumerate(load(folder)):
  vals,pc=qc(st)
  out.append(vals);print(vals['study'],vals['groups'],vals['n_units'],round(vals['lowest_best_r'],3),flush=True)
  if figpath:
   a=axs.ravel()[i]
   for g in sorted(st.group.unique()):
    mask=(st.group==g).values;a.scatter(*pc[mask].T,s=18,label=g,alpha=.8)
   a.set_title(st.name);a.legend(fontsize=6,frameon=False)
   a.set_xlabel('PC1  %.1f%%'%(100*vals['pc1']));a.set_ylabel('PC2  %.1f%%'%(100*vals['pc2']))
 if figpath:
  for a in axs.ravel()[len(out):]:a.axis('off')
  fig.savefig(figpath,dpi=96)
 ot(dest/'qc.csv',pd.DataFrame(out))
if __name__=='__main__':main(Path(sys.argv[1]),Path(sys.argv[2]),sys.argv[3] if len(sys.argv)>3 else None)
