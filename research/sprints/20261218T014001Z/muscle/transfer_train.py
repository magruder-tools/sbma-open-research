"""M06. Freeze AR100Q comparison signatures using only the two 11-week sources."""
from pathlib import Path
import re,sys
import numpy as np,pandas as pd
from train import ot,mapping,unique
from interventions import PANELS,vector
def fit(st):
 x=st.log()
 idx1=st.group=='disease';idx0=st.group=='WT'
 base=np.exp2(x.loc[:,idx1|idx0])-.5
 # Require all sample omissions to retain the sign.
 x1=x.loc[:,idx1];x0=x.loc[:,idx0]
 cv=[]
 for col in x1:cv.append(x1.drop(columns=col).mean(axis=1)-x0.mean(axis=1))
 for col in x0:cv.append(x1.mean(axis=1)-x0.drop(columns=col).mean(axis=1))
 v=pd.concat(cv,axis=1)
 return pd.DataFrame({'delta':x1.mean(axis=1)-x0.mean(axis=1),
        'abundance':base.median(axis=1),'low':v.min(axis=1),'high':v.max(axis=1)})
def train(folder,old):
 m=mapping(folder)
 md=m[unique(m.symbol)&m.type.eq('protein_coding')&m.chrom.isin([f'chr{i}' for i in range(1,20)])].copy()
 md=md.set_index('symbol')
 excluded=set(old.symbol)|set('Actb Ar Kdm1a Prmt6 Myog Musk Ncam1 Eda2r Slc6a8'.split())
 for members in PANELS.values():excluded.update(members)
 keep=md.index[~md.index.str.match(r'^(Rp[ls][0-9]|Chrn|Tnn)')&~md.index.isin(excluded)]
 fits={}
 for st in vector(folder):
  mm=m.symbol.reindex(st.X.index)
  valid=set(st.names[st.names.eq(mm)&unique(st.names)])
  data=fit(st)
  idx=data.index[data.abundance.ge(1)&data.index.isin(valid)&data.index.isin(keep)]
  fits[st.name]=data.loc[idx]
 out=[];all_genes=[];audit=[]
 for mode in ['both','ar45','bmp']:
  use=['ar45','bmp'] if mode=='both' else [mode]
  combined=pd.concat({k:fits[k] for k in use},axis=1,join='inner')
  reference=combined.xs('delta',axis=1,level=1).mean(axis=1)
  all_genes.append(pd.DataFrame(dict(model=mode,symbol=reference.index,reference=reference.values)))
  for s in [1,-1]:
   margin=(s*combined.xs('low' if s>0 else 'high',axis=1,level=1)).min(axis=1)
   eligible=margin[margin>0].sort_index().sort_values(ascending=False,kind='stable')
   audit.append(dict(model=mode,sign=s,n_eligible=len(reference),n_omission_robust=len(eligible)))
   assert len(eligible)>=100
   for rank,g in enumerate(eligible.index[:100],1):
    out.append(dict(model=mode,symbol=g,sign=s,rank=rank,reference=reference.loc[g],min_loo=eligible.loc[g]))
 return pd.DataFrame(out),pd.concat(all_genes),pd.DataFrame(audit)
def main(folder,dest,old):
 panel,ref,audit=train(folder,old)
 ot(dest/'transfer_features.csv',panel);ot(dest/'transfer_selection.csv',audit)
 return panel,ref
if __name__=='__main__':
 dest=Path(sys.argv[2]);main(Path(sys.argv[1]),dest,pd.read_csv(dest/'features.csv'))
