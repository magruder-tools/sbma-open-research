"""M08. Post hoc robustness to reference restriction and a solver-free mixture inequality."""
from pathlib import Path
import sys
import numpy as np,pandas as pd
from train import ot
from profile_inputs import source
from profile_similarity import make,mask,distance,getfolds,KEY,ALT
from profile_fit import optimize,parts,dist
PAIRS=[('190029_C2C12_UD','190029_C2C12_D'),('106999_N2a','106999_N2a_D5'),
       ('87862_N2a_UD','87862_N2a_D'),('335602_N2A_A5_0h','335602_N2A_A5_96h')]

def restrictive(inputs):
 info,_,r,q,chrom=inputs
 genes=mask(r)[25]
 for early,late in PAIRS:
  retained=np.abs(np.log2((r[early]+.5)/(r[late]+.5)))<=1
  genes=genes[retained.loc[genes]]
 meta=info.loc[r.columns]
 keep=meta.family.ne(KEY)
 options={'none':keep,'NSC34':keep|meta.study.eq(125654),'N2a':~meta.study.eq(125654)}
 rows=[];base={}
 for name,index in options.items():
  b=parts(q.loc[genes],chrom.loc[genes])
  a=parts(r.loc[genes,index],chrom.loc[genes])
  d=distance(r.loc[:,index],q,genes)
  for k,col in enumerate(q.columns):
   rec=dict(query=col,retained=name,n_ref=index.sum(),genes=len(genes),closest=d.loc[col].idxmin(),
    family=meta.at[d.loc[col].idxmin(),'family'],min_distance=d.loc[col].min())
   for j,prefix in enumerate(['odd_test','even_test']):
    w,cost,gap=optimize(a[j],b[j][:,k])
    rec[prefix]=dist(b[1-j][:,k],a[1-j]@w)
    rec[prefix+'_gap']=gap
   rec['cv_loss']=(rec['odd_test']+rec['even_test'])/2
   if name=='none':base[col]=rec['cv_loss']
   rec['gain']=1-rec['cv_loss']/base[col]
   rows.append(rec)
 return pd.DataFrame(rows)

def envelope(inputs):
 info,_,r,q,chrom=inputs
 out=[];model=None
 for fold,ref,test in getfolds(inputs):
  pos=info.loc[ref.columns].family.eq(KEY)
  genes=mask(ref)[25]
  lower=ref.loc[genes,pos].min(axis=1)
  upper=ref.loc[genes,~pos].max(axis=1)
  tab=pd.DataFrame({'min_in_class':lower,'max_alternative':upper,'ratio':(lower+.5)/(upper+.5)})
  tab=tab[lower>=10].reset_index().rename(columns={'index':'symbol'})
  tab=tab.sort_values(['ratio','symbol'],ascending=[False,True]).set_index('symbol')
  assert len(tab)>=50
  if not fold:model=tab.head(50).copy()
  for n in [5,20,50]:
   idx=tab.index[:n];div=upper.loc[idx]+.5
   alt=(ref.loc[idx,~pos]+.5).div(div,axis=0).mean()
   assert alt.max()<=1+1e-10
   query=(test.loc[idx]+.5).div(div,axis=0)
   for k,vals in query.items():
    out.append(dict(held_study=fold,query=k,expected=info.at[k,'family'] if fold else (KEY if k.startswith('W') else ALT),
      n_markers=n,eligible=len(tab),class_training_floor=tab.ratio.iloc[:n].mean(),alternative_training_ceiling=alt.max(),
      mean_ratio=vals.mean(),median_ratio=vals.median(),n_above=(vals>1).sum(),minimum_ratio=vals.min(),maximum_ratio=vals.max()))
 return model.reset_index(),pd.DataFrame(out)

def main(inputs,dest):
 model,scores=envelope(inputs)
 ot(dest/'profile_model.csv',model)
 ot(dest/'profile_envelope.csv',scores)
 ot(dest/'profile_restrict.csv',restrictive(inputs))
if __name__=='__main__':main(make(source(Path(sys.argv[1]))),Path(sys.argv[2]))
