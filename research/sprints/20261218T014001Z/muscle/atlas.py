"""M05. Calibrate tissue resemblance in independent mouse RNA data."""
import gzip,sys
from pathlib import Path
import numpy as np,pandas as pd
from scipy.stats import rankdata
from acquire import get
from train import mapping,unique,ot
from matrices import load
import interventions as ext

def reference(folder):
 m=pd.read_csv(get('atlasmeta',folder),index_col=0)
 assert m.index.is_unique
 f=get('atlas',folder)
 def reader():
  with gzip.open(f,'rt') as h:
   next(h)
   for row in h:
    name,z=row.rstrip().split(',',1)
    yield name,np.fromstring(z,sep=',',dtype=np.int64)
 with gzip.open(f,'rt') as h:
  cols=[z.split('.')[0] for z in next(h).strip().split(',')[1:]]
 assert set(m.index)==set(cols)
 meta=m.loc[cols].copy()
 labels=meta['source name'].str.rsplit('_',n=1).str[0]
 keep=labels.map(labels.value_counts())>10
 assert keep.sum()==933
 is_test=meta['characteristics: age'].isin(['3','6'])&keep
 is_train=keep&~is_test
 tissues=sorted(labels[keep].unique());assert len(tissues)==17
 lengths=np.zeros(len(cols),dtype=np.float64)
 names=[]
 for g,v in reader():
  assert len(v)==len(lengths) and np.min(v)>=0
  lengths+=v;names.append(g)
 assert (lengths[keep]>0).all()
 lengths[lengths==0]=1
 n=len(names)
 center=np.zeros((n,len(tissues)))
 test=np.zeros((n,is_test.sum()))
 ok=is_test.to_numpy()
 indexes=[((labels==t)&is_train).to_numpy() for t in tissues]
 chunk=[]
 def process(start):
  cp=np.array(chunk)*1e6/lengths
  end=start+len(cp)
  test[start:end]=cp[:,ok]
  for j,ix in enumerate(indexes):center[start:end,j]=np.median(cp[:,ix],axis=1)
 for j,(g,v) in enumerate(reader()):
  chunk.append(v)
  if len(chunk)==1000:
   process(j+1-len(chunk));chunk=[]
 if len(chunk):process(n-len(chunk))
 ids=pd.Series(names);valid=unique(ids).to_numpy()
 z=pd.DataFrame(test[valid,:],index=ids[valid],columns=labels[is_test].index)
 tr=pd.DataFrame(center[valid,:],index=ids[valid],columns=tissues)
 return tr,z,labels[is_test],meta.loc[is_test,'characteristics: sex']
def genes(tr,m):
 use=m[m.type.eq('protein_coding')&m.chrom.isin([f'chr{i}' for i in range(1,20)])&unique(m.symbol)]
 sym=use.symbol[~use.symbol.str.match(r'^(Rpl|Rps|mt-)')]
 keep=tr.loc[tr.index.isin(sym)]
 keep=keep[keep.max(axis=1)>=1]
 marker=[]
 for t in tr.columns:
  others=keep.drop(columns=t).max(axis=1)
  score=np.log2((keep[t]+.5)/(others+.5))
  pool=score[keep[t]>=10].sort_values(ascending=False,kind='stable').head(30)
  assert len(pool)==30
  for i,g in enumerate(pool.index):
   marker.append(dict(tissue=t,gene=g,rank=i+1,median_CPM=keep.at[g,t],max_other=others.at[g],log2_margin=pool[g]))
 return keep,pd.DataFrame(marker)
def corr(r,q):
 def rank(v):
  m=rankdata(v,axis=0)
  c=m-m.mean(axis=0)
  return c/np.linalg.norm(c,axis=0)
 return rank(r.to_numpy()).T@rank(q.to_numpy())
def assess(tr,mk,z,groups,study):
 out=[]
 limb=mk.loc[mk.tissue=='Limb_Muscle','gene']
 for mode in ['all','marker','drop11','drop_limb']:
  if mode=='all':idx=tr.index
  if mode=='marker':idx=tr.index.intersection(mk.gene)
  if mode=='drop11':idx=tr.index.difference(ext.MUSCLE)
  if mode=='drop_limb':idx=tr.index.difference(set(limb)|set(ext.MUSCLE))
  idx=idx.intersection(z.index)
  sc=corr(tr.loc[idx],z.loc[idx])
  c=pd.DataFrame(sc,index=tr.columns,columns=z.columns)
  for g in groups.unique():
   ids=groups.index[groups==g]
   scores=c[ids]
   top=scores.idxmax(axis=0)
   mus=scores.loc['Limb_Muscle']
   mean=scores.mean(axis=1).sort_values(ascending=False)
   out.append(dict(study=study,group=g,mode=mode,n_library=len(ids),genes=len(idx),
       nearest=mean.index[0],n_top_agree=(top==mean.index[0]).sum(),mean_top=mean.iloc[0],
       second=mean.index[1],mean_second=mean.iloc[1],mean_best_rho=scores.max().mean(),
       min_best_rho=scores.max().min(),max_best_rho=scores.max().max(),
       n_top_limb=(top=='Limb_Muscle').sum(),min_limb_rho=mus.min(),mean_limb_rho=mus.mean(),max_limb_rho=mus.max(),
       mean_brain_rho=mean.Brain,n_atlas_correct=(top==g).sum() if study=='atlas' else None))
 return out
def totals(z,groups,study,markers):
 rows=[]
 for t in ['Limb_Muscle','Brain','Heart','Liver','Kidney','Lung']:
  genes=markers.loc[markers.tissue==t,'gene']
  common=z.index.intersection(genes)
  for g in groups.unique():
   sub=z.loc[common,groups==g]
   pooled=sub.sum(axis=0);median=sub.median(axis=0)
   rows.append(dict(study=study,group=g,marker=t,n_markers=len(common),n_libraries=sub.shape[1],
       median_of_medians=median.median(),largest_median=median.max(),smallest_median=median.min(),median_sum=pooled.median()))
 return rows
def main(folder,dest):
 tr,test,label,sex=reference(folder)
 keep,marker=genes(tr,mapping(folder))
 ot(dest/'atlas_features.csv',marker)
 print('atlas',tr.shape,test.shape,len(keep),flush=True)
 out=[];pan=[];hand=[]
 for z,g,name in [(test,label,'atlas')]+[(ext.cpm_sym(st),st.group,st.name) for st in [*ext.load(folder),*load(folder,only=['gc'])]]:
  out+=assess(keep,marker,z,g,name)
  pan+=totals(z,g,name,marker)
  if name=='atlas':
   ix=(g=='Limb_Muscle')
   r=z.loc[:,ix];h=sex[ix]
   hand+=ext.qc_markers(r,r,'atlas_held_limb',h)
  if name=='gc':hand+=ext.qc_markers(z,z,'gc',g)
 ot(dest/'atlas_reference.csv',pd.DataFrame(out))
 ot(dest/'atlas_markers.csv',pd.DataFrame(pan))
 ot(dest/'atlas_hand.csv',pd.DataFrame(hand))
if __name__=='__main__':main(Path(sys.argv[1]),Path(sys.argv[2]))
