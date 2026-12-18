"""Recover condition membership in GSE193539 using held-out source contrasts."""
import sys,itertools
from pathlib import Path
import numpy as np,pandas as pd
from scipy import stats
from train import ot,mapping
from acquire import get
from matrices import ens
LABELS=['WT','disease','treated']
PAIRS=[(1,0),(2,0),(2,1)]
EXCLUDE='Chrng Chrne Slc6a8 B2m Ar Gapdh Acta1 Ttn Des Eda2r Bmp7 Kdm1a Prmt6 Gamt Ckm Gatm Ckmt2'.split()
def tables(folder):
 f=pd.read_excel(get('amirdata',folder),sheet_name=None)
 out=[]
 for i,(key,a) in enumerate(f.items()):
  d=a.set_index('ensembl_gene_id');assert d.index.is_unique and not d.index.hasnans
  out.append(d)
 assert list(f.keys())==['DEGs_AR100Q_vs_WT','DEGs_AR100Q amiR_vs_WT','DEGs_AR100Q amiR_vs_AR100Q','Rescued genes','DEGs_WT amiR_vs_WT']
 return out
def read(folder):
 x,y=[pd.read_csv(get(n,folder),sep='\t',index_col=0) for n in ('amir','amirnorm')]
 assert x.index.equals(y.index) and x.columns.equals(y.columns)
 assert x.index.is_unique and x.columns.is_unique and (x>=0).all().all()
 ln=np.log(x[(x>0).all(axis=1)])
 sf=np.exp(ln.sub(ln.mean(axis=1),axis=0).median())
 assert np.max(np.abs(y-np.log2(x/sf+1)).to_numpy())<1e-10
 return x,2**y-1
def arrangements():
 a=[]
 for w in itertools.combinations(range(12),4):
  for b in itertools.combinations(sorted(set(range(12))-set(w)),3):
   a.append([0 if i in w else 1 if i in b else 2 for i in range(12)])
 perms=np.asarray(a);assert perms.shape==(27720,12)
 return perms
def average(y,gr,i,j):
 return np.log2((y[:,gr==i].mean(axis=1)+.5)/(y[:,gr==j].mean(axis=1)+.5))
def calibrate(sheet,fs,y,names):
 out=[];excluded=set(fs.symbol)|set(EXCLUDE)
 mn=y.mean(axis=1)
 for frame,(i,j) in zip(sheet[:3],PAIRS):
  ok=(~frame.Symbol.isin(excluded))&(~frame.Symbol.fillna('').str.startswith(('Tnn','Chrn')))
  ok&=~frame.index.isin(set(fs.ens)|set(names[names.isin(excluded)].index))
  avail=mn[mn.index.isin(frame.index[ok])].sort_values(ascending=False,kind='stable')
  fit=avail.index[:200]
  val=avail.iloc[200:][avail.iloc[200:]>=20].index
  assert len(fit)==200 and len(val)>100
  def block(k):
   return y.loc[k].values,frame.loc[k,'log2FoldChange'].values
  out.append((i,j,block(fit),block(val)))
 return out
def infer(records):
 perms=arrangements()
 loss=np.zeros((2,2,len(perms)))
 for start in range(0,len(perms),300):
  g=perms[start:start+300]
  for i,j,(y,sheetfc),test in records:
   fcs=np.log2(((g==i)@y.T/(g[0]==i).sum()+.5)/((g==j)@y.T/(g[0]==j).sum()+.5))
   for sc,z in enumerate([sheetfc,np.sign(sheetfc)*np.log2(abs(sheetfc))]):
    resid=(fcs-z[None,:])**2
    for offset in range(2):
     loss[sc,offset,start:start+len(g)]+=resid[:,offset::2].sum(axis=1)
 return perms,loss
def summarize(records,perms,loss):
 rows=[];groups=[]
 for sc,key in enumerate(['log2','signed_linear']):
  sm=loss[sc].sum(axis=0)
  best,second=np.argsort(sm)[:2]
  gr=perms[best]
  groups.append(gr)
  for i,j,tr,(y,sheetfc) in records:
   fc=average(y,gr,i,j)
   published=[sheetfc,np.sign(sheetfc)*np.log2(abs(sheetfc))][sc]
   rows.append(dict(scale=key,contrast=LABELS[i]+'_'+LABELS[j],
       assignment=''.join(str(v) for v in gr),n_arrangements=len(perms),
       best_RMSE=np.sqrt(sm[best]/600),next_RMSE=np.sqrt(sm[second]/600),
       winning_halves=int((loss[sc].argmin(axis=1)==best).sum()),n_held=len(y),
       validation_rho=stats.spearmanr(fc,published).statistic,validation_r=stats.pearsonr(fc,published).statistic,
       direction_match=(np.sign(fc)==np.sign(published)).mean(),median_abs_error=np.median(abs(fc-published)),
       RMSE=np.sqrt(np.mean((fc-published)**2)),
       fitted_slope=np.dot(published,fc)/np.dot(published,published)))
 return pd.DataFrame(rows),groups

def global_holdout(sheet,fs,y,names,group):
 train=set();pool=[]
 excluded=set(EXCLUDE)|set(fs.symbol)
 for frame,(i,j) in zip(sheet[:3],PAIRS):
  good=(~frame.Symbol.isin(excluded))&(~frame.Symbol.fillna('').str.startswith(('Tnn','Chrn')))
  ids=frame.index[good].difference(set(fs.ens)|set(names[names.isin(excluded)].index))
  median=y.mean(axis=1)
  order=median[median.index.isin(ids)].sort_values(ascending=False,kind='stable')
  train.update(order.index[:200])
  pool.append((frame,i,j,order[order>=20].index))
 out=[]
 for frame,i,j,ids in pool:
  evalids=ids.difference(train)
  est=average(y.loc[evalids].values,group,i,j)
  tab=frame.loc[evalids,'log2FoldChange'].values
  out.append(dict(contrast=LABELS[i]+'_'+LABELS[j],distinct_training_genes=len(train),tested=len(evalids),
      rho=stats.spearmanr(est,tab).statistic,direction_agree=(np.sign(est)==np.sign(tab)).sum(),
      abs_median_error=np.median(np.abs(est-tab))))
 return pd.DataFrame(out)
def main(folder,dest,features):
 x,y=read(folder)
 f=tables(folder)
 sym=ens(x,mapping(folder))
 records=calibrate(f,features,y,sym)
 p,l=infer(records)
 tab,groups=summarize(records,p,l)
 ot(dest/'assignment.csv',tab)
 ot(dest/'disjoint_check.csv',global_holdout(f,features,y,sym,groups[0]))
 return x,y,sym,f,tab,groups
if __name__=='__main__':main(Path(sys.argv[1]),Path(sys.argv[2]),pd.read_csv(Path(sys.argv[2])/'features.csv'))
