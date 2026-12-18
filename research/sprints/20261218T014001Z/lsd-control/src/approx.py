"""Two candidate contrasts from the independent muscle study."""
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats
from pathlib import Path
import sys,pandas as pd,numpy as np
def fit(y,k):
 a=y.T.copy()
 md=pd.DataFrame({'arm':['C']*k+['M']*(len(a)-k)},index=a.index)
 dd=DeseqDataSet(counts=a,metadata=md,design='~arm',n_cpus=1,quiet=True)
 dd.deseq2()
 ds=DeseqStats(dd,contrast=['arm','M','C'],n_cpus=1,quiet=True)
 ds.summary()
 print(k,*dd.obs['size_factors'].round(3),flush=True)
 return ds.results_df
def main(out):
 y=pd.read_csv('GSE230546_S22186_read_counts.txt.gz',index_col=0,sep='\t',na_filter=False)
 y=y[~y.index.duplicated(keep=False)]
 print(y.shape,flush=True)
 ol=[]; q=[]
 for k in [3,4]:
  z=fit(y,k)
  z.to_csv('fit'+str(k)+'.tsv',sep='\t')
  fc=2**z.log2FoldChange
  win=(fc>1.3)|(fc<.77)
  for a in ['Kdm1a','Acads','Echs1','Pcx','Myog','Musk','Ncam1','Prmt6','Trim63','Ddit4','Pik3r1']:
   q.append(dict(controls=k,gene=a,fold=fc[a],**z.loc[a].to_dict()))
  for name,flag in [('any_positive',y.sum(1)>0),('total',y.sum(1)>50),('any',y.max(1)>50),('mean',y.mean(1)>50),('baseMean',z.baseMean>50),('all',y.min(1)>50)]:
   x=flag&win&z.pvalue.lt(.05)
   ol.append(dict(controls=k,restriction=name,genes=flag.sum(),p05=(z.pvalue.lt(.05)&flag).sum(),p05_and_fold=x.sum(),down=(x&(fc<1)).sum(),up=(x&(fc>1)).sum(),q05_and_fold=(flag&win&z.padj.lt(.05)).sum()))
 pd.DataFrame(ol).to_csv(out/'contrasts.csv',index=False)
 pd.DataFrame(q).to_csv(out/'examples.csv',index=False,float_format='%.9g')
 print(pd.DataFrame(ol).to_string(index=False))
if __name__=='__main__': main(Path(sys.argv[1]))
