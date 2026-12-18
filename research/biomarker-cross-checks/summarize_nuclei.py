"""Aggregate libraries, not a new cell annotation or doublet-calling pipeline."""
import pandas as pd, numpy as np, scipy.io, gzip,tarfile,glob,sys
from pathlib import Path
root=Path(__file__).resolve().parent
src=Path(sys.argv[1])
F=pd.read_csv(src/'sn_features.gz',header=None,sep='\t')
mt=F[1].str.startswith('mt-').values
genes='Eda2r Eda Edar Rgma Megf10 Map3k14 Relb Nfkb2 Myog Ar Art3 Mstn Tnfsf12 Tnfrsf12a Fbxo32 Trim63'.split()
out=[]; q=[]; summary=[]; second=[]
wt=[7558,5931,4227]; mut=[1836,3705,3959]
with tarfile.open(src/'sn_raw.tar','r') as ar:
 for ix,f in enumerate(sorted(x for x in ar.getnames() if x.endswith('mtx.gz'))):
  lab=f.split('_')[0]; geno='WT' if ix<3 else 'AR113Q'
  X=scipy.io.mmread(gzip.GzipFile(fileobj=ar.extractfile(f))).tocsr()
  bars=gzip.GzipFile(fileobj=ar.extractfile(f.replace("matrix.mtx","barcodes.tsv"))).read().splitlines()
  assert X.shape[0]==len(F) and len(set(bars[:X.shape[1]]))==X.shape[1] and all(bars[:X.shape[1]]) and not any(bars[X.shape[1]:])
  X.eliminate_zeros()
  n=np.ravel(X.sum(axis=0));feat=X.getnnz(axis=0)
  Y=X[X.getnnz(axis=1)>=2]; genes2=Y.getnnz(axis=0)
  y=np.ravel(Y.sum(axis=0))
  m=X[mt].sum(axis=0).A1/np.maximum(n,1)
  m2=X[mt & (X.getnnz(axis=1)>=2)].sum(axis=0).A1/np.maximum(y,1)
  counts=X[mt].sum(axis=0).A1
  assert np.all(n>0) and (mt & (X.getnnz(axis=1)>=2)).sum()==13
  second.append([lab,len(n),(10*counts<=n).sum(),(10*counts<=y).sum(),int(n.sum()),int(counts.sum())])
  target=(wt+mut)[ix]
  print(lab,geno,X.shape,target,flush=True)
  for label,keep in [('as_deposited',np.ones_like(n,dtype=bool))]+[(f'paper_like_gt{t}',(genes2>t)&(genes2<4000)&(m2<=.10)) for t in [300,350,400,450,500]]:
   q.append([lab,geno,label,target,keep.sum(),keep.sum()-target,np.median(y[keep]),np.median(genes2[keep]),np.median(m[keep])*100,n[keep].sum()])
   for g in genes:
    idx=np.where(F[1]==g)[0]; assert len(idx)==1
    v=X[idx].toarray().ravel()[keep]
    out.append([lab,geno,label,g,sum(v),n[keep].sum(),keep.sum(),np.count_nonzero(v),np.mean(v>0),1e6*sum(v)/sum(n[keep])])
  for t in range(295,505):
   keep=(genes2>t)&(genes2<4000)&(m2<=.10)
   if abs(keep.sum()-target)<=1:print(t,keep.sum(),np.median(genes2[keep]),np.median(y[keep]))
  summary.append(X.sum(axis=1).A1)
pd.DataFrame(q,columns='gsm genotype set published_n n difference median_umi_after_min2 median_genes_min2 median_mito_pct library_umi'.split()).to_csv(root/'inputs/nucleus_qc.csv',index=False)
pd.DataFrame(out,columns='gsm genotype set gene count library_umi n n_positive detection cpm'.split()).to_csv(root/'inputs/nucleus_sums.csv',index=False)

pd.DataFrame(second,columns="gsm columns max_keep_10 max_keep_min2 umi mito_umi".split()).to_csv(root/"inputs/nucleus_second.csv",index=False)
