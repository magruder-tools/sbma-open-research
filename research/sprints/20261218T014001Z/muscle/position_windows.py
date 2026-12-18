"""M09a. Test absolute transcript-end coverage and matched abundance/length alternatives."""
from pathlib import Path
import sys,itertools
import numpy as np,pandas as pd
from scipy.stats import spearmanr
from train import mapping,cpm,ot
from interventions import MUSCLE
from assignment import read
from matrices import ens
from profile_inputs import source
from profile_similarity import make,mask,ALT
from position_report import randtest
TARGETS=['Kdm1a','Prmt6','Musk','Myog','Ncam1']
def select(inputs):
 info,_,r,_,_=inputs
 ismuscle=info.loc[r.columns].family.eq(ALT)
 assert ismuscle.sum()==12 and (~ismuscle).sum()==46
 retained=r.loc[mask(r)[25]]
 a=retained.loc[:,ismuscle].quantile(.25,axis=1)
 b=retained.loc[:,~ismuscle].quantile(.90,axis=1)
 pool=pd.DataFrame({'limb_Q25':a,'other_Q90':b,'log_ratio':np.log2((a+.5)/(b+.5))})
 panel=pool[pool.limb_Q25>=10].rename_axis('symbol').reset_index().sort_values(['log_ratio','symbol'],ascending=[False,True]).head(100)
 assert not set(panel.symbol)&set(MUSCLE)
 return panel
def coverage(path,panel):
 z=pd.read_csv(path/'windows.tsv',sep='\t')
 meta=z[['run','group']].drop_duplicates().set_index('run').group
 assert len(meta)==24 and meta.index.is_unique
 pairs=[('disease','treated'),('ar45_WT','ar45_disease'),('bmp_WT','bmp_disease'),('bmp_disease','bmp_treated')]
 rows=[]
 for width,f in z.groupby('width'):
  for end in ['left','right']:
   y=f.pivot(index='gene',columns='run',values=end).fillna(0)
   for name,markers in [('external100',panel.symbol),('prior11',MUSCLE)]:
    data=y.reindex(markers,fill_value=0)
    hits=data.sum()
    shares=hits/y.sum()
    for g,h in pairs:
     a=meta[meta.eq(g)].index;b=meta[meta.eq(h)].index
     samples=list(a)+list(b)
     tested,prob=randtest(shares[samples],meta.loc[samples].eq(h))
     rows.append(dict(reference=g,contrast=h,n_reference=len(a),n_contrast=len(b),panel=name,
       width=width,end=('5prime' if end=='left' else '3prime'),
       observed_genes=data[samples].sum(axis=1).gt(0).sum(),
       hits_reference_per_100k=hits[a].mean(),hits_contrast_per_100k=hits[b].mean(),
       raw_ratio=hits[b].mean()/hits[a].mean(),share_reference=shares[a].mean(),
       share_contrast=shares[b].mean(),ratio=shares[b].mean()/shares[a].mean(),
       max_contrast_over_min_reference=shares[b].max()/shares[a].min(),allocations=tested,p=prob))
 return pd.DataFrame(rows)
def matrix(folder):
 x,_=read(folder)
 x=x.iloc[:,4:]
 names=ens(x,mapping(folder))
 ok=names.notna()&~names.duplicated(keep=False)
 z=cpm(x).loc[ok];z.index=names[ok]
 return z
def length_analysis(folder,path,panel):
 x=matrix(folder)
 lens=pd.read_csv(path/'txlength.tsv',sep='\t').set_index('gene')
 m=mapping(folder)
 ok=m.type.eq('protein_coding')&m.chrom.str.fullmatch(r'chr(?:[1-9]|1[0-9])')&~m.symbol.duplicated(keep=False)
 genes=x.index.intersection(m.symbol[ok]).intersection(lens.index)
 genes=genes[x.loc[genes].median(axis=1)>=1]
 f=np.log2(x.loc[genes]+.5)
 med=f.median(axis=1)
 L=np.log2(lens.loc[genes,'median'])
 delta=f.iloc[:,3:].mean(axis=1)-f.iloc[:,:3].mean(axis=1)
 rows=[]
 targets={'external100':list(panel.symbol),'prior11':MUSCLE,'qPCR':TARGETS,'actin':['Actb']}
 excluded=set(g for lst in targets.values() for g in lst)
 for label,idx in [('all',genes),('background',genes.difference(excluded)),('one_isoform',genes[lens.loc[genes,'transcripts'].eq(1)])]:
  q=L.loc[idx].quantile([.25,.75])
  a=delta.loc[idx[L.loc[idx]<=q.iloc[0]]]
  b=delta.loc[idx[L.loc[idx]>=q.iloc[1]]]
  rows.append(dict(set=label,n=len(idx),rho_length=spearmanr(L.loc[idx],delta.loc[idx]).statistic,
     rho_abundance=spearmanr(med.loc[idx],delta.loc[idx]).statistic,short_median=a.median(),long_median=b.median(),
     long_minus_short=b.median()-a.median()))
 by_gene=[];groups=[];pool=genes.difference(excluded)
 pcols=list(itertools.combinations(range(8),3))
 mask0=np.array([[j in q for j in range(8)] for q in pcols])
 # Match proximity using labels pooled across all eight libraries.
 folds=f.values @ (1-mask0.T)/5-f.values @ mask0.T/3
 assert np.allclose(folds[:,0],delta)
 for name,seeds in targets.items():
  residual=[];raw=[]
  for g in seeds:
   rec={'set':name,'gene':g}
   if g in genes:
    ok=((L.loc[pool]-L[g]).abs()<=.5)&((med.loc[pool]-med[g]).abs()<=1)
    idx=pool[ok];i=genes.get_loc(g)
    rec.update(transcript_length=lens.at[g,'median'],expression=med[g],candidates=len(idx),change=delta[g])
    if len(idx)>=10:
     matched=np.median(folds[genes.get_indexer(idx)],axis=0)
     adj=folds[i]-matched
     rec.update(matched_change=matched[0],excess=adj[0])
     residual.append(adj);raw.append(folds[i])
   by_gene.append(rec)
  if residual:
   stat=np.median(residual,axis=0)
   groups.append(dict(panel=name,selected=len(seeds),matched=len(residual),median_change=np.median(raw,axis=0)[0],
     median_excess=stat[0],negative_excess=np.sum(np.array(residual)[:,0]<0),allocations=len(stat),
     p=np.mean(abs(stat)>=abs(stat[0])-1e-12)))
 return pd.DataFrame(rows),pd.DataFrame(by_gene),pd.DataFrame(groups)
def main(folder,path,inputs,dest):
 panel=select(inputs)
 ot(dest/'position_panel.csv',panel)
 ot(dest/'position_windows.csv',coverage(path,panel))
 trend,targets,summary=length_analysis(folder,path,panel)
 ot(dest/'position_length.csv',trend)
 ot(dest/'position_targets.csv',targets)
 ot(dest/'position_matched.csv',summary)
if __name__=='__main__':main(Path(sys.argv[1]),Path(sys.argv[2]),make(source(Path(sys.argv[1]))),Path(sys.argv[3]))
