"""Assemble reference panels only from Kuo Table 3. Compare marker shifts using 52-week bulk muscle, leaving Eda/Eda2r/Ar out of all controls."""
from pathlib import Path
import pandas as pd,numpy as np,sys
I=Path(__file__).resolve().parent/'inputs'
folder=Path(sys.argv[1]); get=lambda k: next(folder.rglob(k))
w=pd.read_excel(get('kt3.xlsx'),sheet_name=None)
S={k:set(x.gene.dropna()) for k,x in w.items() if k!='Top25ClusterMarkers'}
x=pd.read_csv(get('GSE305395_07587-ZY_gene_expected_count.csv.gz'))
x=x[x.external_gene_name.notna() & ~x.external_gene_name.duplicated(keep=False)].set_index('external_gene_name')
x=x[[f'07587-ZY-{k}' for k in range(13,25)]]
samp=pd.read_csv(I/'gene_data.csv').query("study=='AR52'").set_index('sample').loc[x.columns]
F=samp.median_factor
z=x/F
out=[]; stats=[]; names=[]
A=S['113Q-myo'];B=S['MTJ']
for k,sg in list(S.items())+[('both',A&B),('113Q_not_MTJ',A-B),('MTJ_not_113Q',B-A),('all_other',set(x.index)-set.union(*S.values()))]:
 for threshold in [1,10,50]:
  genes=sorted((sg & set(x.index))-{'Eda2r','Eda','Ar'})
  P=x.loc[genes];P=P[P.min(axis=1)>=threshold]
  if len(P)==0:continue
  v=np.log2(P);r=np.log2(z.loc[P.index]);ctrl=v.sub(v.mean(axis=1),axis=0).median(axis=0)
  for g in ['Eda','Eda2r']:
   sc=np.log2(x.loc[g])-ctrl
   for col in x.columns:out.append([k,threshold,len(P),g,col,samp.loc[col,'arm'],sc[col]-sc.iloc[:4].mean()])
   if threshold==10 and g=='Eda' and k!='all_other':names.extend([[k,i] for i in P.index])
   for a,b in [('AR113Q','WT'),('ASO','AR113Q'),('ASO','WT')]:
    p=samp.arm==a;q=samp.arm==b
    t=r.loc[:,p].mean(axis=1)-r.loc[:,q].mean(axis=1)
    u=np.log2(z.loc[g,p]).mean()-np.log2(z.loc[g,q]).mean()
    stats.append([k,threshold,len(P),g,a,b,2**(sc[p].mean()-sc[q].mean()),2**(u-t.median()),(t<u).mean(),2**u,2**t.median()])
pd.DataFrame(names,columns=['reference','gene']).to_csv(I/'panel_members_min10.csv',index=False)
pd.DataFrame(out,columns='reference min_count n_genes target sample arm log2_relative_centered'.split()).to_csv(I/'panel_scores.csv',index=False)
pd.DataFrame(stats,columns='reference min_count n_genes target arm base fold_relative_median_reference fold_relative_median_shift percentile_target fold_target fold_median_panel'.split()).to_csv(I/'panel_ranks.csv',index=False)
