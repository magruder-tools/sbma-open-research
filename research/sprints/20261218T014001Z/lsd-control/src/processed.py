"""Check raw-column arithmetic and the first principal component without reassigning labels."""
from pathlib import Path
import pandas as pd,numpy as np,sys
x=pd.read_csv('GSE230546_S22186_read_counts.txt.gz',index_col=0,sep='\t',na_filter=False)
assert x.shape==(27041,6)
rows=[]
for label,drop in [('all',False),('exclude_target',True)]:
    z=np.log2(x/x.sum()*1e6+.5).loc[(x.mean(1)>20)&((x.index!='Kdm1a')| (not drop))].T
    u,d,v=np.linalg.svd(z-z.mean(),full_matrices=False)
    first=u[:,0]*d[0]
    first*=np.sign(first[-1])
    for j in range(6):
        rows.append(dict(panel=label,n_features=z.shape[1],sample=j+45,total=x.iloc[:,j].sum(),
         Kdm1a=x.loc['Kdm1a'].iloc[j],Kdm1a_per_million=x.loc['Kdm1a'].iloc[j]/x.iloc[:,j].sum()*1e6,
         PC1=first[j],proportion=d[0]**2/(d @ d)))
pd.DataFrame(rows).to_csv(Path(sys.argv[1])/'counts.csv',index=False,float_format='%.10g')
