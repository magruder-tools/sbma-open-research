"""Report RNA marker counts for each condition; never export reads."""
from pathlib import Path
import sys,numpy as np,pandas as pd
from scipy.stats import spearmanr
from train import ot
from interventions import MUSCLE,YGENES
def main(raw,dest):
 p=pd.read_csv(raw)
 assert len(p)==44*12 and p.run.nunique()==12
 assert p.reads.eq(100000).all()
 assert (p.strict_hits<=p.hits).all() and p.groupby('marker').unique_31mers.nunique().eq(1).all()
 genes=list(p.marker.unique())
 current={'muscle':MUSCLE,'Y_markers':YGENES}
 current.update({g:[g] for g in genes})
 out=[]
 for k,st in p.groupby('group'):
  for metric,sel in current.items():
   s=st[st.marker.isin(sel)]
   ar=s.groupby('run').agg(hits=('hits','sum'),strict_hits=('strict_hits','sum'),reads=('reads','first'))
   assert len(ar)*len(sel)==len(s)
   out.append(dict(group=k,metric=metric,libraries=len(ar),prefix_reads=ar.reads.sum(),
         genes_with_reference=s.loc[s.unique_31mers>0,'marker'].nunique(),hits=ar.hits.sum(),
         mean_per100k=ar.hits.mean(),min_per100k=ar.hits.min(),max_per100k=ar.hits.max(),
         strict_hits=ar.strict_hits.sum(),strict_mean_per100k=ar.strict_hits.mean()))
 table=pd.DataFrame(out)
 ot(dest/'raw_identity.csv',table)
if __name__=='__main__':main(Path(sys.argv[1]),Path(sys.argv[2]))
