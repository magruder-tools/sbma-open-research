"""M05b. Arithmetic falsification of a narrow two-source mixture model."""
import sys
from pathlib import Path
import numpy as np,pandas as pd
from train import ot
from interventions import load,cpm_sym,MUSCLE,YGENES
def main(folder,dest):
 st=next(s for s in load(folder) if s.name=='amir')
 x=cpm_sym(st);rows=[]
 for tag,genes in [('muscle',MUSCLE),('Y linked',YGENES),('Xist',['Xist']),('chromogranins',['Chga','Chgb'])]:
  total=x.loc[genes].sum()
  w,d,t=[total[st.group==k].to_numpy() for k in ('WT','disease','treated')]
  w_min,w_max,d_min,d_max=w.min(),w.max(),d.min(),d.max()
  lo=[];hi=[]
  for ts in t:
   # For any convex combination, minima and maxima of source groups give
   # the extremal mixture at any fixed WT fraction. Intersect inequalities.
   a,b=0.,1.
   for h,r in [(w_min-d_min,ts-d_min),(d_max-w_max,d_max-ts)]:
    if h>0:b=min(b,r/h)
    elif h<0:a=max(a,r/h)
    elif r<0:b=-1
   lo.append(a);hi.append(b)
  valid=np.asarray(lo)<=np.asarray(hi)
  rows.append(dict(panel=tag,WT_min=w_min,WT_max=w_max,disease_min=d_min,disease_max=d_max,
     treated_min=t.min(),treated_max=t.max(),n_treated=len(t),n_feasible=int(valid.sum()),
     min_required_fraction=min(np.array(lo)[valid]) if any(valid) else None,
     max_allowed_fraction=max(np.array(hi)[valid]) if any(valid) else None))
 ot(dest/'mixture.csv',pd.DataFrame(rows))
if __name__=='__main__':main(Path(sys.argv[1]),Path(sys.argv[2]))
