"""M08. Recheck W/D/T distances from log ratios and use a distinct fit in root space."""
from pathlib import Path
import sys
import numpy as np,pandas as pd
from scipy.optimize import nnls
from train import ot
import profile_similarity as ps
from profile_inputs import source

def check(inputs,dest):
 info,_,r,q,chrom=inputs
 genes=ps.mask(r)[25]
 matched=pd.read_csv(dest/'profile_query.csv').query('cycle_drop_pct==25').set_index('query')
 for key in q.columns:
  # Direct ratios, no subtraction of precomputed log vectors.
  ratios=(r.loc[genes]+.5).div(q.loc[genes,key]+.5,axis=0)
  z=np.log(ratios)/np.log(2)
  loss=(z-z.median()).abs().clip(upper=4).mean()
  assert loss.idxmin()==matched.at[key,'nearest']
  assert abs(loss.min()-matched.at[key,'best_error'])<1e-7
 fits=pd.read_csv(dest/'profile_fits.csv')
 assert len(fits)==210 and fits.filter(regex='_gap$').abs().max().max()<2e-5
 for field in ['odd_test_train','even_test_train']:
  a=fits.pivot(index='query',columns='excluded',values=field)
  assert (a.none-a.drop(columns='none').min(axis=1)).max()<2e-5
 # Directly recompute grouped Hellinger gains from tables, then check a different optimizer and geometry.
 cv=pd.read_csv(dest/'profile_improvement.csv').set_index('query')
 f=fits.pivot(index='query',columns='excluded',values='cv_loss')
 for label in [ps.KEY,ps.ALT]:
  a=1-f['none']/f[label]
  assert abs(a-cv[label+'_cv_gain']).max()<1e-6
 b=info.loc[r.columns,'family']
 records=[]
 def roots(x,phase):
  idx=genes[chrom.loc[genes].mod(2)==phase]
  v=np.array(x.loc[idx],dtype=float)+.5
  return np.sqrt(v/np.sum(v,axis=0))
 for key in q.columns:
  out=dict(query=key)
  for label in ['none',ps.KEY,ps.ALT]:
   ref=r.loc[:,b.ne(label)]
   squared=[]
   for held in [0,1]:
    fit,loss=nnls(roots(ref,1-held),roots(q[key],1-held))
    v=roots(ref,held)@fit
    squared.append(1-v@roots(q[key],held)/np.linalg.norm(v))
   out['cv_'+label]=np.mean(squared)
  for label in [ps.KEY,ps.ALT]:
   out[label+'_gain']=1-out['cv_none']/out['cv_'+label]
  records.append(out)
 ot(dest/'profile_root_check.csv',pd.DataFrame(records))
if __name__=='__main__':check(ps.make(source(Path(sys.argv[1]))),Path(sys.argv[2]))
