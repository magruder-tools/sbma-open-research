"""M07. Common unreported covariates must satisfy every residual correlation inequality."""
from pathlib import Path
import sys,math,itertools
import numpy as np,pandas as pd
from scipy.stats import t
from serum import unpack,EPS,partial,two_sided
from train import ot
TINY=1e-10
def interval_product(x,y,z,t):
 terms=[x*z,x*t,y*z,y*t]
 return np.minimum.reduce(terms),np.maximum.reduce(terms)
def maxabs(lo,hi):return np.maximum(abs(lo),abs(hi))
def minabs(lo,hi):return np.maximum(0,np.maximum(lo,-hi))
def inputs(ds):
 s,d=unpack(ds)
 d=d.drop(index='Walk')
 r,a,b=[d[k].values[:,None] for k in ['Creatinine','ALST','CysC']]
 return d.index,s,r,a,b
def intervals(ds,tolerance=EPS,step=.0001):
 labels,s,r,a,b=inputs(ds)
 g=list(labels).index('Grip')
 m,n=abs(a[g,0]),abs(b[g,0])
 abs_limit=(m+tolerance)*(n+tolerance)+math.sqrt((1-(m-tolerance)**2)*(1-(n-tolerance)**2))
 assert abs_limit<.90
 grid=np.linspace(-.90,.90,1+round(1.80/step))
 qlo=grid[None,:-1];qhi=grid[None,1:]
 # Bound u_i and v_i over the entire rounding box and the current q interval.
 def divide_subtract(x,y,zlo,zhi):
  lo,hi=interval_product(y-tolerance,y+tolerance,zlo,zhi)
  mind=np.sqrt((1-(abs(y)+tolerance)**2)*(1-maxabs(zlo,zhi)**2))
  maxd=np.sqrt((1-(abs(y)-tolerance)**2)*(1-minabs(zlo,zhi)**2))
  assert mind.min()>0
  l,h=interval_product(x-tolerance-hi,x+tolerance-lo,1/maxd,1/mind)
  return l-TINY,h+TINY
 u0,u1=divide_subtract(r,a,s-tolerance,s+tolerance)
 v0,v1=divide_subtract(b,a,qlo,qhi)
 valid=((v0<=1)&(v1>=-1)).all(axis=0)
 v0,v1=[np.clip(value,-1,1) for value in [v0,v1]]
 # For each outcome residualized on A, the 3-by-3 correlation determinant is nonnegative.
 um=minabs(u0,u1);vm=minabs(v0,v1)
 span=np.sqrt((1-um**2)*(1-vm**2))
 low,high=interval_product(u0,u1,v0,v1)
 w0=np.maximum((low-span).max(axis=0)-TINY,-1)
 w1=np.minimum((high+span).min(axis=0)+TINY,1)
 valid &= w0<=w1
 return labels,qlo.ravel(),qhi.ravel(),valid,u0,u1,v0,v1,w0,w1
def lower(um,v,w):
 # Minimize f=(u-vw)/sqrt((1-v^2)(1-w^2)) over [0,V]x[0,W], u=smallest |u|.
 # Return 0 if even the sign is uncertain in the rectangular enclosure.
 good=um>v*w+TINY
 lo=np.zeros_like(v)
 edge_v=good&(v<=um*w)
 edge_w=good&(w<=um*v)
 corner=good&~(edge_v|edge_w)
 with np.errstate(divide='ignore',invalid='ignore'):
  a=np.sqrt(np.maximum(0,(um**2-v**2)/(1-v**2)))
  b=np.sqrt(np.maximum(0,(um**2-w**2)/(1-w**2)))
  c=(um-v*w)/np.sqrt((1-v**2)*(1-w**2))
 lo[edge_v]=a[edge_v];lo[edge_w]=b[edge_w];lo[corner]=c[corner]
 assert np.isfinite(lo).all()
 return np.maximum(0,lo-TINY)
def enclose(ds):
 out=[]
 for tol in [0,EPS,.001]:
  for step in [.001,.0001]:
   keys,l,h,keep,u0,u1,v0,v1,w0,w1=intervals(ds,tol,step)
   low=lower(minabs(u0,u1),maxabs(v0,v1),maxabs(w0,w1)[None,:])
   for i,k in enumerate(keys):
    for maxq in [.5,.90]:
     use=keep&(l<=maxq+TINY)&(h>=-maxq-TINY)
     assert any(use)
     lb=low[i,use].min();arg=np.where(use)[0][low[i,use].argmin()]
     out.append(dict(outcome=k,tolerance=tol,q_step=step,q_domain=maxq,q_min=l[use].min(),q_max=h[use].max(),
          possible_bins=int(use.sum()),abs_lower=lb,worst_bound_q_low=l[arg],worst_bound_q_high=h[arg],
          p_upper=two_sided(lb,65,2)))
 return pd.DataFrame(out)
def matrix_example(ds):
 # Hypothetical Pearson completions only. No raw records, no nonlinear ratio assumption.
 s,d=unpack(ds);d=d.drop(index='Walk')
 for z in ds[ds.source=='TabS1'].itertuples():
  if z.outcome not in d.index:continue
  # Select a value within the printed precision that also reproduces the cystatin C test P.
  y=t.isf(z.p/2,63)
  d.loc[z.outcome,'CysC']=np.sign(z.r)*y/np.sqrt(63+y*y)
  assert abs(d.loc[z.outcome,'CysC']-z.r)<EPS
 a,r,b,p=[d[k].to_numpy() for k in ['ALST','Creatinine','CysC','Cr_CysC']]
 names=['ALST','Creatinine','CysC',*d.index,'Cr_CysC']
 matrices=[];results=[]
 for goal,q in [('SBMAFRS',.78),('ALSFRS-R',.775),('Grip',-.45),('modified_QMG',-.738)]:
  i=d.index.get_loc(goal)
  u=partial(r[i],a[i],s);v=partial(b[i],a[i],q)
  w=u/v if goal!='modified_QMG' else .74
  h=s*q+w*np.sqrt((1-s*s)*(1-q*q))
  vv=np.array([[1,s,q],[s,1,h],[q,h,1]])
  e=np.c_[a,r,b]
  proj=e @ np.linalg.inv(vv) @ e.T
  y=proj+np.diag(1-proj.diagonal())
  mat=np.block([[vv,e.T],[e,y]])
  loc=p @ np.linalg.solve(y,e)
  offset=vv-e.T @ np.linalg.inv(y) @ e
  extra=offset[:,1]/np.sqrt(offset[1,1])*np.sqrt(1-p @ np.linalg.solve(y,p))
  letter=np.r_[loc+extra*.8,p]
  full=np.block([[mat,letter[:,None]],[letter[None,:],np.ones((1,1))]])
  minimum=min(np.linalg.eigvalsh(full))
  assert minimum>1e-5
  use=[1,3+i,0,2]
  precision=np.linalg.inv(full[use][:,use])
  estimate=-precision[0,1]/np.sqrt(precision[0,0]*precision[1,1])
  assert abs(estimate-partial(u,v,w))<1e-10
  if goal!='modified_QMG':assert abs(estimate)<1e-9
  for k,row in enumerate(full):
   matrices.append(dict(hypothetical_goal=goal,variable=names[k],**dict(zip(names,row))))
  results.append(dict(hypothetical_goal=goal,ALST_CysC=q,Cr_CysC_raw=h,Cr_CysC_given_ALST=w,
    min_eigenvalue=minimum,Cr_outcome_given_both=estimate))
 return pd.DataFrame(matrices),pd.DataFrame(results)
def main(folder,dest):
 ds=pd.read_csv(Path(__file__).resolve().parent/'serum_pairs.csv')
 bounds=enclose(ds)
 ot(dest/'serum_joint_feasible.csv',bounds)
 matrices,stats=matrix_example(ds)
 ot(dest/'serum_hypothetical.csv',matrices);ot(dest/'serum_hypothetical_checks.csv',stats)
if __name__=='__main__':main(Path(sys.argv[1]),Path(sys.argv[2]))
