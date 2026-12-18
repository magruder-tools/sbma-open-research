"""M08. Hold out chromosomes when testing convex mixtures of reference profiles."""
from pathlib import Path
import sys
import numpy as np,pandas as pd
from scipy.optimize import minimize,brentq
from train import ot
from profile_inputs import source
from profile_similarity import getfolds,mask,make,KEY,ALT

def dist(target,fitted):
 return .5*np.square(np.sqrt(target)-np.sqrt(fitted)).sum()
def optimize(x,y):
 """Minimize squared Hellinger distance over the simplex with an explicit dual gap."""
 def fun(w):
  u=x@w
  r=np.sqrt(y/u)
  # d L / du = (1 - sqrt(y/u)) / 2
  return dist(y,u),.5*(x.T@(1-r))
 n=x.shape[1]
 fit=minimize(fun,np.ones(n)/n,method='SLSQP',jac=True,bounds=[(0.,1.)]*n,
  constraints=[{'type':'eq','fun':lambda w:w.sum()-1,'jac':lambda w:np.ones(n)}],
  options=dict(ftol=1e-12,maxiter=400))
 assert fit.success and min(fit.x)>=-1e-8 and abs(fit.x.sum()-1)<1e-8
 w=np.clip(fit.x,0,1);w/=w.sum()
 # Polish with a convex one-dimensional solve, including tiny active weights.
 for iteration in range(200):
  cost,grad=fun(w)
  if grad @ w-grad.min()<1e-6:break
  i=np.argmin(grad);j=np.argmax(np.where(w>0,grad,-np.inf))
  u=x@w;d=x[:,i]-x[:,j]
  def derivative(t):return .5*d@(1-np.sqrt(y/(u+t*d)))
  step=w[j] if derivative(w[j])<=0 else brentq(derivative,0,w[j],xtol=1e-15)
  w[i]+=step;w[j]-=step
 cost,grad=fun(w)
 # Convexity: optimum is at least cost + min(grad) - dot(w,grad).
 gap=grad @ w-grad.min()
 assert -1e-9<=gap<2e-5,(cost,gap)
 return w,cost,gap
def parts(frame,chrom):
 z=np.ascontiguousarray(frame.values+.5)
 out=[]
 for j in [0,1]:
  v=z[chrom.values%2==j]
  out.append(v/v.sum(axis=0,keepdims=True))
 return out
def evaluate(inputs,only_queries=False):
 info,item,r,q,chrom=inputs
 rows=[]
 for fold,ref,test in getfolds(inputs):
  if only_queries and fold:continue
  genes=mask(ref)[25];site=chrom.loc[genes]
  b=parts(test.loc[genes],site)
  for drop in ['none',KEY,ALT]:
   keep=info.loc[ref.columns].family.ne(drop)
   a=parts(ref.loc[genes,keep],site)
   for k,col in enumerate(test.columns):
    rec=dict(held_study=fold,query=col,expected=info.at[col,'family'] if fold else (KEY if col.startswith('W') else ALT),
     excluded=drop,groups=keep.sum(),genes=len(genes))
    for j,prefix in enumerate(['odd_test','even_test']):
     w,cost,gap=optimize(a[j],b[j][:,k])
     rec[prefix]=dist(b[1-j][:,k],a[1-j]@w)
     rec[prefix+'_train']=cost;rec[prefix+'_gap']=gap
    rec['cv_loss']=(rec['odd_test']+rec['even_test'])/2
    rows.append(rec)
 return pd.DataFrame(rows)
def summarize(fits):
 table=fits.loc[fits.excluded.eq('none'),['held_study','query','expected','genes','cv_loss']].set_index('query')
 full=fits[fits.excluded.eq('none')].set_index('query')
 for name in [KEY,ALT]:
  restricted=fits[fits.excluded.eq(name)].set_index('query')
  assert restricted.index.equals(full.index)
  for metric in ['cv_loss','odd_test','even_test']:
   table[name+'_'+metric.split('_')[0]+'_gain']=1-full[metric]/restricted[metric]
 return table.reset_index()
def main(inputs,dest):
 fit=evaluate(inputs)
 ot(dest/'profile_fits.csv',fit)
 ot(dest/'profile_improvement.csv',summarize(fit))
if __name__=='__main__':main(make(source(Path(sys.argv[1]))),Path(sys.argv[2]))
