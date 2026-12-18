"""Aggregate-only conservative overlap bounds for T16. No participant records."""
import numpy as np
from pathlib import Path
from math import floor, ceil
from csv import DictReader,writer
from scipy.optimize import linprog
base=Path(__file__).resolve().parent
with (base/'measurements.csv').open() as f:
 data={(r['visit'],r['arm'],r['metric']):{k:float(v) for k,v in r.items() if k.startswith('change_') or k=='n'} for r in DictReader(f)}

def restrictions(v, metric, arm, visit='144'):
 # Constraints on frequencies over a half-point Borg or metre grid.
 # At rank p*n use inequalities rather than assuming a specific interpolation.
 d=data[visit,arm,metric]; n=int(d['n'])
 q=d['change_m']; sd=d['change_sd']
 eps=.05 if metric=='walk_m' else .005
 ds=eps/10
 x0,x1=q-eps,q+eps
 y0,y1=(n-1)*(sd-ds)**2+n*min(0 if x0*x1<=0 else x0*x0,x1*x1),(n-1)*(sd+ds)**2+n*max(x0*x0,x1*x1)
 yield v,n*x0,n*x1
 yield v**2,y0,y1
 for k in ('min','max'):
  yield (v==d['change_'+k]).astype(float),1,n
 for pt,k in [(0.25,'q25'),(.50,'med'),(.75,'q75')]:
  yield (v<=d['change_'+k]).astype(float),floor(pt*n),n
  yield (v>=d['change_'+k]).astype(float),floor((1-pt)*n),n

def grid(metric,arm,visit='144'):
 d=data[visit,arm,metric]
 return np.arange(d['change_min'], d['change_max']+.001,1 if metric=='walk_m' else .5)

def bounds(obj,restr,n=88):
 x=np.asarray(obj,float)
 z,low,high=map(np.array,zip(*restr))
 c=np.vstack([z,-z]); b=np.r_[high,-low]+1e-8
 def solve(sign):
  r=linprog(sign*x,c,b,np.ones((1,len(x))),[n],bounds=(0,None),method='highs')
  if not r.success:raise ValueError(r.message)
  return sign*r.fun
 lo,hi=solve(1),solve(-1)
 return [ceil(lo-1e-6),floor(hi+1e-6)]

def overlap(arm):
 m=('pre','post','increment')
 z=np.array([(a,b,b-a) for a in grid(m[0],arm) for b in grid(m[1],arm) if b-a in grid(m[2],arm)]).T
 r=[v for y,k in zip(z,m) for v in restrictions(y,k,arm)]
 a,b,c=z
 events={'pre_ge1':a>=1,'post_ge1':b>=1,'increment_ge1':c>=1,'post_and_pre_ge1':(a>=1)&(b>=1),
 'post_and_increment_ge1':(b>=1)&(c>=1),'post_ge1_increment_le0':(b>=1)&(c<=0),
 'post_and_pre_gt0':(a>0)&(b>0),'post_and_increment_gt0':(b>0)&(c>0),'pre_gt0_inc_le0':(a>0)&(c<=0),
 'post_ge1_inc_lt1':(b>=1)&(c<1),'post_ge1_pre_le0':(b>=1)&(a<=0)}
 for name,x in events.items():
  yield [arm,name,*bounds(x,r)]
 w=grid('walk_m',arm)
 r=list(restrictions(w,'walk_m',arm))
 for cutoff in (1,25,37):
  yield [arm,'walk_loss_ge'+str(cutoff),*bounds(w<=-cutoff,r)]

if __name__=='__main__':
 with (base/'overlap.csv').open('w',newline='') as f:
  w=writer(f,lineterminator='\n')
  w.writerow(['arm','event','n_min','n_max'])
  for arm in ('A','P'): w.writerows(overlap(arm))

def early_restrictions(v,metric,arm):
 # LP on two groups of counts, the later observed subset and its complement
 n=int(data['End',arm,metric]['n'])
 z=np.r_[v,v]
 yield from restrictions(z,metric,arm,'End')
 yield np.r_[np.ones(len(v)),np.zeros(len(v))],88,88

def early_bounds(metric,arm):
 v=grid(metric,arm,'End')
 z,lo,hi=map(np.array,zip(*early_restrictions(v,metric,arm)))
 n=int(data['End',arm,metric]['n'])
 def solve(sign):
  r=linprog(sign*np.r_[v,v*0],np.vstack([z,-z]),np.r_[hi,-lo]+1e-8,np.ones((1,2*len(v))),[n],method='highs')
  if not r.success: raise ValueError(r.message)
  return sign*r.fun/88
 eps=.05 if metric=='walk_m' else .005
 d=data['144',arm,metric]['change_m']
 return [d-eps-solve(-1),d+eps-solve(1)]
