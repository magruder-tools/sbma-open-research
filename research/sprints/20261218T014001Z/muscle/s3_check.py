"""M03 Figure S3. Independent circular-template check, diagnosis-constrained randomization, pixel bounds."""
import math,io,sys,itertools
from zipfile import ZipFile
from pathlib import Path
import numpy as np,pandas as pd
from PIL import Image
from scipy.signal import correlate2d
from scipy.stats import pearsonr,spearmanr,t
from acquire import get
from train import ot
import figure_s3

def template_centers(folder):
 # Search the plotting area with a circular disk or hollow ring template. No connected components.
 with ZipFile(get('hijikata',folder)) as archive:
  arr=np.asarray(Image.open(io.BytesIO(archive.read('word/media/image3.png'))).convert('RGB')).astype(float)
 red,green,blue=np.moveaxis(arr,2,0)
 yy,xx=np.indices(red.shape)
 p=np.arange(-6,7)
 rad=np.sqrt(p[:,None]**2+p[None,:]**2)
 valid=(xx>=75)&(xx<=385)&(yy>=94)&(yy<=326)
 selections=[]
 for j,weight in enumerate([255-arr.max(axis=2),blue-red,red-blue]):
  template=np.clip(5-rad,0,1)
  if j==0:template-=2*np.clip(3-rad,0,1)
  else:template-=.35*(rad>=5)
  results=correlate2d(np.maximum(weight,0),template,mode='same')
  results[~valid]=-1e6
  pts=[]
  for _ in range(3):
   r,c=np.unravel_index(np.argmax(results),results.shape)
   def fit(u,v,w):
    assert u+w<2*v
    return (u-w)/2/(u+w-2*v)
   cx=c+fit(*results[r,c-1:c+2]);cy=r+fit(*results[r-1:r+2,c])
   pts.append([cx,-cy])
   results[(xx-c)**2+(yy-r)**2<7**2]=-1e6
  selections.extend(pts)
 return np.array(selections)

def paired_error(a,b):
 err=[]
 for k in range(3):
  s=a[k*3:k*3+3];u=b[k*3:k*3+3]
  err.append(min(abs(s-u[list(order)]).max() for order in itertools.permutations(range(3))))
 return max(err)
def correlation(t):
 def center(a):return a-a.mean()
 def cor(a,b):return np.dot(a,b)/math.sqrt(np.dot(a,a)*np.dot(b,b))
 def perm(blocks):
  for p in itertools.product(*[list(itertools.permutations(z)) for z in blocks]):
   yield np.concatenate(p)
 x,y=t.T
 u=np.concatenate([center(a) for a in np.split(x,3)])
 v=np.concatenate([center(a) for a in np.split(y,3)])
 r=cor(u,v)
 rand=[cor(u,z) for z in perm(np.split(v,3))]
 p=np.mean(np.abs(rand)>=abs(r)-1e-9)
 return cor(center(x),center(y)),r,p
def permutation_stats(t0):
 x,y=t0.T
 idx=figure_s3.permutations()
 raw=x-x.mean();resp=y-y.mean()
 pooled=(resp[idx]@raw)/np.linalg.norm(raw)/np.linalg.norm(resp)
 threshold=math.sqrt(t.ppf(.975,7)**2/(7+t.ppf(.975,7)**2))
 high=int((np.abs(pooled)>threshold).sum())
 q=[]
 for p in [0,1,2]:
  block=t0[3*p:3*p+3]
  x,y=block.T
  rank=spearmanr(x,y).statistic
  q.append((rank,np.mean([abs(spearmanr(x,z).statistic)>=abs(rank)-1e-10 for z in itertools.permutations(y)])))
 return dict(allocations=len(idx),min_pooled_r=pooled.min(),mean_pooled_r=pooled.mean(),
    max_pooled_r=pooled.max(),pooled_r05_threshold=threshold,n_pass_pooled_threshold=high,
    spearman_control=q[0][0],spearman_ALS=q[1][0],spearman_SBMA=q[2][0],
    exact_rank_control=q[0][1],exact_rank_ALS=q[1][1],exact_rank_SBMA=q[2][1])
def bounded(t0,d):
 # For fixed x, extrema over y are analytic. A bounded multilinear form attains extrema at box corners.
 x,y=t0.T
 n=len(x);corners=np.array(list(itertools.product([-d,d],repeat=n)))
 total,within,between=figure_s3.operators()
 def limits(v):
  big=x+corners
  a=big@v
  lo=a@y-d*abs(a).sum(axis=1);hi=a@y+d*abs(a).sum(axis=1)
  return np.array([lo.min(),hi.max()])
 def norm(z,v):
  return np.array([np.linalg.norm(v@z)-math.sqrt(n)*d,np.linalg.norm(v@z)+math.sqrt(n)*d])
 def interval(num,den):
  assert min(den)>0
  vals=np.array(num)[:,None]/np.array(den)[None,:]
  return [vals.min(),vals.max()]
 den=limits(total);num=limits(within)
 lo,hi=interval(num,norm(x,within)*norm(y,within))
 d1,d2=interval(num,den)
 threshold=max(abs(num))
 n_min=n_max=0
 for k,idx in enumerate(figure_s3.permutations()):
  # x' (within ' P) y where P exchanges indices only within diagnosis
  cap=limits(within @ np.eye(9)[idx])
  n_min+=int((k==0) or (cap[0]>threshold) or (cap[1]<-threshold))
  n_max+=int((k==0) or (max(abs(cap))>=max(0,num[0],-num[1])))
 return dict(pixel_radius=d,r_within_lower=max(-1,lo),r_within_upper=min(1,hi),
    between_share_lower=1-d2,between_share_upper=1-d1,n_extreme_min=n_min,n_extreme_max=n_max,
    p_within_lower=n_min/216,p_within_upper=n_max/216)
def main(folder,dest):
 t0=figure_s3.centers(folder,'weighted')
 v=template_centers(folder)
 err=paired_error(v,t0)
 assert err<1,err
 assert abs(figure_s3.perturb(t0)['r_all']-.776)<.002
 r,u,p=correlation(v)
 a,b,c=correlation(t0)
 assert np.isclose(c,figure_s3.perturb(t0)['p_within'])
 ot(dest/'hijikata_permutations.csv',pd.DataFrame([dict(template_r=r,template_adjusted=u,template_p=p,
       max_template_pixel_shift=err,**permutation_stats(t0))]))
 ot(dest/'hijikata_bounds.csv',pd.DataFrame([bounded(t0,radius) for radius in (.5,1.,2.)]))
if __name__=='__main__':main(Path(sys.argv[1]),Path(sys.argv[2]))
