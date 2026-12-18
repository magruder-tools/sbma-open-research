"""Stratified, clustered SEs for survey means calibrated to external moments."""
import numpy as np
from scipy.special import logsumexp
from scipy.stats import t
def calibrate(w,x,tol=1e-10):
 """Exponential tilting to target zero moments. Includes a normalized intercept."""
 w=w/w.sum()
 if not x.shape[1]:return w
 a=np.zeros(x.shape[1]);logw=np.log(np.maximum(1e-300,w))
 for _ in range(120):
  eta=logw+x @ a
  p=np.exp(eta-logsumexp(eta));g=p @ x
  if abs(g).max()<tol:return p
  h=x.T @ (p[:,None]*x)-np.outer(g,g)
  step=np.linalg.solve(h,g)
  # Backtrack Newton steps until the log-partition decreases.
  for k in range(40):
   aa=a-step*2**(-k)
   if logsumexp(logw+x @ aa)<logsumexp(eta)+1e-14:break
  a=aa
 raise RuntimeError("Calibration did not converge")
def moment(age,bmi,kind='both',targets=(53,10,28,5)):
 age_mean,age_sd,bmi_mean,bmi_sd=targets
 a=(age-age_mean)/age_sd;b=(bmi-bmi_mean)/bmi_sd
 x=np.column_stack([a,a*a-1,b,b*b-1])
 return x[:,{'none':[],'age':[0,1],'means':[0,2],'both':[0,1,2,3]}[kind]]
def influence(y,p,x):
 z=y-p @ y
 if x.shape[1]:z=z-x @ np.linalg.solve(x.T @ (p[:,None]*x),x.T @ (p*z))
 return p*z
def cluster_design(df):
 """Build incidence of masked sampling units, retaining zeros outside domains."""
 design=df[['cycle','s','u']].drop_duplicates().sort_values(['cycle','s','u']).copy()
 design['psu']=np.arange(len(design))
 ids=df[['cycle','s','u']].merge(design,how='left',sort=False).psu.to_numpy()
 assert len(ids)==len(df) and np.isfinite(ids).all()
 groups=[g.psu.to_numpy() for _,g in design.groupby(['cycle','s'])]
 return ids,groups
def se(z,groups):
 return np.sqrt(sum(len(g)/(len(g)-1)*sum((z[g]-z[g].mean())**2) for g in groups))
def estimate(d,design,weight,value,mask,kind='both',targets=(53,10,28,5),jk=False):
 ok=(mask&(weight>0)&value.notna()&d.age.notna()).to_numpy()
 if kind in ('both','means'):ok &= d.bmi.notna().to_numpy()
 age=d.age.to_numpy()[ok];bmi=d.bmi.to_numpy()[ok]
 y=value.to_numpy()[ok];w=weight.to_numpy()[ok]
 if len(y)<100:raise ValueError('Sparse subgroup outside reporting plan')
 x=moment(age,bmi,kind,targets)
 p=calibrate(w,x)
 psu,groups=design
 ids=psu[ok];size=sum(len(g) for g in groups)
 count=np.bincount(ids,minlength=size)
 # Degrees of freedom in the sampled domain. All original PSUs enter variance.
 df=sum(max(0,np.count_nonzero(count[g])-1) for g in groups)
 assert df>1
 total=np.bincount(ids,weights=influence(y,p,x),minlength=size)
 mu=p @ y;sd=se(total,groups);h=t.ppf(.975,df)*sd
 assert abs(total.sum())<1e-7
 summary=dict(n=len(y),n_eff=1/(p @ p),max_weight=p.max(),df=df,mean=mu,se=sd,lo=mu-h,hi=mu+h,
              age=p @ age,age_sd=np.sqrt(p @ (age-p @ age)**2),
              bmi=p @ bmi if np.isfinite(bmi).all() else np.nan,
              bmi_sd=np.sqrt(p @ (bmi-p @ bmi)**2) if np.isfinite(bmi).all() else np.nan)
 if jk:
  reps=[];f=[]
  for group in groups:
   m=len(group);wg=w.copy();wg[np.isin(ids,group)]*=m/(m-1)
   for i in group:
    keep=ids!=i
    reps.append(calibrate(wg[keep],x[keep]) @ y[keep])
    f.append((m-1)/m)
  reps=np.asarray(reps)
  summary['se_jk']=np.sqrt(f @ ((reps-mu)**2))
  summary['max_leave_psu_shift']=abs(reps-mu).max()
 return summary,total
