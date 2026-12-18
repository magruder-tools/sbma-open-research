"""Jung et al. Aggregate figure reconstruction. No linkage between panels."""
from pathlib import Path
from scipy.optimize import linear_sum_assignment
from scipy.stats import t
import pandas as pd, numpy as np, itertools
o=Path(__file__).resolve().parent/'results'
o.mkdir(exist_ok=True)
def tab(x,name):pd.DataFrame(x).to_csv(o/(name+'.csv'),index=False,float_format='%.10g')
# Marginal score multisets, independent of horizontal positions. Panel order S3A left/right, Fig 5A left/right.
margins={('S0_Y0', 'fast'): [34, 34, 36, 37, 38, 40, 40, 40, 45], ('S0_Y0', 'slow'): [38, 39, 39, 40, 40, 40, 41, 42, 43, 43, 43, 45], ('S1_Y1', 'fast'): [24, 27, 29, 29, 33, 35, 35, 36, 41], ('S1_Y1', 'slow'): [36, 37, 37, 38, 39, 39, 40, 40, 40, 42, 43, 44]}
sds=np.array([117.3968745, 132.6821387, 132.3422694, 154.0730083])
corr=np.array([-0.116, 0.291, 0.317, 0.316])
def sy_one(key):return np.std(margins[key,'fast']+margins[key,'slow'],ddof=1)
sy=np.array([sy_one(key) for key in ['S0_Y0','S0_Y0','S1_Y1','S1_Y1']])
def score_range():
 stats=[]
 for s in [1,-1]:
  tots=ss=0
  for g in ['slow','fast']:
   def marg(k):return np.array(margins[k,g])
   a,b=marg('S0_Y0'),marg('S1_Y1')

   dif=b[:,None]-a[None,:]
   mask=dif>=-3 if g=='slow' else dif<-3
   row,col=linear_sum_assignment(np.where(mask,s*dif**2,np.inf));z=dif[row,col]
   tots+=z.sum(); ss+=z@z
  stats.append(np.sqrt((ss-tots*tots/21)/20))
 return stats
lo,hi=score_range()
# Tolerances are stress scenarios, NOT confidence intervals.
# Standard deviation Lipschitz bound: ||centered measurement error||_2/sqrt(n-1)
# <= sqrt(n/(n-1)) * max coordinate error. Printed r +/- .0005.
ranges=[]
for tol in (0,2,5,10,15):
 e=np.sqrt(21/20)*tol
 corners=np.array([(sds+z1*e)*(corr+.0005*z2)*sy for z1,z2 in itertools.product([-1,1],repeat=2)])
 low=corners.min(axis=0);high=corners.max(axis=0)
 def calc(weights,idx):
  lower=np.where(np.array(weights)>0,low,high)@weights
  upper=np.where(np.array(weights)>0,high,low)@weights
  rr=[c/(a*b) for c,a,b in itertools.product([lower,upper],[sds[idx]-e,sds[idx]+e],[lo,hi])]
  slopes=[100*c/a**2 for c,a in itertools.product([lower,upper],[sds[idx]-e,sds[idx]+e])]
  return lower,upper,min(rr),max(rr),min(slopes),max(slopes)
 for label,w,j in [('baseline_vs_change',[-1,0,1,-1],0),('change_vs_change',[1,-1,0,1],3)]:
  cmin,cmax,rmin,rmax,slmin,slmax=calc(w,j)
  ranges.append(dict(coordinate_error_ng_ml=tol,contrast=label,sd_change_min=lo,sd_change_max=hi,cov_low=cmin,cov_high=cmax,r_low=rmin,r_high=rmax,slope_low_per_100=slmin,slope_high_per_100=slmax))
tab(ranges,'clinical_bounds')
# Separate analysis of reported percent changes (Table 2). +/-0.05 rounding grid, no subgroup imputation.
def welch(u,s,v,w):
 a=s*s/9;b=w*w/12; df=(a+b)**2/(a*a/8+b*b/11)
 return (u-v,df,2*t.sf(abs(u-v)/np.sqrt(a+b),df),u-v-t.ppf(.975,df)*np.sqrt(a+b),u-v+t.ppf(.975,df)*np.sqrt(a+b))
t2=np.array([-23.8,23.2,5.5,39.6])
z=[welch(*(t2+v)) for v in itertools.product([-.05,0,.05],repeat=4)]
p=welch(*t2)
tab([dict(delta_pct_pt=p[0],df=p[1],p=p[2],ci_low=p[3],ci_high=p[4],grid_p_min=min(x[2] for x in z),grid_p_max=max(x[2] for x in z))],'s1p_welch')
from itertools import product

# Sufficient condition for inverse association after two labs on identical imaging rows.
a=.803445
d=[]
for r2 in [.40,.5,.55,.60,.62,.64,.645,.6455,.65,.70]:
 gain=max(a*a-r2,0)
 d.append([r2,a*a,gain,np.sqrt(gain/(1-r2)),r2<a*a])
pd.DataFrame(d,columns='lab_R2 lower_RGMA_alone_R2 min_extra_R2 min_abs_partial guaranteed_inverse'.split()).to_csv(o/'rgma_threshold.csv',index=False)
# Shortcut using the CK-creatinine correlation alone when earlier heatmap brackets apply.
# A convex quadratic maximized at the interval corners for fixed lab r. Require a^2 > R2.
c=[]
for x,y in product([.196515,.227975],[.715855,.720815]):
 lo,hi=sorted(np.roots([a*a,-2*x*y,x*x+y*y-a*a]));c.append([x,y,lo,hi])
assert max(q[-2] for q in c)<-.16 and min(q[-1] for q in c)>.64
pd.DataFrame(c,columns='abs_CK_MRI abs_Cr_MRI low_exclusive high_exclusive'.split()).to_csv(o/'rgma_corners.csv',index=False)
print('RGMA',a*a, max(q[-2] for q in c), min(q[-1] for q in c))
