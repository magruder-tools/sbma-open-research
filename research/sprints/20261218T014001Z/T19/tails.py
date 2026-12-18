"""Upper-tail sensitivity in both reference and clinical summaries."""
import numpy as np
from scipy.stats import t
from historical import H,extrema
from sources import *
from design import cluster_design,calibrate,moment,influence,se

def conditional(d,design,which,value,cap):
 psu,groups=design
 ok=(which&d.bmi.notna()&value.notna()&(d.w>0)).to_numpy()
 x=moment(d.age.to_numpy()[ok],d.bmi.to_numpy()[ok])
 y=value.to_numpy()[ok];w=d.w.to_numpy()[ok]
 p=calibrate(w,x)
 keep=y<=cap
 mu=p[keep] @ y[keep]/p[keep].sum()
 lin=influence(keep*(y-mu)/p[keep].sum(),p,x)
 total=np.bincount(psu[ok],weights=lin,minlength=sum(len(g) for g in groups))
 return mu,se(total,groups)
def after_max(r):
 # Central rounded inputs. Removing a single maximum updates both moments.
 mu=(r.n*r.mean-r.max)/(r.n-1)
 ss=(r.n-1)*r.n*r.se**2-r.n/(r.n-1)*(r.max-r.mean)**2
 sigma=np.sqrt(ss/(r.n-2))
 return mu,sigma/np.sqrt(r.n-1)
def run(path):
 b={r['test']:r for r in extrema()}
 rows=[]
 for plan in ['HI','P','L']:
  d=pd.concat([cycle(z,path) for z in plan],ignore_index=True)
  des=cluster_design(d)
  for r in H.itertuples(index=False):
   if 'LBX'+r.test not in d:continue
   y=d['LBX'+r.test]
   for w,m in [('all',d.base),('AM8',d.base&d.PHDSESN.eq(0)&(d.fast>=8))]:
    q,err=conditional(d,des,m,y,r.normal_hi)
    ref,ref_se=conditional(d,des,m,y,np.inf)
    mu,s=after_max(r)
    v=ref_se**2;u=s*s
    df=(v+u)**2/(v*v/15+u*u/(r.n-2))
    h=t.ppf(.975,df)*np.sqrt(v+u)
    rows.append(dict(cycle=plan,test=r.test,window=w,reference=ref,ref_se=ref_se,
       reference_with_same_cutoff=q,ref_cut_se=err,
       kept_gap_min=b[r.test]['retained_min']-q,kept_gap_max=b[r.test]['retained_max']-q,
       case_mean_minus_max=mu,case_se_minus_max=s,one_deletion_gap=mu-ref,
       one_deletion_lo=mu-ref-h,one_deletion_hi=mu-ref+h))
 put('tail_comparison',rows)
if __name__=='__main__':
 import sys
 run(sys.argv[1] if len(sys.argv)>1 else None)
