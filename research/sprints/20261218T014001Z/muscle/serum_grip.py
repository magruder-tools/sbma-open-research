"""M07 follow-up. What changes if grip or a second functional measure enters the model?"""
from pathlib import Path
import sys
import numpy as np,pandas as pd
from scipy.stats import t
from serum import EPS,two_sided,unpack
from train import ot
from score import holm
import serum_certificate as exact
def adding(estimate):
 groups=estimate[estimate.t_known].set_index('outcome')
 q=groups.loc['modified_QMG']
 out=[]
 for key,g in groups.drop(index='modified_QMG').iterrows():
  small=min(abs(q.rounded_low),abs(q.rounded_high))-1.e-7;big=max(abs(g.rounded_low),abs(g.rounded_high))+1.e-7
  assert small>big
  minimum=np.sqrt((q.alst_adjusted**2-g.alst_adjusted**2)/(1-g.alst_adjusted**2))
  lower=np.sqrt((small**2-big**2)/(1-big**2))
  out.append(dict(additional=key,n=65,r_target_after_ALST=q.alst_adjusted,r_additional_after_ALST=g.alst_adjusted,
       abs_lower=minimum,abs_lower_rounding=lower,p_upper=two_sided(lower,65,2)))
 v=pd.DataFrame(out);v['holm_3_upper']=holm(v.p_upper.to_numpy())
 return v
def check(covariates,q,h,desired):
 # Conditional on ALST and cystatin C, compare squared X-Y and X-grip partial correlations.
 # The final lower bound after adding grip is sqrt((r_XY^2-r_XG^2)/(1-r_XG^2)).
 t,r,a,b,f,g,c=covariates
 rem=exact.one_minus_square(q)
 def project(x,y):
  z=exact.sub(exact.scale(y),exact.mul(q,x))
  return z,exact.sub(exact.mul(exact.one_minus_square(x),rem),exact.sq(z))
 z,dx=project(t,h);s,dy=project(a,b);p,dg=project(g,c)
 m=exact.sub(exact.mul(exact.sub(exact.scale(r),exact.mul(t,a)),rem),exact.mul(z,s))
 n=exact.sub(exact.mul(exact.sub(exact.scale(f),exact.mul(t,g)),rem),exact.mul(z,p))
 if min(dx[1],dy[1],dg[1])<0:return True
 if m[0]<=0:return False
 lb=exact.sq(m)[0]*dg[0]-exact.sq(n)[1]*dy[1]
 ub=dy[1]*(dx[1]*dg[1]-exact.sq(n)[0])
 if ub<=0:return True
 return lb*1000**2>desired**2*ub
def certify(bound,goal):
 sources=exact.inputs();m=exact.D*bound//100
 stack=[((-m,m),(-m,m))]
 volume=0;seen=0
 while stack:
  q,h=stack.pop();seen+=1
  assert seen<100000
  if check(sources,q,h,goal):
   volume+=(q[1]-q[0])*(h[1]-h[0]);continue
  a=(q[0]+q[1])//2;b=(h[0]+h[1])//2
  assert min(q[1]-q[0],h[1]-h[0])>=2
  stack.extend((x,y) for x in [(q[0],a),(a,q[1])] for y in [(h[0],b),(b,h[1])])
 assert volume==(2*m)**2
 return dict(q_h_absolute_limit=bound/100,certified_abs_lower=goal/1000,integer_boxes=seen)
def example(ds):
 # Positive-definite completion of the published correlations. This does not impose nonlinear relations.
 s,d=unpack(ds)
 d=d.drop(index='Walk')
 for row in ds[(ds.source=='TabS1')&(ds.n==65)].itertuples():
  z=t.isf(row.p/2,63);u=np.sign(row.r)*z/np.sqrt(z*z+63)
  assert abs(u-row.r)<EPS
  d.loc[row.outcome,'CysC']=u
 q=h=.45
 v=np.array([[1,s,q],[s,1,h],[q,h,1]])
 e=d[['ALST','Creatinine','CysC']].to_numpy()
 p=d.Cr_CysC.to_numpy()
 y=e @ np.linalg.solve(v,e.T)
 np.fill_diagonal(y,1.)
 ix=d.index.get_loc('Grip');j=d.index.get_loc('modified_QMG')
 z=e[:,[0,2]]
 reduced=np.linalg.inv(v[[0,2]][:,[0,2]])
 resid=e[:,1]-z @ reduced @ np.array([s,h])
 base=z @ reduced @ z.T
 # Choose the grip-QMG covariance to give zero after removing ALST, CysC, and grip.
 y[ix,j]=y[j,ix]=base[ix,j]+resid[j]/resid[ix]*(1-base[ix,ix])
 start=np.block([[v,e.T],[e,y]])
 # Extend to include reported Pearson correlations with the creatinine/cystatin C ratio.
 center=p @ np.linalg.solve(y,e)
 extra=v-e.T @ np.linalg.solve(y,e)
 shift=extra[:,1]/np.sqrt(extra[1,1])*np.sqrt(1-p @ np.linalg.solve(y,p))
 cross=np.r_[center+.8*shift,p]
 matrix=np.block([[start,cross[:,None]],[cross[None,:],np.ones((1,1))]])
 names=['ALST','Creatinine','CysC',*d.index,'Cr_CysC']
 result=pd.DataFrame(matrix,index=names,columns=names)
 assert min(np.linalg.eigvalsh(matrix))>.03
 subset=[1,3+j,0,2,3+ix]
 precision=np.linalg.inv(matrix[subset][:,subset])
 assert abs(precision[0,1])<1e-9
 for row in ds[ds.n==65].itertuples():
  assert abs(result.loc[row.measure,row.outcome]-row.r)<EPS
 return result.rename_axis('hypothetical').reset_index()
def main(folder,dest):
 src=pd.read_csv(Path(__file__).resolve().parent/'serum_pairs.csv')
 panels=adding(pd.read_csv(dest/'serum_partial.csv'))
 ot(dest/'serum_performance.csv',panels)
 ot(dest/'serum_grip_example.csv',example(src))
 ot(dest/'serum_grip_certificate.csv',pd.DataFrame([certify(25,220),certify(30,190)]))
if __name__=='__main__':main(Path(sys.argv[1]),Path(sys.argv[2]))
