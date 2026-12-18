"""Secondary summaries, stress tests and a check of published intervals."""
from contrast import *
from math import hypot
def shape():
 for s,w in [(A,12),(A,24),(B,24),(B,48)]:
  base,y=R[s,0],R[s,w]
  n=y['n'];assert base['n']==n
  x,b,d=base['level_sd'],y['level_sd'],y['delta_sd']
  q=y['level']/base['level']
  cov=(x*x+b*b-d*d)/2
  rho=cov/(x*b)
  def pm(q0):
   # Pitman-Morgan test of equal marginal variances of Y and q0 X.
   r=(b*b-(q0*x)**2)/sqrt((b*b+(q0*x)**2)**2-4*(cov*q0)**2)
   return 2*t.sf(abs(r)*sqrt((n-2)/(1-r*r)),n-2)
  z=t.ppf(.975,n-2)*sqrt(1-rho**2)/sqrt(n-2)
  scale=b/x
  yield [s,w,n,q,scale,scale*(hypot(1,z)-z),scale*(hypot(1,z)+z),rho,cov/x**2,b*sqrt(1-rho**2),pm(1)]
def sensitivity():
 for s,w,n,est,lo,hi,se,l95,u95,_,_ in timing():
  if lo<=0: continue
  z=t.ppf(.975,n-1)
  for de in (1,1.5,2,3,4,8,16):
   yield [s,w,de,lo-z*se*sqrt(de),hi+z*se*sqrt(de),(lo/(z*se))**2]
def rounded():
 refs={(A,12):(-1.885,-1.423),(A,24):(-.178,.231),(A,36):(-1.786,-1.248),(A,48):(-.261,.174),
       (B,24):(-1.68,-.81),(B,48):(-.56,.26)}
 for k,(l,u) in refs.items():
  s,w=k;d=R[k];n=d['n'];m=d['delta']
  half=t.ppf(.95,n-1)*d['delta_sd']/sqrt(n)
  assert max(abs(l-(m-half)),abs(u-(m+half)))<2.1*bias(s)
  assert abs(d['level']-R[s,0]['level']-m)<.01
  yield [s,w,l,u,m-half,m+half]
def robust():
 # Cauchy after projecting each change on centered baseline, exact matched visits only.
 for s,c in [(A,f12),(B,midpoint)]:
  b=R[s,0]['level_sd'];a=d=0
  for w,q in c.items():
   y=R[s,w];assert y['n']==R[s,0]['n']
   sy=y['level_sd'];sd=y['delta_sd']
   component=(sy*sy-b*b-sd*sd)/(2*b)
   a+=q*component
   d+=abs(q)*sqrt(max(0.,sd*sd-component*component))
  n,m,_,_,se=combine(s,c)
  upper=hypot(a,d)/sqrt(n);h=t.ppf(.975,n-1)*upper
  yield [s,n,m,se,upper,m-h,m+h]
def dependence():
 n,p,l,h,s=combine(A,midpoint)
 m,q,u,v,z=combine(B,midpoint)
 for rho in [-1,-.75,-.5,-.25,0]:
  se=sqrt(s*s+z*z-2*rho*s*z)
  w=t.ppf(.975,min(n,m)-1)*se
  yield [rho,q-p,se,u-h-w,v-l+w]
if __name__=='__main__':
 write('scaling','study week n mean_ratio sd_ratio sd_ratio_lo95 sd_ratio_hi95 r slope min_residual_sd pm_p_equal_sd',shape())
 write('variance_inflation','study week variance_multiplier lo95 hi95 critical_multiplier',sensitivity())
 write('check90','study week reported_lo reported_hi recalculated_lo recalculated_hi',rounded())
 write('baseline_projection','study n point max_se_rounded_up projected_max_se_unrounded_input lo95 hi95',robust())
 write('dependence','cross_trial_corr mean_diff se_max lo95 hi95',dependence())
