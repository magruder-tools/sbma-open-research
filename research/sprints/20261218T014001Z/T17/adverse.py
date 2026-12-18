"""T17. Public adverse-event counts and conditional exposure-clock subtraction."""
from transition import *
from scipy.stats import fisher_exact,norm
def wilson(k,n):
 z=norm.ppf(.975)
 p=k/n;q=z*z/n;u=(p+q/2)/(1+q)
 h=z*sqrt(p*(1-p)/n+z*z/(4*n*n))/(1+q)
 return max(0,u-h),min(1,u+h)
def difference(x,n,y,m):
 a=x/n;b=y/m
 l1,h1=wilson(x,n);l2,h2=wilson(y,m)
 return a-b,a-b-sqrt((a-l1)**2+(h2-b)**2),a-b+sqrt((h1-a)**2+(b-l2)**2),fisher_exact([[x,n-x],[y,m-y]]).pvalue
S={(r['pool'],r['event']):r for r in read('onsets')}
R={(r['study'],r['arm']):r for r in read('reports')}
events=('hot_flush','libido_decreased','nasopharyngitis','any')
def derive():
 for e in events:
  allrx,rx,placebo=(S[k,e] for k in ('active_all','active_blind','placebo_blind'))
  assert allrx['n']-rx['n']==98
  for key in ('d0_83','d84_167','d168_251'):
   m=int(allrx[key]-rx[key])
   assert 0<=m<=98
   yield [e,key,int(allrx[key]),int(rx[key]),int(placebo[key]),m,m/98,*wilson(m,98)]
def trial():
 for e in events:
  for key in ('overall','d0_83'):
   x,y=(S[k,e] for k in ('active_blind','placebo_blind'))
   u,v=int(x[key]),int(y[key])
   yield [e,key,u,v,*difference(u,142,v,141)]
def onset():
 for e in events[:2]:
  active,pla=(int(S[k,e]['overall']) for k in ('active_blind','placebo_blind'))
  assert active==sum(R[s,'A'][e] for s in ('06DB','11DB'))
  assert pla==sum(R[s,'P'][e] for s in ('06DB','11DB'))
  allrx=int(S['active_all',e]['overall'])
  new_P=allrx-int(R['06DB_07OP','A'][e])-int(R['11DB','A'][e])
  cum_P=int(R['06DB_07OP','P'][e])
  start_P=int(R['06DB','P'][e])
  new_A_min=int(R['06DB_07OP','A'][e]-R['06DB','A'][e])
  # A minimum applies to 06DB-end through 07OP including possible gap.
  # It is not a lower bound confined to the first 84 days of 07OP.
  assert cum_P-start_P<=new_P<=cum_P
  yield [e,new_A_min,cum_P-start_P,cum_P,new_P]
if __name__=='__main__':
 write('onset_inference','event days active_all active_blinded placebo_blinded switch_derived_n switch_proportion wilson_lo wilson_hi',derive())
 write('blinded_events','event days active_n placebo_n diff lo95 hi95 fisher_two_sided',trial())
 write('cumulative_checks','event A_after_06_min P_after_06_min P_after_06_max P_active_period_derived',onset())
