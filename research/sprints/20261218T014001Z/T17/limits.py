"""Deletion bounds for early QOL changes. No linkage or subject-level output."""
from transition import *
from scipy.optimize import milp,LinearConstraint
import numpy as np
# Source K105 Table 2.7.6.1-17, changes at week 24.
quartiles={'A':(-1,1,3),'P':(-1,0,2)}
def rounded_grid():
 a,p=(V['QOL',x,24] for x in arms)
 # A total and P total vary over ordinary rounding bins including ties.
 for s in range(75,86):
  for u in range(-14,-4):
   if abs(s/100-u/99-a['change_AP'])>.05000001:continue
   allowed=[]
   for T in range(0,101):
    # T is the sum of largest ten active changes.
    # Largest is 10. The other nine have sum T-10.
    # Next 15 are at least 3 and next 25 at least 1.
    # Of remaining 50, one is -7. The other 49 sum to <=s-T-63.
    # This lower bound on total sums of squares is conservative.
    Qmin=100+(T-10)**2/9+15*9+25+49+min(s-T-63,0)**2/49
    Qmax=99*(a['change_sd']+.005)**2+s*s/100
    if Qmin<=Qmax+1e-7:allowed.append(T)
   upper=max(allowed)
   # In P the most favorable case for removing the contrast is deleting a -9.
   yield [s,u,upper,(s-upper)/90,(u+9)/98,(s-upper)/90-(u+9)/98]

def optimize(a,k,require_order):
 # Nonnegative integer frequencies for a remaining and an excluded group.
 d=V['QOL',a,24]
 n=d['n'];mi=d['lo'];ma=d['hi']
 s,=set(sum_range('QOL',a,24))
 q=[q for z,q in fit(d) if z==s]
 g=np.arange(mi,ma+1);z=np.r_[g,g];size=len(g);m=len(z)
 r=[(np.ones(m),n,n),(z,s,s),(z*z,min(q),max(q)),(z==mi,1,n),(z==ma,1,n)]
 for pt,x in zip([.25,.5,.75],quartiles[a]):
  r+=[(z<=x,ceil(pt*n),n),(z>=x,ceil(n*(1-pt)),n)]
 r.append((np.r_[np.ones(size),np.zeros(size)],k,k))
 if require_order:
  # If np is integer, constrain ranks np and np+1 to average to the printed percentile.
  big=n+1
  for pt,x in zip([.25,.5,.75],quartiles[a]):
   if (pt*n)%1!=0:continue
   cnt=int(pt*n)
   L=range(max(mi,2*x-ma),x+1)
   start=len(r[0][0]);extra=len(L)
   r=[(np.pad(v,(0,extra)),l,h) for v,l,h in r]
   r.append((np.r_[np.zeros(start),np.ones(extra)],1,1))
   for j,l in enumerate(L):
    for vv,rank in [(l,cnt),(2*x-l,cnt+1)]:
     y=np.zeros(start+extra);y[start+j]=big
     r.append((np.pad(z<vv,(0,len(y)-len(z)))+y,-np.inf,rank-1+big))
     r.append((np.pad(z<=vv,(0,len(y)-len(z)))-y,rank-big,np.inf))
 M,lo,hi=map(np.array,zip(*r));obj=np.pad(np.r_[g,g*0],(0,M.shape[1]-m))
 sign=-1 if a=='A' else 1
 res=milp(obj*sign,integrality=1,constraints=LinearConstraint(M,lo,hi),options={'mip_rel_gap':0})
 assert res.success and abs(res.fun-round(res.fun))<1e-6
 b=round(res.fun)*sign
 return b,(s-b)/(n-k)
def deleted():
 for exact in (0,1):
  for i,j in [(0,0),(4,0),(10,0),(10,1),(10,2),(14,1),(14,2)]:
   x,m=optimize('A',i,exact)
   y,n=optimize('P',j,exact)
   yield [exact,i,j,x,y,m,n,m-n]
def sensitivity():
 # The later trial has different QOL denominators from the safety analysis.
 # Use only the ranges for a deliberately weak check.
 for k in (0,4,6,10):
  yield ['11DB_24',k,(50-6*k)/(41-k)-43/42]
 # In P, the maximum 48-to-72 score increase is at most 23-5=18.
 # In A, the maximum possible change on the common set is (48-92+7)/97.
 for k in (0,4,5,6,8,14):
  yield ['switch_48_to_72',k,(38-18*k)/(98-k)+37/97]
if __name__=='__main__':
 write('without_p','A_sum P_sum max_top_ten_sum A_remaining_min P_remaining_max gap_min',rounded_grid())
 write('deletions','averaged_rank_rule deleted_A deleted_P A_top_max P_bottom_min A_remaining_min P_remaining_max gap_min',deleted())
 write('other_deletions','setting max_removed_newly_active gap_lower_bound',sensitivity())
