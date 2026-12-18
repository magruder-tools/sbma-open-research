"""Recheck NIH SBMA comparisons under alternate assumptions. No linked individual data."""
from sources import *
from scipy.stats import t
from scipy.optimize import brentq
from math import sqrt
from itertools import product
H=pd.read_csv(BASE/'historical.csv')
def diff(k,mc,s,c,typ):
 # Treat supplied ± values as standard errors, as the header and footnote specify.
 n=k.n
 if typ=='fixed':return s,n-1
 if typ=='pooled':
  v=((n-1)*n*s*s+(mc-1)*mc*c*c)/(n+mc-2)
  return sqrt(v*(1/n+1/mc)),n+mc-2
 return sqrt(s*s+c*c),(s*s+c*c)**2/(s**4/(n-1)+c**4/(mc-1))
def tests():
 for r in H.itertuples(index=False):
  for typ in ('fixed','Welch','pooled'):
   for mc in ((1102,1612,1880) if typ!='fixed' else (0,)):
    raw=r.mean-r.control
    s,df=diff(r,mc,r.se,r.control_se,typ)
    stat=raw/s;p=2*t.sf(abs(stat),df);half=t.ppf(.975,df)*s
    # Illustrative corner checks use mean ±0.5, both SE rounding ranges.
    bounds=[]
    for shift,ds,dc in product((-1,1),repeat=3):
     q,d=diff(r,mc,r.se+.5*ds,r.control_se+r.control_se_precision*.5*dc,typ)
     bounds.append(2*t.sf(abs((raw+shift)/q),d))
    yield dict(test=r.test,model=typ,assumed_control_n=mc,delta=raw,se=s,df=df,t=stat,
               p=p,low=raw-half,high=raw+half,marked_threshold=r.mark_below,
               reaches_threshold=p<r.mark_below,corner_min_p=min(bounds),corner_max_p=max(bounds))
def extrema():
 # Bounds after removing the entire upper tail. Treat published percentages as nearest integers.
 for r in H.itertuples(index=False):
  N=r.n
  h=[x for x in range(N+1) if abs(100*x/N-r.above_pct)<=.5]
  L=[x for x in range(N+1) if abs(100*x/N-r.below_pct)<=.5]
  assert len(h)==len(L)==1
  h=h[0];low=L[0]
  if not h:continue
  m=N-h
  # C is the total excess of the deleted upper tail over the original mean.
  d0,d1=r.max-r.mean-1,r.max-r.mean+1
  b0,b1=r.mean-r.min-1,r.mean-r.min+1
  q=(r.se+.5)**2*N*(N-1)
  def lower(c):
   # Separate the largest and smallest observations, pool all others within each set.
   a=d0*d0+b0*b0+max(c-d1,0)**2/(h-1)+max(c-b1,0)**2/(m-1)
   if low>1:
    # At least low-1 other values lie below the stated low cutoff.
    b=d0*d0+b0*b0+(low-1)*(r.mean-.5-r.normal_lo)**2+max(c-d1,0)**2/(h-1)+max(c-low*b1,0)**2/(m-low)
    a=max(a,b)
   return a
  cmax=brentq(lambda c:lower(c)-q,0,q)
  bound1=(N*(r.mean-.5)-h*(r.max+.5))/m
  bound2=r.mean-.5-sqrt(q*h/(N*m))
  bound3=r.mean-.5-cmax/m
  top=min(r.normal_hi,(N*(r.mean+.5)-(r.max-.5)-(h-1)*r.normal_hi)/m)
  keep_lo=max(bound1,bound2,bound3)
  assert keep_lo<=top
  yield dict(test=r.test,deleted=h,kept=m,range_only_min=bound1,moments_min=bound2,
             extrema_plus_moments_min=bound3,retained_min=keep_lo,retained_max=top,
             delete_max_only_min=(N*(r.mean-.5)-(r.max+.5))/(N-1),
             delete_max_only_max=(N*(r.mean+.5)-(r.max-.5))/(N-1))
def pooled_baseline():
 for name,a,b,c,d in [('TST',627,181,625,329),('FREE',14.5,4.8,13.2,5.2),('DHT',44.6,18.4,45.7,31.6)]:
  mu=(a+c)/2
  sd=sqrt((24*(b*b+d*d)+25*((a-mu)**2+(c-mu)**2))/49)
  yield dict(test=name,n=50,mean=mu,sd=sd,se=sd/sqrt(50))
def run():
 put('historical_tests',list(tests()))
 put('retained_bounds',list(extrema()))
 put('trial_baseline',list(pooled_baseline()))
if __name__=='__main__':run()
