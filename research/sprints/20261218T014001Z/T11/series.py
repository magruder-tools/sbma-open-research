"""T11. Aggregate contrasts over the blinded trial and its extension."""
from moments import *
from itertools import product
from math import sqrt
from scipy.stats import t
import numpy as np
G='FRS'
def sums_allowed(k,a,w):
 return sorted({s for s,q in possible(k,a,str(w),1)}) if w else [0]
def count(k,a,w):
 return V[k,a,str(w)]['n'] if w else B[k,a]['N']
def levels(k,a,w):
 return [s/count(k,a,w) for s in sums_allowed(k,a,w)]
def ends(x):
 return min(x),max(x)
def slope():
 for a in arms:
  v0=V[G,a,'48'];v1=V[G,a,'144'];n=v1['n']
  assert v0['n']==98
  for s0,s1 in product(sums_allowed(G,a,48),sums_allowed(G,a,144)):
   first=s0/98; final=s1/n
   extension=(final-first)/2
   # Worst-case first-stage sample restricted to later paired scores.
   ht=sqrt(97*(98-n)/(98*n))*(v0['change_sd']+.005)
   same_low=max(first-ht,(s0-(98-n)*v0['hi'])/n)
   same_high=min(first+ht,(s0-(98-n)*v0['lo'])/n)
   alo=(final-3*same_high)/2; ahi=(final-3*same_low)/2
   # Sequences measured at two times may have correlated means.
   semax=.5*(v1['change_sd']/sqrt(n)+v0['change_sd']/sqrt(98))
   h=t.ppf(.975,n-1)*semax
   yield [a,s0,s1,n,first,final,extension,extension-first,extension-h,extension+h,
          same_low,same_high,(final-same_high)/2,(final-same_low)/2,alo,ahi]

def exposure():
 for a in arms:
  b=B[G,a]
  n=count(G,a,144);N=b['N']
  s0,=sums_allowed(G,a,48)
  # Baseline ranges use outward rounding only.
  baseline_lost=N*(b['full_m']+.05)-n*(b['paired_144_m']-.05)
  # Both original arms had a baseline minimum of 31.
  bound98=baseline_lost-31*(N-98)
  for s1 in sums_allowed(G,a,144):
   for name,rate in [('small',-.5),('one',-1.),('Hashizume_untreated',-1.18),('later_placebo',-58/42)]:
    # Required mean 144-week change from original baseline among missing.
    need98=(2*98*rate+s0-s1)/(98-n)
    needN=(3*N*rate-s1)/(N-n)
    yield [a,s1,name,rate,98-n,need98,need98+bound98/(98-n),N-n,needN,needN+baseline_lost/(N-n),
           (s1-baseline_lost)/N,(s1-bound98-s0)/(2*98)]

def last_end():
 # Sensitivity only. The end row is not a full week-144 outcome.
 for k,a in product(metrics,arms):
  n=count(k,a,144);N=B[k,a]['N']
  e=V[k,a,'End']
  assert e['n']==N
  keep=[]
  for (se,qe),(s,q) in product(possible(k,a,'End',True),possible(k,a,'144',True)):
   diff=se-s
   if qe-q+1e-8<diff**2/(N-n): continue
   if not e['lo']*(N-n)<=diff<=e['hi']*(N-n):continue
   keep.append(diff/(N-n))
  assert keep
  yield [k,a,n,N-n,*ends(keep)]

def fixedscale(k):
 return sqrt(sum((V[k,a,'48']['n']-1)*V[k,a,'48']['change_sd']**2 for a in arms)/
             sum(V[k,a,'48']['n']-1 for a in arms))
def subset(k,a,w,target):
 if not w:return 0,0
 r=V[k,a,str(w)];n=r['n']
 c=sums_allowed(k,a,w);slo,shi=ends(c)
 return (slo-(n-target)*r['hi'])/target,(shi-(n-target)*r['lo'])/target

def timing():
 for k,a,w in product(metrics,arms,(24,72,120)):
  seq=(w-24,w,w+24)
  universe=B[k,a]['N'] if w==24 else 98
  ns=[count(k,a,x) for x in seq]
  lower=sum(ns)-2*universe
  sign=1 if k==G else -1
  def contrast(y):return sign*(y[1]-(y[0]+y[2])/2)
  observed=[contrast(z) for z in product(*(levels(k,a,x) for x in seq))]
  matched=[contrast(z) for z in product(*(subset(k,a,x,lower) for x in seq))]
  scale=fixedscale(k)
  yield [k,a,w,*ns,*ends(observed),min(observed)/scale,max(observed)/scale,lower,*ends(matched)]

def shape():
 k,a=G,'P'
 seq=[48,72,96]
 n=98
 assert all(count(k,a,v)==n for v in seq)
 mid=np.array([levels(k,a,w)[0] for w in seq])
 r=[V[k,a,str(w)] for w in seq]
 c=np.array([-.5,1.,-.5])
 est=c@mid
 high=sum(f*(d['hi'] if f>0 else d['lo']) for d,f in zip(r,c))
 robust_delete=(n*est-high)/(n-1)
 # Equicorrelation of *change* scores, not observed visit scores.
 x=c*np.array([d['change_sd'] for d in r])
 for rho in [0,.25,.5,.65,.75,.8,.9,1.,None]:
  if rho is not None:var=(1-rho)*sum(x*x)+rho*sum(x)**2
  else:var=sum(abs(x))**2
  se=sqrt(var/n);h=t.ppf(.975,n-1)*se
  yield ['any_upper' if rho is None else rho,est,robust_delete,se,est-h,est+h]
if __name__=='__main__':
 write('slopes','arm sum48 sum144 n144 blinded_48 mean_144 extension_per48_period difference_vs_blinded approx_extension_lo95 approx_extension_hi95 common_blinded_lo common_blinded_hi common_extension_lo common_extension_hi common_diff_lo common_diff_hi',slope())
 write('tipping','arm sum144 comparison goal_per48 missing_extension needed_cumulative_extension mean_final_score_max_extension missing_all needed_cumulative_all mean_final_score_max_all min_FAS_mean_change min_extension_per48',exposure())
 write('end_sensitivity','metric arm n144 not_at144 implied_last_change_lo implied_last_change_hi',last_end())
 write('timing','metric arm midpoint n_start n_mid n_end signed_mid_lo signed_mid_hi scaled_lo scaled_hi common_n_lower common_signed_mid_lo common_signed_mid_hi',timing())
 write('correlation','rho midpoint_best_vs_line min_after_one_deletion se lo95 hi95',shape())

def checklevels():
 # Rounded means only. Remove the largest or smallest possible scores at 48.
 for g in read('benchmarks'):
  a=g['arm']
  start=V[G,a,'48'];end=V[G,a,'144'];n=end['n']
  lower=(98*(start['score_m']-.05)-(98-n)*g['score48_max'])/n
  upper=(98*(start['score_m']+.05)-(98-n)*g['score48_min'])/n
  yield [a,lower,upper,lower-(end['score_m']+.05),upper-(end['score_m']-.05)]
def scaled():
 for g in read('benchmarks'):
  a=g['arm']
  for k,m0,m1,denom in [('FRS',g['frs_early_end'],V[G,a,'144']['change_m'],B[G,a]['full_sd']),
                          ('walk',g['walk_early_end'],g['walk_change144'],g['walk_baseline_sd'])]:
   yield [a,k,m0,m1,(m1-m0)/2,((m1-m0)/2-m0)/denom]
if __name__=='__main__':
 write('levels','arm mean48_min mean48_max later_loss_min later_loss_max',checklevels())
 write('standardized','arm metric blinded_end week144 crude_next_per48 change_in_rate_over_baseline_sd',scaled())
