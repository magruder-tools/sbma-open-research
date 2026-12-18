"""Non-Gaussian checks using only order statistics and reported denominators."""
from contrast import *
from scipy.stats import binom
def signs():
 for s,w in [(A,12),(A,36),(B,24)]:
  d=R[s,w];n=d['n'];q=d['delta_p75']
  k=floor(n*.75)
  assert q<0
  p=binom.sf(k-1,n,.5)
  yield [s,w,q,k,n,k/n,p,min(1,p*3)]
def overlap():
 for s,w,u in [(A,12,24),(A,36,48),(B,24,48)]:
  N=R[s,0]['n'];d,r=R[s,w],R[s,u]
  x=floor(d['n']*.75);y=floor(r['n']*.5)
  yield [s,w,u,N,x,y,x+y-N,r['delta_median']-d['delta_p75']-2*bias(s)]
def quantiles():
 for s,w,u in [(A,12,24),(A,36,48),(B,24,48)]:
  N=R[s,0]['n'];d,r=R[s,w],R[s,u]
  for i,di in enumerate(('p25','median','p75')):
   for j,dj in enumerate(('p25','median','p75')):
    x=floor(d['n']*(i+1)/4);y=floor(r['n']*(3-j)/4)
    gap=r['delta_'+dj]-d['delta_'+di]-2*bias(s)
    if gap>0 and x+y>N:yield [s,w,u,di,dj,N,x,y,x+y-N,gap]
if __name__=='__main__':
 write("quantile_pairs","study trough next trough_cutoff next_cutoff universe n_below n_above n_both_min rebound_min",quantiles())
 write('signs','study week q75 n_certain n min_fraction one_sided_upper bonf3_upper',signs())
 write('joint','study trough next universe n_dip n_next_at_least_median overlap_min rebound_min',overlap())
