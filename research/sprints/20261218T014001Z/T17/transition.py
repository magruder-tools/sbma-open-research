"""T17. Read rounded summaries, characterize exposure periods and bound subgroup means."""
from pathlib import Path
from csv import DictReader,writer
from itertools import product
from math import sqrt,ceil,floor
from scipy.stats import t
from functools import lru_cache

BASE=Path(__file__).resolve().parent
def read(name):
 with (BASE/(name+'.csv')).open() as f:
  for r in DictReader(f):
   for k,v in list(r.items()):
    if k in ('n','week','n24','n48','lo','hi','score_lo','score_hi'):r[k]=int(v)
    elif k not in ('metric','arm','pool','event','study','p_vs0'):r[k]=float(v)
   yield r

def write(name,header,rows):
 with (BASE/(name+'.csv')).open('w',newline='') as f:
  w=writer(f,lineterminator='\n')
  w.writerow(header.split())
  for row in rows:w.writerow([round(float(v),7) if isinstance(v,float) else v for v in row])

V={(r['metric'],r['arm'],r['week']):r for r in read('sequence')}
B={(r['metric'],r['arm'],r['week']):r for r in read('baseline')}
L={(r['metric'],r['arm']):r for r in read('challenge')}
arms=('A','P'); metrics=('QOL','QMG','FRS')
def match(p,u):
 if u=='<.001':return p<.001
 return -.0005001<=p-float(u)<=.0010001
def fit(d):
 n=d['n'];m=d['change_m'];sd=d['change_sd']
 for s in range(ceil(n*(m-.0500001)),1+floor(n*(m+.0500001))):
  for q in range(ceil((n-1)*(sd-.0050001)**2+s*s/n),1+floor((n-1)*(sd+.0050001)**2+s*s/n)):
   ss=q-s*s/n
   if (q-s)%2==0 and match(2*t.sf(abs(s)*sqrt((n-1)/(n*ss)),n-1),d['p_vs0']):
    yield (s,q)
@lru_cache(None)
def sums(k,w):
 x,y=(V[k,a,w] for a in arms)
 n,m=x['n'],y['n']
 out=set()
 for (s,q),(r,v) in product(fit(x),fit(y)):
  d=s/n-r/m
  var=(q-s*s/n+v-r*r/m)/(n+m-2)
  if abs(d-x['change_AP'])>.0500001:continue
  if match(2*t.sf(abs(d)/sqrt((1/n+1/m)*var),n+m-2),x['p_AP']):out.add((s,r))
 assert out,(k,w)
 return sorted(out)
def span(v):return min(v),max(v)
def sum_range(k,a,w):
 return span([z[arms.index(a)] for z in sums(k,w)])

def subset_mean(k,a,w,n,raw=False):
 v=V[k,a,w];e=v['n']-n
 assert e>=0
 if raw:
  return ((v['score_m']-.05)*v['n']-e*v['score_hi'])/n,((v['score_m']+.05)*v['n']-e*v['score_lo'])/n
 low,high=sum_range(k,a,w)
 return (low-e*v['hi'])/n,(high-e*v['lo'])/n

def compare(k,w0,w1,arm,raw=False):
 # First interval is completely observed by design if w0=0. Otherwise take the
 # smallest possible overlap within the 98 entrants per 07OP sequence.
 v=V[k,arm,w1]
 n=v['n'] if w0 in (0,24) else v['n']+V[k,arm,w0]['n']-98
 x=[0] if w0==0 else subset_mean(k,arm,w0,n,raw)
 y=subset_mean(k,arm,w1,n,raw)
 return n,span([b-a for a,b in product(x,y)])
def period(k,w0,w1,invert=False,scale=1.,raw=False):
 val=[compare(k,w0,w1,a,raw) for a in arms]
 sa=(-1 if invert else 1)*scale
 n1,n2=(v[0] for v in val)
 lo,hi=span([sa*(a-b) for a,b in product(*[v[1] for v in val])])
 return n1,n2,lo,hi

def sref(k):
 g=[V[k,a,48] for a in arms]
 return sqrt(sum((d['n']-1)*d['change_sd']**2 for d in g)/sum(d['n']-1 for d in g))
def md(k,w):
 x,y=(V[k,a,w] for a in arms)
 return sum(s/x['n']-r/y['n'] for s,r in sums(k,w))/len(sums(k,w))
def transitions():
 for k in metrics:
  for t0,t1 in ((0,24),(48,72),(0,48),(48,96)):
   sign=1 if t0==0 else -1
   d=sign*(md(k,t1)-(md(k,t0) if t0 else 0))
   n1,n2,l,h=period(k,t0,t1,t0>0)
   yield [k,t0,t1,n1,n2,d,l,h]
def reversal():
 for k in metrics:
  for w in [24,48,72,96]:
   end=w+48
   p=.5*(md(k,w)-md(k,end))
   n1,n2,lo,hi=period(k,w,end,True,.5)
   _,_,rl,rh=period(k,w,end,True,.5,True)
   yield [k,w,end,n1,n2,p,lo,hi,rl,rh,p/sref(k),lo/sref(k),hi/sref(k)]

def nominal():
 # Sensitivity only, treating the earlier full-sample SD as a proxy for the
 # later subset SD. With no assumed covariance, give a conservative outer interval.
 k='QOL';p=.5*(md(k,24)-md(k,72))
 n1,n2,low,high=period(k,24,72,True,.5)
 h=t.ppf(.975,min(n1,n2)-1)
 for rho in (0,.25,.50,.75,.85,.9,1.,None):
  var=0
  for a in arms:
   x,y=V[k,a,24],V[k,a,72]
   u,v=x['change_sd'],y['change_sd']
   n=y['n']
   if rho is None:
    var+=((u+.005)*sqrt((x['n']-1)/(n-1))+v+.005)**2/n
   else:var+=(u*u+v*v-2*rho*u*v)/n
  se=.5*sqrt(var)
  yield ['max' if rho is None else rho,p,se,p-h*se,p+h*se,low-h*se,high+h*se]
if __name__=='__main__':
 write('compatible','metric week sum_A sum_P',([k,w,*s] for k in metrics for w in (24,48,72,96,120,144) for s in sums(k,w)))
 write('periods','metric start end common_A_min common_P_min newly_active_minus_other unrounded_min unrounded_max',transitions())
 write('reversal','metric visit1 visit2 common_A_min common_P_min half_difference bounds_min bounds_max rounded_level_min rounded_level_max scaled scaled_min scaled_max',reversal())
 write('serial','rho crude_half_difference se lo95 hi95 subset_outer_lo subset_outer_hi',nominal())
