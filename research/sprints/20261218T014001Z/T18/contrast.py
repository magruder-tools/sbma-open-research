"""Aggregate placebo testosterone comparisons. No participant records."""
from pathlib import Path
from csv import DictReader,writer
from math import sqrt,cos,sin,pi,ceil,floor
from scipy.stats import t
import numpy as np
BASE=Path(__file__).resolve().parent
def write(name,header,rows):
 with (BASE/(name+'.csv')).open('w',newline='') as f:
  w=writer(f,lineterminator='\n')
  w.writerow(header.split())
  for row in rows:w.writerow([round(float(v),8) if isinstance(v,(float,np.floating)) else v for v in row])
def read(arm="placebo"):
 with (BASE/(arm+'.csv')).open() as f:
  for row in DictReader(f):
   s,w=row.pop('study'),int(row.pop('week'))
   yield (s,w),{k:(int(v) if k in ['n','admission_ck','biopsy','swallow'] else float(v)) for k,v in row.items()}
R=dict(read());A='06DB';B='11DB'
def bias(s):return .0005 if s==A else .005
def participants(s,c,db=R,total=None):
 N=total if total else db[s,0]['n']
 return N-sum(N-db[s,w]['n'] for w in c if w)
def row(s,w,n,attr='delta',db=R):
 d=db[s,w]
 N=d['n'];m=d[attr];sd=d[attr+'_sd']
 if attr=='delta' and w==0:return (0.,0.,0.,0.)
 e=bias(s)
 # Endpoints displayed to 0.01 or 0.1; allow half a last unit.
 lo=(N*(m-e)-(N-n)*(d[attr+'_max']+e*10))/n
 hi=(N*(m+e)-(N-n)*(d[attr+'_min']-e*10))/n
 sdhi=(sd+e/10)*sqrt((N-1)/(n-1))
 return (m,lo,hi,sdhi)
def combine(s,c,attr='delta',db=R,total=None):
 assert abs(sum(c.values()))<1e-6
 n=participants(s,c,db,total)
 est=lo=hi=se=0
 for w,x in c.items():
  m,l,u,b=row(s,w,n,attr,db)
  est+=x*m;lo+=x*(l if x>0 else u);hi+=x*(u if x>0 else l)
  se+=abs(x)*b/sqrt(n)
 return n,est,lo,hi,se
def two(c):
 n,x,lo,hi,se=combine(A,c)
 m,y,l,u,sy=combine(B,c)
 return min(n,m),y-x,l-hi,u-lo,sqrt(se**2+sy**2)
def bounds(x):
 n,est,lo,hi,se=x
 h=t.ppf(.975,n-1)*se
 z=t.ppf(1-.025/4,n-1)*se
 return [n,est,lo,hi,se,lo-h,hi+h,lo-z,hi+z]
midpoint={0:.5,24:-1,48:.5}
f12={0:.5,12:-1,24:.5};f36={24:.5,36:-1,48:.5}
def timing():
 for s,c,v in [(A,f12,12),(A,f36,36),(A,midpoint,24),(B,midpoint,24)]:
  yield [s,v,*bounds(combine(s,c))]
 yield ['11_minus_06',24,*bounds(two(midpoint))]
def means():
 for (s,w),d in R.items():
  n=d['n'];m=d['delta'];sd=d['delta_sd'];h=t.ppf(.975,n-1)*sd/sqrt(n)
  yield [s,w,n,d['level'],m,m-h,m+h,m/R[s,0]['level']]
def contrast():
 for w in [24,48]:
  x,y=R[A,w],R[B,w]
  a,b=(g['delta_sd']**2/g['n'] for g in (x,y))
  df=(a+b)**2/(a*a/(x['n']-1)+b*b/(y['n']-1))
  d=y['delta']-x['delta'];se=sqrt(a+b)
  h=t.ppf(.975,df)*se
  yield [w,d,se,df,d-h,d+h]
def run():
 write('means','study week n level change lo95 hi95 relative_change',means())
 write('midpoint','study center n_min_or_smaller mean_reduction min max se_max lo95 hi95 lo_bonf4 hi_bonf4',timing())
 write('trials','week diff_change_11_minus_06 se df lo95 hi95',contrast())
if __name__=='__main__':run()
