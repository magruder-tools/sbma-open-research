"""All integer moment pairs meeting rounded change, SD and t-test constraints."""
from pathlib import Path
from csv import DictReader,writer
from math import floor,ceil,sqrt
from itertools import product
from scipy.stats import t
from functools import lru_cache
base=Path(__file__).resolve().parent
def read(name):
 with (base/(name+'.csv')).open() as f:
  for r in DictReader(f):
   for k,v in list(r.items()):
    if k in ('n','N','lo','hi'):r[k]=int(v)
    elif k not in ('arm','week','metric','p_vs0'):r[k]=float(v)
   yield r
V={(r['metric'],r['arm'],r['week']):r for r in read('visits')}
B={(r['metric'],r['arm']):r for r in read('baselines')}
metrics=('FRS','QMG','QOL');arms=('A','P')
weeks=('24','48','72','96','120','144','End')
def write(name,header,rows):
 with (base/(name+'.csv')).open('w',newline='') as f:
  w=writer(f,lineterminator='\n')
  w.writerow(header.split())
  for row in rows:w.writerow([round(x,8) if isinstance(x,float) else x for x in row])

def sums(n,m,sd):
 for s in range(ceil((m-.05000001)*n),1+floor((m+.05000001)*n)):
  for q in range(ceil((sd-.00500001)**2*(n-1)+s*s/n),1+floor((sd+.00500001)**2*(n-1)+s*s/n)):
   if (q-s)%2==0:yield s,q
def matches(p,printed,extra):
 if printed=='<.001':return p<.001
 if extra==2:return float(printed)<=p<float(printed)+.001
 return -.00050001 <= p-float(printed) <= (.00100001 if extra else .00050001)

@lru_cache(None)
def candidates(k,a,w,extra=False):
 d=V[k,a,w];n=d['n'];out=[]
 for s,q in sums(n,d['change_m'],d['change_sd']):
  sd=sqrt((q-s*s/n)/(n-1))
  p=2*t.sf(abs(s)/(sd*sqrt(n)),n-1)
  if matches(p,d['p_vs0'],extra):out.append((s,q))
 return tuple(out)
def compare(x,y,n,m):
 s,q=x;u,v=y
 df=n+m-2
 var=((q-s*s/n)+(v-u*u/m))/df
 d=s/n-u/m
 return d,2*t.sf(abs(d)/sqrt(var*(1/n+1/m)),df)
@lru_cache(None)
def paired(k,w,extra=False):
 a,b=(V[k,g,w] for g in arms)
 out=[]
 for x,y in product(*(candidates(k,g,w,extra) for g in arms)):
  d,p=compare(x,y,a['n'],b['n'])
  if matches(p,a['p_AP'],extra) and abs(d-a['change_AP'])<=.05000001:out.append((x,y))
 return tuple(out)
def possible(k,a,w,extra=False):
 ix=arms.index(a)
 return sorted({r[ix] for r in paired(k,w,extra)})
def seqrows():
 for k,w in product(metrics,weeks):
  A,B1=(V[k,g,w] for g in arms)
  for extra in (0,1,2):
   out=paired(k,w,extra)
   for x,y in out:
    d,p=compare(x,y,A['n'],B1['n'])
    yield [k,w,int(extra),*x,*y,d,p]
def brief():
 for k,w in product(metrics,weeks):
  out=paired(k,w,1)
  a,b=(V[k,g,w] for g in arms)
  def bounds(r):return (min(r),max(r)) if r else ('NA','NA')
  d1,d2=({p[i][0] for p in out} for i in [0,1])
  dx=[x[0]/a['n']-y[0]/b['n'] for x,y in out]
  yield [k,w,len(out),*bounds(d1),*bounds(d2),*bounds(dx),len(paired(k,w,0)),len(paired(k,w,2))]
if __name__=='__main__':
 write('possible','metric week p_mode A_sum A_sumsq P_sum P_sumsq A_minus_P p_two_sample',seqrows())
 write('ranges','metric week options A_sum_lo A_sum_hi P_sum_lo P_sum_hi mean_difference_lo mean_difference_hi options_nearest options_truncated',brief())
