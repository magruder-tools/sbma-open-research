"""T16. Reproduce the published-aggregate calculations. Python 3, NumPy and SciPy."""
from pathlib import Path
from csv import DictReader,writer
from math import sqrt
import numpy as np
from scipy.stats import t
from overlap import overlap,early_bounds
base=Path(__file__).resolve().parent
def read(path):
 with path.open() as f:
  for r in DictReader(f):
   key=tuple(r.pop(k) for k in ('visit','arm','metric'))
   yield key,{k:float(v) for k,v in r.items()}
data=dict(read(base/'measurements.csv'))
def write(path,header,rows):
 with (base/path).open('w',newline='') as f:
  w=writer(f,lineterminator='\n')
  w.writerow(header.split())
  for row in rows: w.writerow([round(x,6) if isinstance(x,(float,np.floating)) else x for x in row])
metrics=['walk_m','pre','post','increment','pulse_pre','pulse_post','pulse_increment']
arms=('A','P')
def ds(v,k):return [data[v,a,k] for a in arms]
def plus_minus(mean,se,df):
 h=se*t.ppf(.975,df)
 return [mean,mean-h,mean+h]
def checks():
 for (v,a,k),d in data.items():
  e=.005 if k in ('pre','post','increment') else .05
  assert abs(d['final_m']-d['baseline_m']-d['change_m']) <= 3*e+1e-9
  assert abs(d['final_sd']-d['baseline_sd']) <= d['change_sd'] <= d['final_sd']+d['baseline_sd']
  assert np.all(np.diff([d['change_'+z] for z in ('min','q25','med','q75','max')])>=0)
  if k=='increment':
   for attr in ('baseline_m','final_m','change_m'):
    assert abs(d[attr]-data[v,a,'post'][attr]+data[v,a,'pre'][attr])<=3*e+1e-9

def pooled(v):
 for k in metrics:
  d=ds(v,k)
  m=np.mean([x['change_m'] for x in d])
  se=.5*sqrt(sum(x['change_sd']**2/x['n'] for x in d))
  df=min(x['n'] for x in d)-1
  yield [v,k,*plus_minus(m,se,df),se,int(df)]
def ancova(v):
 for k in metrics:
  a,b=d=ds(v,k)
  df=a['n']+b['n']-3
  raw=a['change_m']-b['change_m']
  db=a['baseline_m']-b['baseline_m']
  ss=lambda z: sum((x['n']-1)*x[z+'_sd']**2 for x in d)
  xx,yy,dd=map(ss,['baseline','final','change'])
  slope=(yy-xx-dd)/(2*xx)
  adj=raw-slope*db
  var=(dd-slope*slope*xx)/df
  se=sqrt(var*(1/a['n']+1/b['n']+db*db/xx))
  yield [v,k,db,raw,slope,*plus_minus(adj,se,df),2*t.sf(abs(adj/se),df)]
def contrast(v):
 a,b,c=map(lambda k:ds(v,k),('pre','post','increment'))
 m=lambda x:sum(t['change_m'] for t in x)*.5
 var=lambda x:sum(t['change_sd']**2/t['n'] for t in x)*.25
 ma,mb,mc=map(m,(a,b,c))
 va,vb,vc=map(var,(a,b,c))
 cab=(va+vb-vc)/2
 df=min(d['n'] for d in c)-1
 h=t.ppf(.975,df)**2
 coef=[mb*mb-h*vb,-2*(ma*mb-h*cab),ma*ma-h*va]
 assert coef[0]>0 and np.isreal(np.roots(coef)).all()
 yield [v,cab/sqrt(va*vb),*plus_minus(2*ma-mb,sqrt(4*va+vb-4*cab),df),ma/mb,*sorted(np.roots(coef))]
def scaling():
 for k,grid,err in [('increment',[0,.003,.004,.005,.006,.008,.01,.012],.005),
                    ('pulse_increment',[0,.02,.03,.04,.045,.05,.06,.07],.05)]:
  d=ds('144',k);w=ds('144','walk_m')
  for slope in grid:
   m=.5*sum(a['change_m']-slope*b['change_m'] for a,b in zip(d,w))
   # Cauchy bound, allowing arbitrary covariance of the two means within arm.
   se=.5*sqrt(sum((a['change_sd']+slope*b['change_sd'])**2/a['n'] for a,b in zip(d,w)))
   se_hi=.5*sqrt(sum((a['change_sd']+err/10+slope*(b['change_sd']+.005))**2/a['n'] for a,b in zip(d,w)))
   bias=err+slope*.05
   yield [k,100*slope,*plus_minus(m,se,87),m-bias-t.ppf(.975,87)*se_hi,m-bias-t.ppf(.9875,87)*se_hi]
def compare_subsets():
 for a in arms:
  for k in metrics[:4]:
   x,y=(data[v,a,k] for v in ('End','144'))
   N,n=x['n'],y['n']
   e=.05 if k=='walk_m' else .005
   d=y['change_m']-x['change_m']
   h=sqrt((N-1)*(N-n)/(N*n))*(x['change_sd']+e/10)+2*e
   yield [a,k,d,d-h,d+h,*early_bounds(k,a)]
def qbound():
 for a in arms:
  x,y=data['144',a,'walk_m'],data['144',a,'post']
  assert x['change_q75']<0 and y['change_med']>=1
  m=int(data['End',a,'walk_m']['n'])
  for pool in (m,98,88):
   yield [a,pool,x['change_q75'],max(0,44+66-pool)]
def allvis(func):
 for v in ('End','144'):yield from func(v)
if __name__=='__main__':
 checks()
 write('pooled.csv','visit metric estimate lo95 hi95 se df',allvis(pooled))
 write('contrast.csv','visit corr_pre_post_means pre_minus_increment lo95 hi95 pre_over_post fieller_lo95 fieller_hi95',allvis(contrast))
 write('scaling.csv','metric fixed_per_100m estimate lo95 hi95 lo95_with_rounding lo97_5_with_rounding',scaling())
 write('sequence.csv','visit metric baseline_A_minus_P change_A_minus_P change_on_baseline_slope adjusted_A_minus_P lo95 hi95 p_nominal',allvis(ancova))
 write('subsets.csv','arm metric crude_144_minus_end cauchy_lo cauchy_hi grid_outer_lo grid_outer_hi',compare_subsets())
 write('overlap.csv','arm event n_min n_max',(row for arm in arms for row in overlap(arm)))
 write('quartiles.csv','arm possible_universe_n walk_change_at_most_m min_also_post_ge1',qbound())

def meanlevel(d,t):
 return sum(x[t+'_m'] for x in d)/len(d)
def logsd(x,B,Y):
 sb,sy,sd=x['baseline_sd'],x['final_sd'],x['change_sd']
 return sqrt((sb**2/B**2+sy**2/Y**2-(sb**2+sy**2-sd**2)/B/Y)/x['n'])
def ratio(d,w):
 b,y=meanlevel(d,'baseline'),meanlevel(d,'final')
 m,n=meanlevel(w,'baseline'),meanlevel(w,'final')
 assert all(a['n']==b1['n'] for a,b1 in zip(d,w))
 # Worst sign for within-arm cross-measure covariance.
 se=np.linalg.norm([logsd(a,b,y)+logsd(b1,m,n) for a,b1 in zip(d,w)])/len(d)
 r=(y/n)/(b/m)
 return [100*b/m,100*y/n,r,r*np.exp(-t.ppf(.975,87)*se),r*np.exp(t.ppf(.975,87)*se),se]
def ratios():
 for k in ('increment','pulse_increment'):
  for group in ('A','P','both'):
   choose=[group] if group!='both' else list(arms)
   d,w=([data['144',a,q] for a in choose] for q in (k,'walk_m'))
   yield [k,group,*ratio(d,w)]
def sufficient():
 for k,slope,e in [('increment',.006,.005),('pulse_increment',.05,.05)]:
  d,w=ds('144',k),ds('144','walk_m')
  for stage in ('baseline','change'):
   m=meanlevel(d,stage)-slope*meanlevel(w,stage)
   se_hi=.5*sqrt(sum((a[stage+'_sd']+e/10+slope*(b[stage+'_sd']+.005))**2/a['n'] for a,b in zip(d,w)))
   bias=e+slope*.05
   yield [k,100*slope,stage,m,m-bias-t.ppf(.975,87)*se_hi]
  se_hi=.5*sqrt(sum((b['change_sd']+.005)**2/b['n'] for b in w))
  m=-meanlevel(w,'change')
  yield [k,100*slope,'distance_loss',m,m-.05-t.ppf(.975,87)*se_hi]
if __name__=='__main__':
 write('ratio.csv','metric group per_100m_baseline per_100m_final ratio lo95 hi95 log_se_upper',ratios())
 write('sufficient.csv','metric k_per_100m stage estimate lo95_with_rounding',sufficient())

def specificity():
 d,p,w=(ds('144',k) for k in ('increment','pulse_increment','walk_m'))
 B,Y=[meanlevel(d,t) for t in ('baseline','final')]
 C,Z=[meanlevel(p,t) for t in ('baseline','final')]
 D0,D1=[meanlevel(w,t) for t in ('baseline','final')]
 dlog=np.array([.5*logsd(a,B,Y) for a in d])
 plog=np.array([.5*logsd(a,C,Z) for a in p])
 r=(Y/B)/(Z/C)
 share=np.log(D0/D1)
 for rho in (-1.,0.,.5,.9,1.):
  se=sqrt(np.sum(dlog**2+plog**2-2*rho*dlog*plog))
  yield [rho,D0/D1,share/(share+np.log(Y/B)),share/(share+np.log(Z/C)),r,r*np.exp(-t.ppf(.975,87)*se),r*np.exp(t.ppf(.975,87)*se)]
if __name__=='__main__':
 write('specificity.csv','rho distance_term borg_distance_share_log pulse_distance_share_log relative_Borg_to_pulse_growth lo95 hi95',specificity())
