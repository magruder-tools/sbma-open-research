"""Sequence contrasts, alternative blinded cohort and baseline-slope adjustment."""
from transition import *
from math import sqrt
from scipy.stats import t
from itertools import product
def data(k,w,trial):
 if trial==11:
  assert w in (24,48)
  return [(L[k,a]['n'+str(w)],L[k,a]['m0'],L[k,a]['sd0'],L[k,a].get('sd'+str(w),0),L[k,a]['change'+str(w)],L[k,a]['sd_change'+str(w)]) for a in arms]
 ans=[]
 for a in arms:
  x=V[k,a,w];b=B.get((k,a,w),{})
  ans.append((x['n'],b.get('m',0),b.get('sd',0),x['score_sd'],x['change_m'],x['change_sd']))
 return ans

def model(k,w,trial,adjust,shift=0,rounded=False):
 d=data(k,w,trial)
 x,y=d; n,m=x[0],y[0]
 db=x[1]-y[1]+shift
 raw=x[4]-y[4] if trial==11 or rounded else md(k,w)
 if not adjust:return raw,sqrt(x[-1]**2/n+y[-1]**2/m),min(n,m)-1,None,None
 ss=lambda j:sum((r[0]-1)*r[j]**2 for r in d)
 xx,yy,dd=ss(2),ss(3),ss(5)
 b=(yy-xx-dd)/(2*xx)
 df=n+m-3
 return raw-b*db,sqrt((dd-b*b*xx)/df*(1/n+1/m+db**2/xx)),df,db,b

def controls():
 for k,w,adjust in product(metrics,(24,48),[False,True]):
  if w==48 and adjust:continue
  xs=[]
  for trial in (6,11):
   d,se,df,db,b=model(k,w,trial,adjust)
   xs.append((d,se,df))
   u=t.ppf(.975,df)*se
   yield [k,w,int(adjust),trial,db,b,d,se,d-u,d+u]
  d0,s0,f0=xs[0];d1,s1,f1=xs[1]
  # Fixed-effect description only, with no claim that underlying effects coincide.
  se=(1/s0**2+1/s1**2)**(-.5)
  pooled=se**2*(d0/s0**2+d1/s1**2)
  u=t.ppf(.975,min(f0,f1))*se
  yield [k,w,int(adjust),'IV_mean',None,None,pooled,se,pooled-u,pooled+u]
  se=sqrt(s0*s0+s1*s1);u=t.ppf(.975,min(f0,f1))*se
  yield [k,w,int(adjust),'11_minus_06',None,None,d1-d0,se,d1-d0-u,d1-d0+u]

def cross():
 for adjust in (False,True):
  for k in metrics:
   d,se,df,db,b=model(k,144,6,adjust)
   u=t.ppf(.975,df)*se
   yield [k,int(adjust),db,b,d,se,d-u,d+u,sref(k),d/sref(k)]
def contrasts():
 for adjust in (False,True):
  for shifted in (False,True):
   if shifted and not adjust:continue
   for rounded in (False,True):
    x=model('QOL',144,6,adjust,-.10 if shifted else 0,rounded)
    y=model('QMG',144,6,adjust,.10 if shifted else 0,rounded)
    a,b=sref('QOL'),sref('QMG')
    d=x[0]/a-y[0]/b
    for rho in (-1.,0.,.5):
     u,v=x[1]/a,y[1]/b
     se=sqrt(u*u+v*v-2*rho*u*v)
     h=t.ppf(.975,89)*se
     yield [int(adjust),int(rounded),int(shifted),rho,d,se,d-h,d+h]
def same():
 k='QOL'
 n1,n2,low,high=period(k,48,72,True)
 p=md(k,48)-md(k,72);h=t.ppf(.975,min(n1,n2)-1)
 for rho in (0,.25,.50,.6,.75,.85,.9,1.,None):
  var=0
  for a in arms:
   x,y=V[k,a,48],V[k,a,72]
   u,v=x['change_sd'],y['change_sd']
   n=y['n']
   if rho is None:
    var+=((u+.005)*sqrt((x['n']-1)/(n-1))+v+.005)**2/n
   else:var+=(u*u+v*v-2*rho*u*v)/n
  se=sqrt(var)
  yield ['max' if rho is None else rho,p,se,p-h*se,p+h*se,low-h*se,high+h*se]
def sham():
 for k,w in product(metrics,(24,48,72,96,120)):
  n1,n2,lo,hi=period(k,w,w+24,True)
  yield [k,w,w+24,n1,n2,md(k,w)-md(k,w+24),lo,hi]
if __name__=='__main__':
 write('blind','metric week adjusted study baseline_difference beta estimate se lo95 hi95',controls())
 write('week144','metric adjusted baseline_difference beta estimate se lo95 hi95 fixed_48_sd scaled',cross())
 write('discordance','adjusted printed_change stressed_baseline rho scaled_QOL_minus_QMG se lo95 hi95',contrasts())
 write('switch','rho crude_switch_gap se lo95 hi95 subset_outer_lo subset_outer_hi',same())
 write('windows','metric start end nA_min nP_min P_minus_A lower upper',sham())

def base_range(k,w):
 # Integer baseline sums consistent with independently rounded raw mean and score at visit.
 limits=[]
 for a in arms:
  r=V[k,a,w];n=r['n'];b=B[k,a,w]['m'];m=r['score_m']
  lo,hi=sum_range(k,a,w)
  opt=[]
  for s in range(lo,hi+1):
   for z in range(ceil(n*(b-.0500001)),1+floor(n*(b+.0500001))):
    if abs((z+s)/n-m)<=.0500001:opt.append(z/n)
  limits.append(opt)
 return span([x-y for x,y in product(*limits)])
def sensitivity():
 out={}
 for k in ('QOL','QMG'):
  xs=data(k,144,6)
  db0=xs[0][1]-xs[1][1]
  for side,db in zip(('min','max'),base_range(k,144)):
   d,se,df,b,c=model(k,144,6,True,db-db0)
   out[k,side]=d/sref(k),se/sref(k)
   yield [k,side,db,d,se,d-t.ppf(.975,df)*se,d+t.ppf(.975,df)*se]
 a=out['QOL','min'];b=out['QMG','max']
 diff=a[0]-b[0];se=a[1]+b[1]
 yield ['contrast','stress',None,diff,se,diff-t.ppf(.975,89)*se,diff+t.ppf(.975,89)*se]
if __name__=='__main__':write('baseline_precision','metric edge baseline_A_minus_P adjusted se lo95 hi95',sensitivity())

def final_score_check(k):
 # K107 printed p.131 and p.135 raw-score between-sequence t tests at 144.
 test={'QMG':(-.6,.220),'QOL':(.2,.743)}
 delta,p=test[k]
 vals=[]
 for a in arms:
  r=V[k,a,144];n=r['n'];b=B[k,a,144]['m'];m=r['score_m']
  s,=set(sum_range(k,a,144))
  working=[]
  for z in range(ceil(n*(b-.0500001)),1+floor(n*(b+.0500001))):
   if abs((z+s)/n-m)>.0500001:continue
   low=(n-1)*(r['score_sd']-.0050001)**2+(z+s)**2/n
   high=(n-1)*(r['score_sd']+.0050001)**2+(z+s)**2/n
   for q in range(ceil(low),floor(high)+1):
    if (q-z-s)%2==0:working.append((z/n,(z+s)/n,q-(z+s)**2/n,n))
  vals.append(working)
 out=[]
 for x,y in product(*vals):
  n,m=x[-1],y[-1];raw=x[1]-y[1]
  s2=(x[2]+y[2])/(n+m-2)
  if abs(raw-delta)>.0500001:continue
  if match(2*t.sf(abs(raw)/sqrt(s2*(1/n+1/m)),n+m-2),p):out.append(x[0]-y[0])
 return span(out)
def scales():
 for k in ('QOL','QMG'):
  lo,hi=final_score_check(k)
  yield [k,'raw_test_baseline',lo,hi,None,None]
 for mode in ('change48','change144','baseline144','equal_weight'):
  ret=[]
  for k in ('QOL','QMG'):
   d=data(k,144,6)
   z0=d[0][1]-d[1][1]
   b=final_score_check(k)[0 if k=='QOL' else 1]
   delta,se,df,db,beta=model(k,144,6,True,b-z0)
   s=sref(k)
   if mode=='equal_weight':s=1
   elif mode!='change48':
    j=5 if mode=='change144' else 2
    s=sqrt(sum((x[0]-1)*x[j]**2 for x in d)/sum(x[0]-1 for x in d))
   ret.append((delta/s,se/s))
  diff=ret[0][0]-ret[1][0];v=ret[0][1]+ret[1][1]
  yield ['contrast',mode,diff,v,diff-t.ppf(.975,89)*v,diff+t.ppf(.975,89)*v]
if __name__=='__main__':write('weighting','metric convention estimate_or_db_min se_or_db_max lo95 hi95',scales())
