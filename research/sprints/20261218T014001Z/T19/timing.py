"""T20. Can a change in the mix of sessions span the reported JASMITT dip?"""
from sources import *
from design import cluster_design,calibrate,moment,influence,se
from scipy.stats import t

J=pd.read_csv(BASE/'japanese.csv')
def settings(d):
 am=d.PHDSESN.eq(0);late=d.PHDSESN.gt(0);fast=d.fast>=8
 return dict(AM8=am&fast,later=late,afternoon=d.PHDSESN.eq(1),evening=d.PHDSESN.eq(2),
             later_short=late&(d.fast<8),later_fast=late&fast,AM_short=am&(d.fast<8))
def comparison(r,d,des,window,model,study):
 y=d.LBXTST.copy()
 idx=d.cycle=='G';y.loc[idx]=1.021*y.loc[idx]+18.2
 ok=((d.RIAGENDR==1)&d.age.between(30,69)&d.w.gt(0)&y.notna()
       &d.BMXHT.notna()&d.BMXWT.notna()&d.bmi.notna()&window)
 if study=='Asian':ok=ok&d.group.eq(6)
 if ok.sum()<100:return None
 p=d.loc[ok]
 age=p.age.to_numpy();bmi=p.bmi.to_numpy()
 if model=='height_weight':
  x=np.column_stack([(age-r.age)/r.age_sd,(p.BMXHT-r.height)/r.height_sd,(p.BMXWT-r.weight)/r.weight_sd])
  x=np.column_stack([x,x*x-1])
 else:
  sd=4.5 if model=='BMI45' else 3.5
  x=moment(age,bmi,'age' if model=='age' else 'both',(r.age,r.age_sd,r.weight/(r.height/100)**2,sd))
 try:q=calibrate(p.w.to_numpy(),x)
 except (np.linalg.LinAlgError,RuntimeError):return None
 if 1/(q @ q)<60 or q.max()>.05:return None
 w=y.loc[ok].to_numpy()
 a,groups=des;units=a[ok.to_numpy()]
 size=sum(len(g) for g in groups)
 h=np.bincount(units,weights=influence(w,q,x),minlength=size)
 counts=np.bincount(units,minlength=size)
 df=sum(max(0,np.count_nonzero(counts[g])-1) for g in groups)
 return dict(n=len(q),neff=1/(q @ q),maxw=q.max(),df=df,mean=q @ w,se=se(h,groups),
             frac_fast=q @ (p.fast>=8).to_numpy(),bmi=q @ bmi),h
def compare(path):
 inputs={z:cycle(z,path) for z in 'GHI'}
 rows=[];fragile=[]
 for plan in ('GHI','HI'):
  d=pd.concat([inputs[z] for z in plan],ignore_index=True)
  des=cluster_design(d)
  for r in J.drop_duplicates('trial').itertuples(index=False):
   for model in ['height_weight','age','BMI35','BMI45']:
    for study in ('overall','Asian'):
     if study=='Asian' and plan!='GHI':continue
     group=dict(cycle=plan,trial=r.trial,model=model,survey=study)
     s={}
     for name,w in settings(d).items():
      v=comparison(r,d,des,w,model,study)
      if not v:fragile.append(dict(**group,window=name));continue
      s[name]=v
     if 'AM8' not in s:continue
     am,u=s['AM8']
     for name,(other,v) in s.items():
      if name=='AM8':continue
      ratio=other['mean']/am['mean']
      se_ratio=se((v-ratio*u)/am['mean'],des[1])
      half=t.ppf(.975,min(am['df'],other['df']))*se_ratio
      rows.append(dict(**group,window=name,am_n=am['n'],am_neff=am['neff'],am_maxw=am['maxw'],am=am['mean'],
        other_n=other['n'],other_neff=other['neff'],other_maxw=other['maxw'],other=other['mean'],
        other_is_fast=other['frac_fast'],ratio=ratio,lo=ratio-half,hi=ratio+half,se=se_ratio))
 return rows,fragile
def mixed(rows):
 for x in rows:
  if x['window'] not in ['later','afternoon','evening','later_short']:continue
  gap=1-x['ratio']
  for j in J.loc[J.trial==x['trial']].itertuples(index=False):
   midpoint=.5*(j.adjacent_change_1+j.adjacent_change_2)
   D=midpoint-j.middle_change;dip=D/(j.base_T+midpoint)
   yield dict(cycle=x['cycle'],trial=j.trial,week=j.week,model=x['model'],survey=x['survey'],window=x['window'],
       observed_fraction=dip,external_fraction=gap,
       required_if_endpoints_all_AM=dip/gap if gap>0 else np.nan,
       feasible=dip<=gap,min_mix_change=dip*(1-gap)/(gap*(1-dip)) if dip<=gap else np.nan,
       additive_required=100*D/(x['am']-x['other']) if gap>0 else np.nan)
def run(path):
 r,f=compare(path)
 put('timing',r);put('weak_support',f);put('mixture',list(mixed(r)))
if __name__=='__main__':
 import sys
 run(sys.argv[1] if len(sys.argv)>1 else None)
