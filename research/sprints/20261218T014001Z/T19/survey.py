"""Survey analysis. Reproducible without redistributing any participant files."""
from sources import *
from design import cluster_design,estimate,se
from scipy.stats import t

targets={'TST':(621,35),'EST':(60,4),'AND':(100,9)}
def gap(name,r):
 base,e=targets[name]
 v=e*e;u=r['se']**2;df=(v+u)**2/(v*v/56+u*u/r['df'])
 delta=base-r['mean'];h=t.ppf(.975,df)*np.sqrt(v+u)
 return dict(raw_gap=delta,raw_gap_lo=delta-h,raw_gap_hi=delta+h)
def collect(path=None,plans=('G','H','GH','I','HI','GHI','P','L')):
 inputs={z:cycle(z,path) for z in YEAR if any(z in p for p in plans)}
 rows=[];alt=[];joint=[];missing=[]
 for plan in plans:
  d=pd.concat([inputs[z] for z in plan],ignore_index=True)
  des=cluster_design(d)
  assert d.PHDSESN.dropna().isin([0,1,2]).all()
  am=d.PHDSESN.eq(0);late=d.PHDSESN.gt(0)
  morning=am&(d.fast>=8)
  fed=late&(d.fast<8)
  windows={'all':d.base,'AM8':d.base&morning,'later':d.base&late,'later_short':d.base&fed}
  measures=['TST'] if 'G' in plan else (['EST','AND'] if plan=='P' else ['TST','EST','AND'] if plan=='L' else ['TST','EST'])
  for marker in measures:
   values=d['LBX'+marker].copy()
   eligible=d.base&d.w.gt(0)&values.notna()
   bm=eligible&d.bmi.notna()
   if len(plan)==1:
    missing.append(dict(cycle=plan,test=marker,exam_men_37_79=d.base.sum(),usable_hormone=eligible.sum(),
       with_BMI=bm.sum(),with_BMI_session=(bm&d.PHDSESN.notna()).sum(),with_BMI_session_fast=(bm&d.PHDSESN.notna()&d.fast.notna()).sum()))
   for conversion in (['G_raw','G_ngdL','G_ngmL'] if 'G' in plan else ['released']):
    vals=values.copy()
    if conversion in ['G_ngdL','G_ngmL']:
     idx=d.cycle=='G';vals.loc[idx]=1.021*vals.loc[idx]+(.182 if conversion=='G_ngdL' else 18.2)
    label=dict(cycle=plan,test=marker,conversion=conversion)
    series={}
    for window,mask in windows.items():
     jk=(window in ['all','AM8']) and (conversion in ['G_ngdL','released'])
     r,a=estimate(d,des,d.w,vals,mask,jk=jk)
     series[window]=(r,a)
     rows.append(dict(**label,window=window,**r,**gap(marker,r)))
    f,u=series['AM8']
    for window in ['later','later_short']:
     g,v=series[window];z=g['mean']-f['mean'];sd=se(v-u,des[1])
     h=t.ppf(.975,min(f['df'],g['df']))*sd
     joint.append(dict(**label,window=window,AM8_mean=f['mean'],later_mean=g['mean'],difference=z,
                       percent=100*z/f['mean'],se=sd,lo=z-h,hi=z+h))
    if conversion!='released' or plan in ('H','I'):continue
    # An alternative calibration changes one restriction at a time.
    for window in ('all','AM8'):
     m=windows[window]
     for k in ('none','age','means','both'):
      r,_=estimate(d,des,d.w,vals,m,kind=k)
      alt.append(dict(**label,window=window,variant=k,**r))
     for variant,mask in [('white',d.RIDRETH3==3 if 'RIDRETH3' in d else d.group==3),
                          ('no_diabetes_cancer',(d.DIQ010==2)&(d.MCQ220==2))]:
      r,_=estimate(d,des,d.w,vals,m&mask)
      alt.append(dict(**label,window=window,variant=variant,**r))
     if marker=='TST':
      # Recalibrating after truncation is secondary. The main tail analysis leaves weights fixed.
      r,_=estimate(d,des,d.w,vals,m&(vals<=950))
      alt.append(dict(**label,window=window,variant='recalibrated_le950',**r))
      for age,sd,bmi,bs in [(51,10,28,5),(55,10,28,5),(53,10,27,5),(53,10,29,5),(53,10,26,4),(53,10,30,6),(53,10,28,4),(53,10,28,6)]:
       r,_=estimate(d,des,d.w,vals,m,targets=(age,sd,bmi,bs))
       alt.append(dict(**label,window=window,variant=f'age{age}_bmi{bmi}_sd{bs}',**r))
    for variant,mask in [('AMany',am),('food_AM8',am&(d.foodfast>=8)),('AM8_to_24',morning&(d.fast<24))]:
     r,_=estimate(d,des,d.w,vals,d.base&mask)
     alt.append(dict(**label,window='AM8',variant=variant,**r))
    if marker=='TST' and plan=='HI':
     r,_=estimate(d,des,d.wf,vals,d.base&am&d.wf.gt(0))
     alt.append(dict(**label,window='AM8',variant='glucose_subsample_weights',**r))
 return rows,joint,alt,missing

def run(path):
 for k,r in zip(['survey','session','sensitivity','missingness'],collect(path)):
  put(k,r)
if __name__=='__main__':
 import argparse
 p=argparse.ArgumentParser(description=__doc__)
 p.add_argument('--source-dir',help='Directory containing original CDC XPT files. Omit to use CDC public downloads in memory.')
 run(p.parse_args().source_dir)
