"""Preselected library scores and independent-unit contrasts. No participant outputs."""
import itertools,math,sys
import numpy as np
import pandas as pd
from scipy.stats import t
from pathlib import Path
from train import ot
from matrices import load
PRIMARY=['gamma_epsilon','A','N','A_minus_N']
EXTRA='Slc6a8 Chrng Chrne Eda2r Ar Gapdh Acta1 Ttn Des Gamt Ckm Gatm Ckmt2'.split()
pairs={
 'ar52':[('AR113Q','WT'),('ASO','AR113Q'),('ASO','WT')],
 'ar26':[('AR113Q','WT')], 'ar5':[('AR113Q','WT')],
 'dn21ta':[('DEN','sham')], 'dn21edl':[('DEN','sham')], 'hu':[('168h','0h')],
 'dn14':[('DENV','CTL')], 'bac15':[('SBMA','rescue')], 'bac26':[('SBMA','rescue')],
 'human':[('case_vehicle','control_vehicle'),('case_drug','case_vehicle'),('control_drug','control_vehicle')],
 'indarko':[('cARKO_DHT','Control_DHT'),('cARKO_Sham','Control_Sham'),('Control_DHT','Control_Sham'),('cARKO_DHT','cARKO_Sham')],
 'orx':[('WT_ORX','WT_SHAM'),('KO_ORX','KO_SHAM')], 'dht':[('WT_DHT','WT_Empty'),('KO_DHT','KO_Empty')],
 'gc':[('Male_CORT','Male_VEH'),('Female_CORT','Female_VEH')],
 'sca1':[('case','WT')], 'r62':[('case','WT')], 'prog':[('KO','Ctrl')]}
def shift(x,y):
 d=x.mean()-y.mean()
 a,b=len(x),len(y)
 s=x.var(ddof=1)/a;z=y.var(ddof=1)/b
 h=t.ppf(.975,(s+z)**2/(s**2/(a-1)+z**2/(b-1)))*np.sqrt(s+z) if s+z else 0.
 loo=np.r_[(x.sum()-x)/(a-1)-y.mean(),x.mean()-(y.sum()-y)/(b-1)]
 return {'delta':d,'welch_low':d-h,'welch_high':d+h,'loo_low':loo.min(),'loo_high':loo.max()}
def exact(x,y):
 comb=list(itertools.combinations(range(len(x)+len(y)),len(x)))
 z=np.r_[x,y]
 sm=z[np.array(comb)].sum(axis=1)
 d=sm/len(x)-(z.sum()-sm)/len(y)
 return np.count_nonzero(np.abs(d)>=abs(d[0])-1.e-10)/len(d)
def holm(p):
 o=np.argsort(p)
 adj=np.minimum(1,np.maximum.accumulate(np.array(p)[o]*np.arange(len(p),0,-1)))
 return adj[np.argsort(o)]
def measure(st,features):
 human=st.name=='human'
 def sym(g):return g.upper() if human else g
 logs=st.log();raw=st.raw();med=st.log('median')
 def gene(name,method=logs):
  return method.loc[sym(name)] if sym(name) in method.index else pd.Series(np.nan,index=st.X.columns)
 scores={g:gene(g) for g in EXTRA}
 coverage=[]
 for g in EXTRA:
  r=gene(g,raw)
  coverage.append(dict(study=st.name,readout=g,n_mapped=int(r.notna().all()),n_libraries=len(r),
                       pooled_zero_n=r.eq(0).sum() if r.notna().all() else None,
                       minimum=r.min() if not human else None,pooled_median=r.median()))
 for pc,tag in [(.5,'gamma_epsilon'),(.05,'gamma_epsilon_pc005'),(2.,'gamma_epsilon_pc2')]:
  scores[tag]=np.log2((gene('Chrng',raw)+pc)/(gene('Chrne',raw)+pc))
 for g in ['Slc6a8','Chrng','Chrne','Eda2r','Ar','Gamt','Ckm','Gatm','Ckmt2']:
  scores[g+'_median']=gene(g,med)
 scores['Slc6a8_struct']=gene('Slc6a8')-sum(gene(g) for g in ['Acta1','Ttn','Des'])/3
 scores['Slc6a8_gapdh']=gene('Slc6a8')-gene('Gapdh')
 for num,mode,vals in [(25,'',logs),(10,'_top10',logs),(50,'_top50',logs),(25,'_median',med),
                        (25,'_pc01',st.log(pseudo=.1)),(25,'_pc2',st.log(pseudo=2.))]:
  for axis in ['A','N']:
   delta=0.
   for sign in [1,-1]:
    fs=features[(features.axis==axis)&(features.sign==sign)&(features['rank']<=num)]
    assert len(fs)==num
    genes=[sym(g) for g in fs.symbol];assert len(set(genes))==num
    kept=[g for g in genes if g in vals.index]
    if len(kept)>=.8*num:delta+=sign*vals.loc[kept].mean()
    else:delta=pd.Series(np.nan,index=st.X.columns)
    if mode in ('','_top10','_top50'):
     coverage.append(dict(study=st.name,readout=axis+mode+('+' if sign>0 else '-'),n_mapped=len(kept),
          n_libraries=len(st.X.columns),pooled_zero_n=int((raw.loc[kept]==0).sum().sum()),
          missing='|'.join(g for g in genes if g not in kept)))
   scores[axis+mode]=delta
  scores['A_minus_N'+mode]=scores['A'+mode]-scores['N'+mode]
 return pd.DataFrame(scores),coverage
def results(st,scores):
 for num,base in pairs[st.name]:
  for target in scores.columns:
   s=scores[target]
   def grp(g):
    here=s[st.group==g]
    return here.groupby(st.unit.loc[here.index]).mean()
   x,y=grp(num),grp(base)
   r=dict(study=st.name,numerator=num,comparator=base,metric=target,n_num=len(x),n_ref=len(y),status='ok')
   if s[st.group.isin([num,base])].isna().any():
    r['status']='missing marker or coverage';yield r;continue
   if st.name=='human':
    if num.endswith('_drug'):
     assert set(x.index)==set(y.index);d=x-y
    else:assert not set(x.index)&set(y.index);d=x-y.mean()
    r.update(delta=d.mean(),above_reference_n=int((d>0).sum()),below_reference_n=int((d<0).sum()))
   else:
    assert not set(x.index)&set(y.index)
    r.update(shift(x.values,y.values))
    if target in PRIMARY+['Slc6a8','Slc6a8_struct','Slc6a8_median']:r['exact_2s']=exact(x.values,y.values)
   yield r
def finish(tab):
 df=pd.DataFrame(tab)
 primary=(df.study=='ar52')&(df.numerator=='ASO')&(df.comparator=='AR113Q')&df.metric.isin(PRIMARY)
 if primary.any():
  assert primary.sum()==4 and df.loc[primary,'exact_2s'].notna().all()
  df.loc[primary,'holm_4']=holm(df.loc[primary,'exact_2s'])
 return df
def main(folder,dest,only=None,label=''):
 fs=pd.read_csv(dest/'features.csv')
 tab=[];cov=[]
 for st in load(folder,only=only):
  scores,c=measure(st,fs)
  tab+=list(results(st,scores));cov+=c
  print(st.name,flush=True)
 ot(dest/f'{label}contrasts.csv',finish(tab));ot(dest/f'{label}coverage.csv',pd.DataFrame(cov))
if __name__=='__main__':main(Path(sys.argv[1]),Path(sys.argv[2]))
