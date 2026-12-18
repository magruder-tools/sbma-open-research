"""M09c. Cross-check panel selection and aggregate changes using direct abundance ratios."""
import math
from pathlib import Path
import numpy as np,pandas as pd
from scipy.stats import gmean
from train import mapping
from state_axis import ROOT,excluded

def check_features(cohorts,folder,dest):
 m=mapping(folder)
 one=m.symbol.value_counts()
 z=m[m.type.eq('protein_coding')&m.chrom.isin(['chr'+str(i) for i in range(1,20)])]
 omit=excluded(ROOT/'results')
 pool=sorted(s for s in z.symbol if one[s]==1 and s not in omit and not s.startswith(('Hist','Rpl','Rps','H1c','H2c','H3c','H4c')))
 days=['day14','day30','day90','injury_ad','injury_if']
 for k in days:pool=[s for s in pool if s in cohorts[k].x.index]
 changes={};bounds={};base={}
 for k in days:
  st=cohorts[k]
  x=st.x.loc[pool].to_numpy()
  assert st.group.iloc[:4].isin(['saline','CTL']).all() and st.group.iloc[4:].isin(['DN','injured']).all()
  a=(x[:,4:]+.5)/(x[:,:4]+.5)
  changes[k]=np.log(gmean(a,axis=1))/math.log(2)
  bounds[k]=np.log2(gmean(np.sort(a,axis=1)[:,:3],axis=1))
  base[k]=x[:,:4].mean(axis=1)
 c=pd.DataFrame(changes,index=pool);b=pd.DataFrame(base,index=pool);loo=pd.DataFrame(bounds,index=pool)
 eligible=(b.iloc[:,:3].mean(axis=1)>=1)&(b.iloc[:,3:].mean(axis=1)>=1)
 chosen=pd.read_csv(dest/'state_features.csv')
 for key,ds,controls in [('N',days[:3],days[3:]),('R',days[3:],days[:3]),('H',[],days)]:
  metric=-c[controls].abs().max(axis=1)
  keep=eligible.copy()
  if key!='H':
   keep&=(metric>-1.5)&c[ds].gt(1).all(axis=1)
   metric+=loo[ds].min(axis=1)
  idx=metric[keep].sort_values(ascending=False,kind='stable').index[:100 if key=='H' else 50]
  selected=chosen[chosen.panel==key]
  assert list(idx)==list(selected.symbol),key
  assert np.allclose(metric.loc[idx],selected.metric)
def check(cohorts,folder,dest):
 cohort={s.key:s for s in cohorts}
 check_features(cohort,folder,dest)
 f=pd.read_csv(dest/'state_features.csv')
 genes={p:f.loc[(f.panel==p)&(f['rank']<=(25 if p!='H' else 100)),'symbol'].tolist() for p in 'NRH'}
 genes['four']=['Runx1','Myog','Ncam1','Chrng']
 rows=pd.read_csv(dest/'state_effects.csv')
 traditional=pd.read_csv(dest/'state_conventional.csv')
 assert len(rows)==len(traditional)
 for i,row in rows.iterrows():
  st=cohort[row.cohort]
  diffs={}
  for key,markers in genes.items():
   marker=[s for s in markers if s in st.x.index]
   case=st.select(row.exposed).loc[marker].values+.5
   ctrl=st.select(row.reference).loc[marker].values+.5
   diffs[key]=math.log2(gmean(case.ravel())/gmean(ctrl.ravel()))
  assert abs((diffs['N']-diffs['R'])-row.delta)<1e-7
  assert abs((diffs['N']-diffs['H'])-row.delta_N_H)<1e-7
  if len(set(genes['four'])&set(st.x.index))==4:
   assert abs(diffs['four']-diffs['H']-traditional.iloc[i].conventional)<1e-7
 for key in ['severity_profiles','severity_common']:
  z=pd.read_csv(dest/(key+'.csv')).dropna(subset=['gain'])
  assert (1-z.loss/z.no_limb_loss-z.gain).abs().max()<1e-6
  assert z.gap_max.max()<2e-5
 print('All feature ranks, score changes, marker checks and held-out gains verified.')

def previous_check(cohorts,dest):
 cohort={s.key:s for s in cohorts}
 f=pd.read_csv(ROOT/'results'/'features.csv')
 old=f[(f.axis=='N')&(f['rank']<=25)]
 for _,r in pd.read_csv(dest/'state_previous.csv').iterrows():
  st=cohort[r.cohort]
  def level(group):
   v=st.select(group)+r.offset
   z=[gmean(v.loc[v.index.intersection(old[old.sign==i].symbol)].to_numpy().ravel()) for i in [1,-1]]
   return np.array([z[0]/z[1],gmean(v.loc['Chrng']/v.loc['Chrne'])])
  expected=np.log2(level(r.exposed)/level(r.reference))
  assert np.allclose(expected,[r.M02_N,r.ratio],atol=1e-6)
 print('Earlier M01 ratio variant and M02 panels checked.')
