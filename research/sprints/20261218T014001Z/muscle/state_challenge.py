"""M09b,c. Common-denominator profiles, a distinct estimator and a conventional marker check."""
from pathlib import Path
import numpy as np,pandas as pd
from scipy.optimize import nnls
from train import cpm,ot
from profile_similarity import ALT,mask
from state_profile import predict
from state_axis import pairs,OMIT
from position_windows import select
FOUR='Myog Ncam1 Chrng Runx1'.split()
def conventional(cohorts,features,dest):
 h=features[features.panel=='H'].symbol
 markers=FOUR+[g for g in OMIT if g not in FOUR]
 rows=[]
 for st in cohorts:
  m=st.x.index.intersection(h)
  assert len(m)>=80
  z=np.log2(st.x.reindex(markers)+.5)-np.log2(st.x.loc[m]+.5).mean(axis=0)
  for p,q in pairs(st):
   a=z.loc[:,st.group.eq(p)];b=z.loc[:,st.group.eq(q)]
   diff=a.mean(axis=1)-b.mean(axis=1)
   rows.append(dict(study=st.study,cohort=st.key,exposed=p,reference=q,
    conventional=diff.loc[FOUR].mean(skipna=False),**diff.to_dict()))
 ot(dest/'state_conventional.csv',pd.DataFrame(rows))
def root_gain(ref,q,info,chrom):
 def roots(x):
  z=(x+.5).values
  return np.sqrt(z/z.sum(axis=0))
 costs={}
 for condition in ['all','without']:
  x=ref if condition=='all' else ref.loc[:,info.loc[ref.columns].family.ne(ALT)]
  loss=[]
  for parity in [1,0]:
   hold=chrom.mod(2)==parity
   a=roots(x.loc[~hold]);b=roots(q.loc[~hold]);c=roots(x.loc[hold]);d=roots(q.loc[hold])
   w=np.column_stack([nnls(a,v)[0] for v in b.T])
   fitted=c@w;fitted/=np.linalg.norm(fitted,axis=0)
   loss.append(((d-fitted)**2).sum(axis=0)/2)
  costs[condition]=np.mean(loss,axis=0)
 return 1-costs['all']/costs['without']
def common(cohorts,inputs,dest):
 info,_,r,q,chrom=inputs
 chosen=[st for st in cohorts if st.kind!='FPKM']
 available=r.index
 for st in chosen:available=available.intersection(st.x.index)
 used=mask(r)[25].intersection(available)
 markers=pd.Index(select(inputs).symbol).intersection(available)
 assert len(markers)==100
 omit={st.study for st in chosen}
 refs=info.loc[r.columns].study.astype(str).isin(omit)
 assert set(info.loc[r.columns[refs]].study.astype(str))=={'305395','202787'}
 ref=cpm(r.loc[available,~refs])
 desc=[];data={}
 for st in chosen:
  x=cpm(st.x.loc[available])
  med=cpm(x.T.groupby(st.group).median().T)
  for g in med:
   i=len(desc)
   desc.append(dict(study=st.study,cohort=st.key,group=g,kind=st.kind,available=len(available),
    used=len(used),references=len(ref.T),fraction=med.loc[markers,g].sum()/1e6))
   data[i]=med[g]
 site=chrom.loc[used]
 result=predict(ref.loc[used],pd.DataFrame(data).loc[used],info,site)
 result['root_gain']=root_gain(ref.loc[used],pd.DataFrame(data).loc[used],info,site)
 ot(dest/'severity_common.csv',pd.concat([pd.DataFrame(desc),result],axis=1))
def previous(cohorts,dest):
 # The M01 ratio here uses rescaled per-million inputs, not the original raw count scale.
 f=pd.read_csv(Path(__file__).parent/'results'/'features.csv')
 old=f[(f.axis=='N')&(f['rank']<=25)]
 rows=[]
 for st in cohorts:
  a,b=[st.x.index.intersection(old.loc[old.sign==s,'symbol']) for s in [1,-1]]
  assert min(len(a),len(b))>=20
  for off in [.5,.05,2]:
   mat=np.log2(st.x.reindex(list(a)+list(b)+['Chrng','Chrne'])+off)
   score=mat.loc[a].mean()-mat.loc[b].mean()
   ratio=mat.loc['Chrng']-mat.loc['Chrne']
   for i,j in pairs(st):
    case,ctrl=[st.group.eq(l) for l in [i,j]]
    def change(v):return v[case].mean()-v[ctrl].mean()
    rows.append(dict(study=st.study,cohort=st.key,exposed=i,reference=j,offset=off,n_up=len(a),n_down=len(b),
      M02_N=change(score),Chrng=change(mat.loc['Chrng']),Chrne=change(mat.loc['Chrne']),ratio=change(ratio),
      gamma_zero=(st.x.loc['Chrng',case|ctrl]==0).sum(),epsilon_zero=(st.x.loc['Chrne',case|ctrl]==0).sum()))
 ot(dest/'state_previous.csv',pd.DataFrame(rows))
