"""M09b. Test limb muscle gain against independent injury and degeneration contexts."""
from pathlib import Path
import numpy as np,pandas as pd
from train import ot,cpm
from profile_similarity import ALT,mask
from profile_fit import parts,optimize,dist
from state_axis import pairs
from position_windows import select
def predict(ref,query,info,site):
 b=parts(query,site)
 one={};res=[]
 for restriction in ['all','without']:
  mat=ref if restriction=='all' else ref.loc[:,info.loc[ref.columns].family.ne(ALT)]
  a=parts(mat,site)
  for t,name in enumerate(query):
   gap_max=0
   for j,side in [(0,'odd'),(1,'even')]:
    w,_,gap=optimize(a[j],b[j][:,t]);gap_max=max(gap_max,gap)
    one[name,restriction,side]=dist(b[1-j][:,t],a[1-j]@w)
   one[name,restriction,'loss']=(one[name,restriction,'even']+one[name,restriction,'odd'])/2
   one[name,restriction,'gap']=gap_max
 for name in query:
  row={'sample':name,'loss':one[name,'all','loss'],'no_limb_loss':one[name,'without','loss'],
   'gap_max':max(one[name,r,'gap'] for r in ['all','without'])}
  for j,k in [('loss','gain'),('even','even_gain'),('odd','odd_gain')]:
   row[k]=1-one[name,'all',j]/one[name,'without',j]
  res.append(row)
 return pd.DataFrame(res).set_index('sample')
def checked(development,q,ind,st):
 # The previously published M08 per-library fits supply a direct cross-check.
 base=pd.read_csv(development/'profile_improvement.csv',index_col='query')
 assert set(st.group)==set(['treated','disease'])
 for label,tag in [('disease','D'),('treated','T')]:
  wanted=base[base.index.str.fullmatch(tag+'[0-9]+')&base.held_study.eq(0)].limb_muscle_cv_gain
  observed=ind.loc[st.group[st.group.eq(label)].index,'gain']
  assert np.allclose(np.sort(wanted),np.sort(observed),rtol=0,atol=2e-6),(wanted,observed)
def fit_cohort(st,inputs,frozen,markers,development):
 info,_,r,q,chrom=inputs
 available=r.index.intersection(st.x.index)
 used=frozen.intersection(available);marker=markers.intersection(available)
 cols=info.loc[r.columns].study.astype(str).ne(st.study)
 desc=dict(study=st.study,cohort=st.key,kind=st.kind,mapped_universe=len(available),used=len(used),markers=len(marker),references=cols.sum())
 if len(used)<.90*len(frozen):
  return [{**desc,'status':'insufficient mapped genes'}],[]
 assert len(marker)>=.90*len(markers)
 ref=cpm(r.loc[available,cols])
 x=cpm(st.x.loc[available])
 grp=st.group
 med=cpm(x.T.groupby(grp).median().T)
 med.columns=['med_'+s for s in med]
 assert not set(x)&set(med)
 data=pd.concat([med,x],axis=1)
 fit=predict(ref.loc[used],data.loc[used],info,chrom.loc[used])
 fit['fraction']=data.loc[marker].sum()/1e6
 if st.key=='amir':checked(development,q,fit,st)
 summary=[]
 for label in sorted(grp.unique()):
  central=fit.loc['med_'+label]
  sub=fit.loc[grp[grp.eq(label)].index]
  row={**desc,'status':'calculated','group':label,'units':len(sub),**central.to_dict()}
  row['gap_max']=max(sub.gap_max.max(),central.gap_max)
  for k in ['gain','fraction']:
   row[k+'_mean']=sub[k].mean()
   row[k+'_min']=sub[k].min()
   row[k+'_max']=sub[k].max()
  summary.append(row)
 effects=[]
 for p,q in pairs(st):
  a,b=[fit.loc['med_'+g] for g in [p,q]]
  effects.append(dict(study=st.study,cohort=st.key,exposed=p,reference=q,
   gain_change=a.gain-b.gain,fraction_ratio=a.fraction/b.fraction,
   gain_unit_mean_change=fit.loc[grp[grp.eq(p)].index,'gain'].mean()-fit.loc[grp[grp.eq(q)].index,'gain'].mean(),
   fraction_unit_mean_ratio=fit.loc[grp[grp.eq(p)].index,'fraction'].mean()/fit.loc[grp[grp.eq(q)].index,'fraction'].mean()))
 return summary,effects
def main(cohorts,inputs,dest):
 rows=[];effects=[]
 frozen=mask(inputs[2])[25];markers=pd.Index(select(inputs).symbol)
 assert len(frozen)==12180 and len(markers)==100
 for st in cohorts:
  if st.kind=='FPKM':continue
  print('Profile',st.key,flush=True)
  s,e=fit_cohort(st,inputs,frozen,markers,Path(__file__).parent/'results')
  rows.extend(s);effects.extend(e)
 ot(dest/'severity_profiles.csv',pd.DataFrame(rows))
 ot(dest/'severity_effects.csv',pd.DataFrame(effects))
