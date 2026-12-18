"""Human Fig 4 contrasts and mouse survival screen. Never pool participants or infer UCL sample sizes."""
import pandas as pd,numpy as np
from pathlib import Path
from scipy.stats import false_discovery_control as bh, norm
R=Path(__file__).resolve().parent
out=R/'results'; out.mkdir(exist_ok=True)
def inp(k):return pd.read_csv(R/'inputs'/f'{k}.csv')
def save(x,k):x.to_csv(out/f'{k}.csv',index=False,float_format='%.11g')
d=inp('blood_table')
assert len(d)==1120 and not (d.r*d.pixel_index<0).any()
assert (d.pixel_index==0).sum()==5
pixels=[]
for name,f in d.groupby('Study'):
 z=f.r*f.pixel_index
 pixels.append(dict(cohort=name,n=len(z),same=sum(z>0),opposite=sum(z<0),neutral=sum(z==0),rank=f.r.corr(f.pixel_index,method='spearman'),different_r_t_sign=sum(f.r*f.t<0)))
save(pd.DataFrame(pixels),'blood_image_check')
shared=['CK','Creatinine','ALT','AST','Glucose']
ranks=[];comp=[]
for t in shared:
 f=d[d.trait==t];a=f.query("Study=='NIH'").set_index('Protein');b=f.query("Study=='UCL'").set_index('Protein')
 assert len(a)==len(b)==40 and not set(a.index)-set(b.index)
 x=pd.DataFrame({col+'_'+name:z[col] for name,z in [('NIH',a),('UCL',b)] for col in ['r','t','P','pixel_index']})
 x['lab']=t;x['same_direction']=x.r_NIH*x.r_UCL>0;x['absolute_gap']=abs(x.r_NIH-x.r_UCL)
 x['gap_rank']=x.absolute_gap.rank(ascending=False,method='min')
 x['mean_abs_floor']=np.minimum(abs(x.r_NIH),abs(x.r_UCL))
 x['both_nominal']=(x.P_NIH<.05)&(x.P_UCL<.05)
 for site in ['NIH','UCL']:x['BH40_'+site]=bh(x['P_'+site].values)
 ranks.append(x.reset_index())
 print(t,int(x.same_direction.sum()),'largest shift',x.absolute_gap.idxmax(),x.absolute_gap.max())
 for floor in [0,.1,.2,.3,.4,.5]:
  for excl in [False,True]:
   s=x[x.mean_abs_floor>=floor];s=s.drop('EDA2R',errors='ignore') if excl else s
   comp.append(dict(lab=t,min_magnitude_both=floor,exclude_EDA2R=excl,eligible=len(s),agree=s.same_direction.sum(),disagree=(~s.same_direction).sum(),both_p05=s.both_nominal.sum(),both_p05_disagree=(s.both_nominal&~s.same_direction).sum(),rank_corr=s.r_NIH.corr(s.r_UCL,method='spearman') if len(s)>=3 else np.nan))
w=pd.concat(ranks);save(w,'blood_pairs')
c=pd.DataFrame(comp);save(c,'blood_comparison')
assert w.query("Protein=='EDA2R' and lab=='Creatinine'").gap_rank.item()==1
assert w.query("lab=='CK'").same_direction.sum()==40 and w.query("lab=='Creatinine'").same_direction.sum()==10
print(c[(~c.exclude_EDA2R)&(c.min_magnitude_both.isin([0,.2,.4]))].to_string(index=False))
# Compare reported r and t only as a diagnostic. A mixed or adjusted slope may differ from an unadjusted r.
j=d.groupby(['Study','trait']).apply(lambda q:pd.Series(dict(n=len(q),same_sign_rt=(q.r*q.t>0).sum(),different_sign_rt=(q.r*q.t<0).sum(),nominal_discordant=((q.r*q.t<0)&(q.P<.05)).sum())),include_groups=False)
save(j.reset_index(),'blood_statistic_check')
# Survival and expression screens
m=inp('mouse_proteins').set_index('Protein')
assert len(m)==92 and m.index.is_unique and np.allclose(m.P,2*norm.sf(abs(m.Z)),atol=1e-7)
m['BH_survival_92']=bh(m.P);m['BH_group_92']=bh(m.P_group)
m['HR_low']=np.exp(m.Beta-1.96*m.se);m['HR_high']=np.exp(m.Beta+1.96*m.se)
for k in ['Eda2r','Rgma']:m.loc[k,'BH_survival_two_only']=bh(m.loc[['Eda2r','Rgma'],'P'].to_numpy())[['Eda2r','Rgma'].index(k)]
lk=inp('mouse_lookup')
for col,suffix in [('log2FoldChange','_lfc'),('padj','_padj')]:
 m=m.join(lk.pivot(index='gene',columns='contrast',values=col).add_suffix(suffix))
m['matched_RNA']=m.AR52_lfc.notna()
m['screen_joint']=(m.P<.05)&(m.Beta>0)&(m.BH_group_92<.05)&(m.Log2FoldChange>0)&(m.AR52_padj<.05)&(m.AR52_lfc>0)
m['screen_plus_SCA1_HD']=m.screen_joint&(m.SCA1_lfc>0)&(m.SCA1_padj<.05)&(m.R6_lfc>0)&(m.R6_padj<.05)
# Uppercase matches in human data are a lookup aid, not orthology inference. Do not merge ambiguous rows.
u=inp('blood_extension')
for name,sub in u.groupby('Study'):
 h=sub[~sub.duplicated('Protein',keep=False)].set_index('Protein')
 for k in ['Log2FoldChange','padj','P','AboveLOD']:m[name+'_'+k]=m.index.str.upper().map(h[k])
m['both_human_up']=(m.NIH_Log2FoldChange>0)&(m.UCL_Log2FoldChange>0)&(m.NIH_padj<.05)&(m.UCL_padj<.05)
save(m.reset_index().sort_values('P'),'mouse_screen')
print('matched',m.matched_RNA.sum(),'screen',m[m.screen_joint].index.tolist(),'cross',m[m.screen_plus_SCA1_HD].index.tolist())
print(m.loc[['Tnfrsf12a','Eda2r','Rgma','Fas'],['BH_survival_92','BH_group_92','HR_low','HR_high','NIH_padj','UCL_padj']].round(5))
print('Human top',w.query("Protein=='EDA2R' & lab=='Creatinine'").to_string(index=False))
assert m.matched_RNA.sum()==67 and set(m[m.screen_plus_SCA1_HD].index)=={'Eda2r','Tnfrsf12a'}
# Margins as a safeguard against over-interpreting sign concordance.
base=[]
for lab,a in w.groupby('lab'):
 n=len(a);p=int((a.r_NIH>0).sum());q=int((a.r_UCL>0).sum())
 base.append([lab,n,p,q,(a.r_NIH*a.r_UCL>0).sum(),(a.t_NIH*a.t_UCL>0).sum(),max(q,n-q),p*q/n+(n-p)*(n-q)/n,a.r_NIH.corr(a.r_UCL,method='spearman')])
save(pd.DataFrame(base,columns='lab n NIH_positive UCL_positive same_r same_t UCL_constant_best marginal_random_expected spearman_r'.split()),'sign_context')
