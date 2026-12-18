"""Between-arm log contrasts. No cross-study pooling or tests of efficacy."""
from pathlib import Path
import numpy as np,pandas as pd
R=Path(__file__).resolve().parent;I=R/'inputs';O=R/'results';O.mkdir(exist_ok=True)
def save(d,k):pd.DataFrame(d).to_csv(O/(k+'.csv'),index=False,float_format='%.11g')
x=pd.read_csv(I/'gene_data.csv')
assert len(x)==182 and x.groupby(['study','sample']).size().max()==1
genes=['Eda2r','Eda','Tnfrsf12a','Tnfsf12','Rgma']
assert (x[['Eda2r','Eda']]>0).all().all()
v=x[['study','arm','sample','unit']].copy()
for a,b in [('Eda2r','Eda'),('Tnfrsf12a','Tnfsf12'),('Eda2r','Tnfrsf12a')]:
 v[a+'_over_'+b]=np.log2((x[a]/x[b]).where((x[a]>0)&(x[b]>0)))
for g in genes:
 for scale,col in [('median','median_factor'),('total','library_sum')]:
  v[g+'_'+scale]=np.log2((x[g]/x[col]).where((x[g]>0)&~x.study.isin(['DN14','unload'])))
cols=v.columns[4:].tolist()
u=v.groupby(['study','arm','unit'],as_index=False)[cols].agg(lambda a:a.mean(skipna=False))
u['n_library']=v.groupby(['study','arm','unit']).size().to_numpy()
assert (u.query("study=='human'").n_library==3).all() and (u.query("study.str.startswith('BAC')").n_library==2).all()
save(u,'unit_log2')
contrast=[]; group=[]
def cmp(study,h,l,paired=False,custom=None):
 z=u[u.study==study].copy() if custom is None else custom
 a=z[z.arm==h].set_index('unit');b=z[z.arm==l].set_index('unit')
 assert min(len(a),len(b))>=2
 if paired:assert set(a.index)==set(b.index)
 for var in cols:
  A,B=a[var],b[var]
  if A.isna().any() or B.isna().any():continue
  cv=A.mean()-B.mean()
  if paired:
   dif=A-B;dr=[dif.drop(i).mean() for i in dif.index];win=sum(dif>0);pairs=len(A)
  else:
   dr=[A.drop(i).mean()-B.mean() for i in A.index]+[A.mean()-B.drop(i).mean() for i in B.index]
   win=sum(t>s for t in A for s in B);pairs=len(A)*len(B)
  contrast.append([study,h,l,var,len(A),len(B),paired,2**cv,2**min(dr),2**max(dr),int(win),pairs,2**A.min(),2**A.max(),2**B.min(),2**B.max(),2**A.mean(),2**B.mean()])
for study,h,l in [('AR5','AR113Q','WT'),('AR26','AR113Q','WT'),('AR52','AR113Q','WT'),('AR52','ASO','AR113Q'),('AR52','ASO','WT'),('BAC15','SBMA','muscle_rescue'),('BAC26','SBMA','muscle_rescue'),('ARKO','ARKO','WT'),('DN14','DENV','CTL'),('DN21TA','DEN','sham'),('DN21EDL','DEN','sham'),('unload','168h','0h')]:cmp(study,h,l)
for n in [0,1,3,7,14,30,90]:cmp('DNtime',f'DN-{n}',f'CTL-{n}',True)
human=u[u.study=='human'].copy()
for status,prefix in [('SBMA','SB'),('control','H')]:
 cmp('human_'+status,'drug','vehicle',True,human[human.unit.str.startswith(prefix)])
for cond in ['vehicle','drug']:
 h=human[human.arm==cond].copy();h.arm=np.where(h.unit.str.startswith('SB'),'SBMA','control')
 cmp('human_'+cond,'SBMA','control',False,h)
diff=human.set_index(['unit','arm'])[cols].unstack()
fold=2**(diff.xs('drug',level='arm',axis=1)-diff.xs('vehicle',level='arm',axis=1))
save(fold.reset_index(),'human_drug_by_line')
A=pd.DataFrame(contrast,columns='study arm base metric n_arm n_base paired fold drop1_min drop1_max higher comparisons arm_min arm_max base_min base_max arm_gmean base_gmean'.split())
save(A,'rna_contrasts')
print(A.query('metric=="Eda2r_over_Eda"')[['study','arm','base','fold','drop1_min','drop1_max','higher','comparisons','arm_gmean','base_gmean']].round(3).to_string(index=False))
t=A[A.metric.isin(['Eda2r_median','Tnfrsf12a_median','Eda_median','Tnfsf12_median','Eda2r_over_Tnfrsf12a'])].pivot(index=['study','arm','base'],columns='metric',values='fold').reset_index()
save(t,'fn14_compare')
print(t.round(2).to_string(index=False)); print(fold.iloc[:,:3].round(3))
p=pd.read_csv(I/'panel_ranks.csv')
original=set(pd.read_csv(I/'nucleus_proportions.csv')['BaselineProp.clusters'])
sel=p[(p.reference.isin(original))&(p.arm=='ASO')&(p.base=='AR113Q')]
q=sel.groupby(['min_count','target']).agg(N=('reference','size'),least=('fold_relative_median_reference','min'),most=('fold_relative_median_reference','max'),percentile_low=('percentile_target','min'),percentile_high=('percentile_target','max')).reset_index()
save(q,'marker_sensitivity');print(q.to_string(index=False))
