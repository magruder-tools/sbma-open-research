"""M05b. Recount the reported lists and separate significance from equivalence."""
import sys
from pathlib import Path
import numpy as np,pandas as pd
from scipy import stats
from train import mapping,ot
from matrices import ens
from interventions import MUSCLE,YGENES
import assignment

def recount(tabs,dest):
 out=[]
 for name,t,threshold in zip(['disease_WT','treated_WT','treated_disease','treatedWT_WT'],[tabs[0],tabs[1],tabs[2],tabs[4]],[2,2,2,1]):
  passed=t[(t.log2FoldChange.abs()>threshold)&(t.padj<.01)]
  out.append(dict(comparison=name,unique_genes=len(t),min_abs_log2=t.log2FoldChange.abs().min(),
    median_abs_log2=t.log2FoldChange.abs().median(),threshold_abs_log2=threshold,passed=len(passed),
    passed_up=(passed.log2FoldChange>0).sum(),passed_down=(passed.log2FoldChange<0).sum()))
 ot(dest/'rescue_thresholds.csv',pd.DataFrame(out))
 d,tw,td,r,wt=tabs
 ok=d.index.intersection(td.index)
 pair=d.loc[ok,'log2FoldChange']*td.loc[ok,'log2FoldChange']
 rescue=ok[pair<0]
 z=pd.Series(np.where(rescue.isin(tw.index),'Partially rescued','Totally rescued'),index=rescue)
 out=[dict(opposite_sign=len(rescue),common=len(ok),same_sign=(pair>0).sum(),n_reported=len(r),
       n_shared=len(rescue.intersection(r.index)),partial=z.eq('Partially rescued').sum(),
       total=z.eq('Totally rescued').sum(),agreement=z.reindex(r.index).eq(r.rescued_condition).sum())]
 ambiguous=z.index[z.ne(r.rescued_condition.reindex(z.index))]
 audit=pd.DataFrame({'gene_id':ambiguous,'symbol':d.loc[ambiguous,'Symbol'].values,
    'disease_WT':d.loc[ambiguous,'log2FoldChange'].values,
    'treated_WT':tw.loc[ambiguous,'log2FoldChange'].values,
    'treated_WT_q':tw.loc[ambiguous,'padj'].values,
    'treated_disease':td.loc[ambiguous,'log2FoldChange'].values,
    'assigned':r.loc[ambiguous,'rescued_condition'].values})
 out[0]['opposite_beyond_WT']=(audit.disease_WT*audit.treated_WT<0).sum()
 ot(dest/'rescue_discrepancy.csv',audit)
 ot(dest/'rescue_overlap.csv',pd.DataFrame(out))

def equivalence(y,tabs,dest):
 rows=[]
 for label,subset in tabs[3].groupby('rescued_condition'):
  q=y.reindex(subset.index)
  assert not q.isna().any().any()
  for pseudo in [.5,.1,2]:
   z=np.log2(q+pseudo).to_numpy()
   c,a,b=z[:,:4],z[:,4:7],z[:,7:]
   drug=b.mean(axis=1)-c.mean(axis=1)
   before=a.mean(axis=1)-c.mean(axis=1)
   se1=b.var(axis=1,ddof=1)/b.shape[1]
   se2=c.var(axis=1,ddof=1)/c.shape[1]
   valid=(np.ptp(b,axis=1)>0)|(np.ptp(c,axis=1)>0)
   half=np.full(len(b),np.nan)
   s1,s2=se1[valid],se2[valid]
   dof=(s1+s2)**2/(s1**2/(b.shape[1]-1)+s2**2/(c.shape[1]-1))
   half[valid]=stats.t.ppf(.95,dof)*np.sqrt(s1+s2)
   chk=stats.ttest_ind(b[valid],c[valid],equal_var=False,axis=1).confidence_interval(.90)
   assert np.allclose(chk.low,(drug-half)[valid],equal_nan=True)
   assert np.allclose(chk.high,(drug+half)[valid],equal_nan=True)
   rows.append(dict(category=label,offset=pseudo,genes=len(subset),defined_intervals=np.isfinite(half).sum(),
       median_abs_treated_WT=np.median(abs(drug)),median_abs_disease_WT=np.median(abs(before)),
       smaller_abs_gap=(abs(drug)<abs(before)).sum(),sign_reversal=(before*drug<0).sum(),
       point_inside_half=(abs(drug)<.5).sum(),point_inside_one=(abs(drug)<1).sum(),
       CI_inside_half=(abs(drug)+half<.5).sum(),CI_inside_one=(abs(drug)+half<1).sum(),
       CI_inside_two=(abs(drug)+half<2).sum(),low_median=(np.median(q.to_numpy(),axis=1)<5).sum()))
 ot(dest/'rescue_equivalence.csv',pd.DataFrame(rows))

def wt_secondary(y,wt,folder,dest):
 sym=ens(y,mapping(folder));idx=y.index.intersection(wt.index)
 base=wt.loc[idx,'baseMean'];assert (base>=0).all()
 z=pd.DataFrame({'other_WT_sheet':base,'WT':y.loc[idx].iloc[:,:4].mean(axis=1),
                 'disease':y.loc[idx].iloc[:,4:7].mean(axis=1),'treated':y.loc[idx].iloc[:,7:].mean(axis=1)})
 ok=sym.loc[idx].notna()&~sym.loc[idx].duplicated(keep=False)
 z=z.loc[ok]
 z.index=sym.loc[idx][ok]
 scores=z/z.sum()*1e6
 compared=scores.loc[(scores.max(axis=1)>1)]
 cols=' '.join(MUSCLE+YGENES).split()+['Xist','Chga','Chgb','Mki67','Top2a','Kdm1a','Prmt6']
 rows=[]
 for name,x in scores.items():
  use=x.reindex(MUSCLE).dropna()
  rows.append(dict(sample=name,n_genes=len(x),n_muscle=len(use),muscle_per_million=use.sum(),
       Y_markers_per_million=x.reindex(YGENES).sum(),n_Y=x.reindex(YGENES).count(),
       rho_other_WT=stats.spearmanr(compared.other_WT_sheet,compared[name]).statistic,
       n_rho=len(compared),**{c:x.get(c,np.nan) for c in cols}))
 ot(dest/'other_WT.csv',pd.DataFrame(rows))
def main(folder,dest):
 sheets=assignment.tables(folder);_,y=assignment.read(folder)
 recount(sheets,dest);equivalence(y,sheets,dest)
 wt_secondary(y,sheets[4],folder,dest)
if __name__=='__main__':main(Path(sys.argv[1]),Path(sys.argv[2]))
