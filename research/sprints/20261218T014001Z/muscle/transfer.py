"""M06. Apply explicitly frozen 11-week signatures to held-out comparisons."""
from pathlib import Path
import sys,hashlib
import numpy as np,pandas as pd
from scipy.stats import spearmanr
from train import ot
from score import exact,shift,holm
from matrices import load
import assignment,interventions,march,transfer_train
CORE={
 'amir':[('treated','disease')],
 'march1':[('AR100Q','WT')],'march2':[('AR100Q','WT')],
 'ar45':[('treated','disease')],'bmp':[('treated','disease')],
 'ar52':[('AR113Q','WT'),('ASO','AR113Q')],
 'ar26':[('AR113Q','WT')],'ar5':[('AR113Q','WT')],
 'dn21ta':[('DEN','sham')],'dn21edl':[('DEN','sham')],
 'hu':[('168h','0h')],'gc':[('Male_CORT','Male_VEH'),('Female_CORT','Female_VEH')],
 'sca1':[('case','WT')],'r62':[('case','WT')],
 'bac15':[('SBMA','rescue')],'bac26':[('SBMA','rescue')]
}
def compute(st,metric,model,genes,ref,omit,num,den,unit):
 z=st.log(metric)
 idx1=st.group==num;idx0=st.group==den
 def collapse(frame,mask):
  return frame.loc[:,mask].T.groupby(st.unit.loc[mask]).mean().T
 a,b=collapse(z,idx1),collapse(z,idx0)
 assert not set(a.columns)&set(b.columns)
 delta=a.mean(axis=1)-b.mean(axis=1)
 clean=delta.index.intersection(ref.index)
 full=delta[clean];reference=ref[clean]
 rs=spearmanr(full,reference).statistic
 controls=dict(study=st.name,numerator=num,denominator=den,metric=metric,units=unit,model=model,
   n1=len(a.columns),n0=len(b.columns),rho_genes=len(clean),rho=rs,
   genome_sign_fraction=(np.sign(full)==np.sign(reference)).mean())
 for n,drop in [(50,False),(20,False),(100,False),(50,True)]:
  selected=genes[genes['rank']<=n]
  if drop:selected=selected[~selected.symbol.isin(omit)]
  up=selected.loc[selected.sign==1,'symbol'];dn=selected.loc[selected.sign==-1,'symbol']
  u=z.index.intersection(up);d=z.index.intersection(dn)
  row=dict(**controls,per_sign=n,no_rescued=drop,eligible_up=len(up),eligible_down=len(dn),
       n_up=len(u),n_down=len(d))
  if len(u)<.8*len(up) or len(d)<.8*len(dn):
   yield dict(**row,status='incomplete');continue
  def score(mat):return (mat.loc[u].mean()-mat.loc[d].mean()).values
  x,y=score(a),score(b)
  vec=np.r_[delta[u].values,-delta[d].values]
  uomit=(delta[u].sum()-delta[u])/(len(u)-1)-delta[d].mean()
  domit=delta[u].mean()-(delta[d].sum()-delta[d])/(len(d)-1)
  extra=dict(exact_abs=exact(x,y)) if n==50 and not drop and metric=='cpm' else {}
  yield dict(**row,status='ok',**shift(x,y),**extra,up_delta=delta[u].mean(),down_delta=delta[d].mean(),
       gene_min=min(uomit.min(),domit.min()),gene_max=max(uomit.max(),domit.max()),
       named_direction_agree=(vec>0).sum(),named_direction_fraction=(vec>0).mean(),
       all_units_higher=x.min()>y.max(),all_units_lower=x.max()<y.min())
def test(st,genes,ref,omit,unit='count'):
 model={'ar45':'bmp','bmp':'ar45'}.get(st.name,'both')
 tags=genes[genes.model==model]
 r=ref[ref.model==model].set_index('symbol').reference
 for num,den in CORE[st.name]:
  for metric in (['cpm','median'] if unit=='count' else ['cpm']):
   yield from compute(st,metric,model,tags,r,omit,num,den,unit)
def main(folder,dest,old):
 g,r=transfer_train.main(folder,dest,old)
 assert hashlib.sha256((dest/'transfer_features.csv').read_bytes()).hexdigest()=='f7e89ea3d2219bc3f90db42833fd57a68690678635aab67d1d7da25c8af26b71'
 studies,check=march.main(folder,dest)
 assert check[check.unit.eq('count')].spearman.min()>.9 and check[check.unit.eq('count')].sign_agreement.min()>=.95
 omit=set(assignment.tables(folder)[3].Symbol)
 records=[]
 for key,st in studies.items():records+=list(test(st,g,r,omit,key[1]))
 for st in interventions.load(folder):records+=list(test(st,g,r,omit))
 for st in load(folder,only=list(CORE)):records+=list(test(st,g,r,omit))
 t=pd.DataFrame(records)
 primary=t.study.isin(['amir','march1','march2'])&t.units.eq('count')&t.metric.eq('cpm')&t.per_sign.eq(50)&~t.no_rescued
 assert primary.sum()==3 and t.loc[primary,'exact_abs'].notna().all()
 t.loc[primary,'holm3']=holm(t.loc[primary,'exact_abs'])
 ot(dest/'transfer_effects.csv',t)
if __name__=='__main__':
 dest=Path(sys.argv[2]);main(Path(sys.argv[1]),dest,pd.read_csv(dest/'features.csv'))
