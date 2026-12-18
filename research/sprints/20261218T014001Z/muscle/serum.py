"""M07. Analytical partial-correlation and sensitivity bounds from reported group summaries."""
from pathlib import Path
import re,sys,math,itertools
import numpy as np,pandas as pd
from scipy.stats import t
from docx import Document
from acquire import get
from train import ot
from score import holm
EPS=.0005
def two_sided(r,n,k):
 if abs(r)>=1:return 0.
 return 2*t.sf(abs(r)*math.sqrt((n-k-2)/(1-r*r)),n-k-2)
def inputs(folder,dest):
 ds=pd.read_csv(Path(__file__).resolve().parent/'serum_pairs.csv')
 cx=ds[(ds.source=='TabS1')]
 table=Document(get('hijikata',folder)).tables[0]
 for row in cx.itertuples():
  cell=table.rows[int(row.panel_or_row)].cells[1].text.replace('−','-')
  vals=re.findall(r'-?\d+\.\d+',cell)
  assert list(map(float,vals))==[row.r,row.p]
 assert len(ds)==21 and len(cx)==5 and (ds.n==np.where(ds.outcome=='Walk',64,65)).all()
 qc=[]
 for d in ds.itertuples():
  lo=two_sided(abs(d.r)+EPS,d.n,0);hi=two_sided(abs(d.r)-EPS,d.n,0)
  overlap=lo<=d.p+EPS and hi>=d.p-EPS if d.p_type=='=' else lo<d.p
  possible=[]
  for n in range(4,66):
   low=two_sided(abs(d.r)+EPS,n,0);high=two_sided(abs(d.r)-EPS,n,0)
   ok=low<=d.p+EPS and high>=d.p-EPS if d.p_type=='=' else low<d.p
   if ok:possible.append(n)
  assert d.n in possible
  qc.append(dict(measure=d.measure,outcome=d.outcome,n=d.n,smallest_n=min(possible),largest_n=max(possible),
                 compatible_count=len(possible),p_calculated=two_sided(d.r,d.n,0),p_r_low=lo,p_r_high=hi,
                 printed=d.p_type+f'{d.p:.3f}',compatible=overlap))
 assert all(z['compatible'] for z in qc)
 ot(dest/'serum_check.csv',pd.DataFrame(qc))
 return ds
def unpack(ds):
 t=float(ds[ds.outcome=='ALST'].r.iloc[0])
 tab=ds[ds.outcome!='ALST'].pivot(index='outcome',columns='measure',values='r')
 return t,tab
def partial(r,a,z):return (r-a*z)/math.sqrt((1-a*a)*(1-z*z))
def projection(r,a,t):return a*a+(r-a*t)**2/(1-t*t) if t is not None else r*r
def residual_corr(p,l):
 return math.sqrt(max(0,p-l)/(1-l)) if l<1 else 0.
def threshold(p,a,b):
 # Minimum |corr(ALST,CysC)| at which L can reach P.
 if p<=a*a+b*b:return 0.
 return (math.sqrt((p-a*a)*(p-b*b))-abs(a*b))/p
def panel_analysis(ds):
 t,tab=unpack(ds)
 rows=[];joint=[]
 for label in ['Creatinine','Cr_CysC']:
  for k,row in tab.iterrows():
   n=64 if k=='Walk' else 65
   r,a,b=row[label],row.ALST,row.CysC
   known=k!='Walk' and label=='Creatinine'
   s=t if known else None
   point=partial(r,a,s) if known else None
   # All three reported Cr-ALST, Y-Cr and Y-ALST values have known signs.
   # Over this box the numerators preserve sign and the derivatives below do not change sign.
   def endpoints(v):return [v-EPS,v+EPS]
   if known:
    corners=list(itertools.product(endpoints(r),endpoints(a),endpoints(s)))
    for terms in [[c[0]*c[1]-c[2] for c in corners],[c[0]*c[2]-c[1] for c in corners]]:
     assert min(terms)>0 or max(terms)<0
    possible=[partial(*x) for x in corners]
    lo,hi=min(possible),max(possible)
    assert min(possible)*max(possible)>0
   else:lo,hi=None,None
   # Lower P and upper L bounds from conservative interval arithmetic.
   # For the fixed Cr-ALST case all r,a point the same way and |r| > |a*t|.
   assert r*a>0 and abs(r)-EPS>(abs(a)+EPS)*(abs(t)+EPS)
   safeP=(abs(r)-EPS)**2
   if known:
    fixedlo=(abs(a)-EPS)**2+((abs(r)-EPS)-(abs(a)+EPS)*(abs(t)+EPS))**2/(1-(abs(t)-EPS)**2)
    safeP=max(safeP,fixedlo)
   P=projection(r,a,s)
   res=abs(point) if known else residual_corr(P,a*a)
   robust=min(abs(lo),abs(hi)) if known else residual_corr(safeP,(abs(a)+EPS)**2)
   part=dict(outcome=k,measure=label,n=n,t_known=known,observed_r=r,outcome_ALST_r=a,
         alst_adjusted=point,rounded_low=lo,rounded_high=hi,min_abs_adjusted=res,
         min_abs_with_rounding=robust,p_upper=two_sided(robust,n,1))
   rows.append(part)
   for bound in [0,.25,.5,.65,.75]:
    ah=abs(a)+EPS;bh=abs(b)+EPS
    l=(a*a+b*b+2*abs(a*b)*bound)/(1-bound**2)
    safeL=(ah*ah+bh*bh+2*ah*bh*bound)/(1-bound**2)
    lower=residual_corr(safeP,safeL)
    joint.append(dict(outcome=k,measure=label,n=n,t_known=known,max_abs_ALST_CysC=bound,
          P=P,L_upper=l,min_abs_partial=residual_corr(P,l),min_abs_with_rounding=lower,
          necessary_abs_q_for_zero=threshold(P,a,b),necessary_abs_q_with_rounding=threshold(safeP,ah,bh),
          p_upper=two_sided(lower,n,2)))
 q=pd.DataFrame(rows);q['holm_p_upper']=holm(q.p_upper.to_numpy())
 v=pd.DataFrame(joint)
 for key,g in v.groupby('max_abs_ALST_CysC'):
  v.loc[g.index,'holm_p_upper']=holm(g.p_upper.to_numpy())
 return q,v
def main(folder,dest):
 ds=inputs(folder,dest)
 scores,joint=panel_analysis(ds)
 ot(dest/'serum_partial.csv',scores);ot(dest/'serum_joint.csv',joint)
if __name__=='__main__':main(Path(sys.argv[1]),Path(sys.argv[2]))
