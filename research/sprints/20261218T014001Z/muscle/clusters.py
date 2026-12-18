"""M03 aggregate audit. Reuse published cluster frequencies and bounded detection counts only."""
import math,sys
from pathlib import Path
import numpy as np,pandas as pd
from acquire import get
from train import ot
myo=set('TypeIIb TypeIIb-2 TypeIIx Myonuclei-NOS Ckm-hi Enah-hi NMJ MTJ 113Q-myo'.split())
genes='Slc6a8 B2m Gapdh Acta1 Ttn Des Ckm Cpsf2 Gamt Gatm Ckmt2 Ar Eda2r Chrng Chrne'.split()
def bounds(n,q):
 # Table 3 reports three decimal places. Include ties at either boundary.
 return max(0,math.ceil(n*(q-.0005)-1e-9)),min(n,math.floor(n*(q+.0005)+1e-9))
def load(folder):
 tab1=pd.read_excel(get('nuc1',folder));total=int(tab1['Number of nuclei'].sum())
 tab2=pd.read_excel(get('nuc2',folder)).set_index('BaselineProp.clusters')
 k=(tab2['BaselineProp.Freq']*total).round().astype(int)
 assert (tab2['BaselineProp.Freq']*total-k).abs().max()<1e-4 and k.sum()==total and total==27216
 markers=pd.read_excel(get('nuc3',folder),sheet_name=None)
 assert set(markers)-{'Top25ClusterMarkers'}==set(tab2.index)
 out=[]
 for label,count in k.items():
  a=markers[label]
  assert a.cluster.nunique()==1 and a.gene.is_unique and a.gene.notna().all()
  assert a.cluster.iloc[0] in {label,label.removesuffix('-NOS')}
  frame=a.assign(label=label,n_inside=count,n_outside=total-count,
                 myonuclear=label in myo)
  out.append(frame)
 return total,k,pd.concat(out,ignore_index=True)
def ranges(tab,total):
 # Pooled total T equals count inside plus count outside for all listed clusters.
 intervals={}
 out=[]
 for i,r in tab.iterrows():
  s=int(r.n_inside)
  a,b=bounds(s,r['pct.1']);c,d=bounds(total-s,r['pct.2'])
  assert b>=a and d>=c
  intervals[r.label]=(a,b,c,d)
  out.append(dict(gene=r.gene,cluster=r.label,myonuclear=r.myonuclear,n_inside=s,
       log2fc=r.avg_log2FC,pct_inside=r['pct.1'],pct_outside=r['pct.2'],lo_inside=a,hi_inside=b,
       lo_outside=c,hi_outside=d))
 count=len(tab)
 if count==0:return out,{}
 low=max(a+c for a,b,c,d in intervals.values())
 high=min(b+d for a,b,c,d in intervals.values())
 free=total-tab.n_inside.sum()
 feasible=[]
 for tt in range(low,high+1):
  mn=sum(max(a,tt-d) for a,b,c,d in intervals.values())
  mx=sum(min(b,tt-c) for a,b,c,d in intervals.values())
  if mn<=tt<=mx+free:
   feasible.append([tt,max(0,tt-mx),min(free,tt-mn)])
 if not feasible:return out,dict(consistent=False)
 t,ln,hn=np.asarray(feasible).T
 return out,dict(consistent=True,total_pos_min=t.min(),total_pos_max=t.max(),
    outside_listed_min=ln.min(),outside_listed_max=hn.max(),unlisted_nuclei=free,
    outside_fraction_min=(ln/t).min(),outside_fraction_max=(hn/t).max())
def main(folder,dest,old):
 total,k,m=load(folder)
 rows=[];summary=[];panel=[]
 for name in genes:
  new=m[m.gene.eq(name)]
  inside,entry=ranges(new,total)
  rows.extend(inside)
  summary.append(dict(gene=name,n_clusters=len(new),myonuclear=int(new.myonuclear.sum()),
       other=int((~new.myonuclear).sum()),**entry))
 for axis in ['A','N']:
  for sign in [1,-1]:
   for num in [10,25,50]:
    use=old[(old.axis==axis)&(old.sign==sign)&(old['rank']<=num)]
    for label in k.index:
     sub=m[m.label.eq(label)]
     common=set(sub.gene)&set(use.symbol)
     panel.append(dict(axis=axis,sign=sign,panel_genes=len(use),cluster=label,myonuclear=label in myo,
           markers=len(sub),shared=len(common),positive_shared=sub[sub.gene.isin(common)].avg_log2FC.gt(0).sum()))
 ot(dest/'cluster_summary.csv',pd.DataFrame(summary));ot(dest/'cluster_counts.csv',pd.DataFrame(rows))
 ot(dest/'cluster_panels.csv',pd.DataFrame(panel))
if __name__=='__main__':
 s=Path(sys.argv[2]);main(Path(sys.argv[1]),s,pd.read_csv(s/'features.csv'))
