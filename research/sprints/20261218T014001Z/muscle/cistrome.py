"""M02 extension. Mechanistically motivated alternative gene sets from Ghaibour Table S2."""
from pathlib import Path
import sys
import numpy as np,pandas as pd
from acquire import get
from train import ot
from retrain import prepare
from matrices import load
from score import shift,exact,pairs
def reference(folder,dest):
 gene=pd.read_excel(get('cistrome',folder),sheet_name=1,header=None)[0]
 source=pd.read_excel(get('cistrome',folder),sheet_name=2).set_index('Gene name')
 summary=pd.read_excel(get('cistrome',folder),sheet_name=3).iloc[0]
 assert len(gene)==154 and gene.is_unique and len(source)==1092 and source.index.is_unique
 near=source['2kb'].gt(0)
 all_down=source.index
 stats=(source[summary.index]>0).sum()
 assert stats.equals(summary)
 out=[]
 for label,n in stats.items():
  stated={'2kb':88,'200kb':657}.get(label)
  out.append(dict(window=label,reported_results=stated,summary_count=summary[label],recount_genes=n,
            peak_entries=source[label].sum()))
 ot(dest/'cistrome_windows.csv',pd.DataFrame(out))
 return {'overlap154':pd.Index(gene),'near2kb':source.index[near]},all_down
def match(base,genes,full):
 # Exclude the whole down list and all targets even if absent from that list.
 chosen=base.index.intersection(genes)
 pool=base.index.difference(full).difference(chosen)
 distances=abs(base.loc[chosen].to_numpy()[:,None]-base.loc[pool].to_numpy()[None,:])
 order=np.argsort(distances,axis=1,kind='stable')[:,:5]
 return chosen,pool.to_numpy()[order],np.take_along_axis(distances,order,1)
def score(x,chosen,background):
 k=chosen.isin(x.index)&np.isin(background,x.index).all(axis=1)
 if not any(k):return None,k.sum()
 vals=x.loc[background[k].ravel()].to_numpy().reshape(k.sum(),background.shape[1],-1).mean(axis=1)
 targets=x.loc[chosen[k]].to_numpy()
 return pd.Series((vals-targets).mean(axis=0),index=x.columns),int(k.sum())
def main(folder,dest):
 source,down=reference(folder,dest)
 a,x,y,d=prepare(folder)
 base=np.log2(a.filter(regex='^WT_').mean(axis=1))
 assert np.isfinite(base).all()
 panels={};qc=[]
 delta=pd.Series(x.mean(axis=1)-y.mean(axis=1),index=a.index)
 for name,symbols in source.items():
  for tag,pool in [('omit_down',down),('omit_panel',[])]:
   use,comp,dist=match(base,symbols,pool)
   s,num=score(np.log2(a+.5),use,comp)
   ko=s.index.str.startswith('ARKO_')
   qc.append(dict(source=name,background=tag,published=len(symbols),also_down=symbols.isin(down).sum(),
     eligible=len(use),n_negative=(delta[use]<0).sum(),mean_delta=delta[use].mean(),median_delta=delta[use].median(),
     mean_distance=dist.mean(),max_distance=dist.max(),unique_control=len(np.unique(comp)),
     mean_score_ARKO_minus_WT=s[ko].mean()-s[~ko].mean()))
   panels[name,tag]=(use,comp)
 ot(dest/'cistrome_panels.csv',pd.DataFrame(qc))
 out=[]
 for st in load(folder,['ar52','ar26','ar5','indarko','orx','dht','dn21ta','dn21edl','gc','bac26','sca1','r62']):
  for metric in ['cpm','median'] if st.mode=='counts' else ['cpm']:
   z=st.log(metric)
   for (name,tag),(use,comp) in panels.items():
    values,num=score(z,use,comp)
    for numgroup,dengroup in pairs[st.name]:
     r=dict(study=st.name,numerator=numgroup,denominator=dengroup,source=name,background=tag,metric=metric,
            total=len(use),mapped=num)
     if num<.8*len(use):
      out.append(dict(**r,status='incomplete'));continue
     def group(group):
      sel=st.group.eq(group)
      return values[sel].groupby(st.unit[sel]).mean().to_numpy()
     hi,lo=group(numgroup),group(dengroup)
     out.append(dict(**r,status='ok',n_high=len(hi),n_low=len(lo),**shift(hi,lo),exact_abs=exact(hi,lo)))
 ot(dest/'cistrome_effects.csv',pd.DataFrame(out))
if __name__=='__main__':main(Path(sys.argv[1]),Path(sys.argv[2]))
