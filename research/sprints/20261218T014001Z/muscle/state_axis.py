"""M09c. Construct an injury-vs-denervation contrast restricted to two training studies."""
from pathlib import Path
from itertools import combinations
import sys
import numpy as np,pandas as pd
from train import ot,mapping,unique
from profile_similarity import PRIOR
from position_windows import TARGETS
from state_inputs import training

ROOT=Path(__file__).parent
TRAIN=['day14','day30','day90','injury_ad','injury_if']
OMIT='Myh3 Myh8 Runx1 Hdac4 Myod1 Pax7'.split()
def excluded(path):
 blocked=set(PRIOR)|set(TARGETS)|set(OMIT)
 for key in ['features','transfer_features','position_panel']:
  blocked.update(pd.read_csv(path/(key+'.csv')).symbol)
 return blocked
def fit(inputs,m,path):
 used={s.key:s for s in inputs if s.key in TRAIN}
 assert set(used)==set(TRAIN)
 ok=m.type.eq('protein_coding')&unique(m.symbol)&m.chrom.str.fullmatch(r'chr(?:[1-9]|1[0-9])')
 ok&=~m.symbol.isin(excluded(path))&~m.symbol.str.match('^(?:Rpl|Rps|Hist|H[1234]c)')
 z=m.loc[ok,['symbol']].reset_index().set_index('symbol')
 for k in TRAIN:z=z.loc[z.index.intersection(used[k].x.index)]
 initial=len(z)
 for panel,keys in [('N',TRAIN[:3]),('R',TRAIN[3:])]:
  ctrl=[used[k].select('CTL' if panel=='N' else 'saline').loc[z.index] for k in keys]
  z[panel+'_baseline']=np.hstack(ctrl).mean(axis=1)
 z=z.loc[(z.N_baseline>=1)&(z.R_baseline>=1)].copy()
 base=len(z)
 for k in TRAIN:
  st=used[k]
  a,b=('DN','CTL') if k.startswith('day') else ('injured','saline')
  x,y=[np.log2(st.select(label).loc[z.index].values+.5) for label in (a,b)]
  assert x.shape==y.shape==(base,4)
  d=x-y
  z[k]=d.mean(axis=1)
  z[k+'_loo']=((d.sum(axis=1,keepdims=True)-d)/3).min(axis=1)
 outs=[];report=[]
 for panel,keys,other in [('N',TRAIN[:3],TRAIN[3:]),('R',TRAIN[3:],TRAIN[:3]),('H',[],TRAIN)]:
  sub=z.copy()
  n=100 if panel=='H' else 50
  sub['panel']=panel
  sub['metric']=-z[other].abs().max(axis=1)
  if panel!='H':
   sub['metric']+=z[[k+'_loo' for k in keys]].min(axis=1)
   sub=sub.loc[(z[keys].min(axis=1)>1)&(z[other].abs().max(axis=1)<1.5)].copy()
   assert len(sub)>=15,(panel,len(sub))
  sub=sub.rename_axis('symbol').reset_index().sort_values(['metric','symbol'],ascending=[False,True])
  report.append(dict(panel=panel,before_baseline=initial,after_baseline=base,eligible=len(sub),primary=min(len(sub),25 if panel!='H' else 100)))
  sub['rank']=np.arange(1,len(sub)+1)
  outs.append(sub.iloc[:n])
 out=pd.concat(outs)
 assert out.symbol.is_unique and not set(out.symbol)&excluded(path)
 return out,pd.DataFrame(report)
def write(inputs,folder,dest):
 features,record=fit(inputs,mapping(folder),ROOT/'results')
 ot(dest/'state_features.csv',features)
 ot(dest/'state_selection.csv',record)
 return features
if __name__=='__main__':
 folder,dest=map(Path,sys.argv[1:3]);dest.mkdir(exist_ok=True)
 write(training(folder),folder,dest)
def pairs(st):
 name=st.key
 if name.startswith('day'):return [('DN','CTL')]
 if name in ['injury_ad','injury_if']:return [('injured','saline')]
 if name=='injury_stage':return [(k,'U') for k in ['PX','DX','MX']]
 if name=='surgery14':return [('denervation','control')]
 if name=='mdx_mTR':return [('mdx_mTR','WT')]
 if name=='cachexia':return [('KIC','control'),('fasted','control'),('KIC','fasted')]
 if name=='gc':return [(sex+'_CORT',sex+'_VEH') for sex in ['Male','Female']]
 if name in ['ar5','ar26','ar52']:return [('AR113Q','WT')]+([('ASO','AR113Q')] if name=='ar52' else [])
 if name.startswith('dn21'):return [('DEN','sham')]
 if name.startswith('bac'):return [('rescue','SBMA')]
 if name.startswith('march'):return [('AR100Q','WT')]
 if name in ['sca1','r62']:return [('case','WT')]
 if name in ['ar45','bmp']:return [('disease','WT'),('treated','disease')]
 if name=='amir':return [('treated','disease')]
 raise KeyError(name)
def label_test(values,n):
 y=np.asarray(values)
 pool=[]
 for ix in combinations(range(len(y)),n):
  a=sum(y[list(ix)])
  pool.append(a/n-(y.sum()-a)/(len(y)-n))
 return len(pool),sum(abs(p)>=abs(pool[0])-1e-10 for p in pool)
def levels(st,feat,n,offset):
 m={};counts={};genes={}
 for k in ['N','R','H']:
  selected=feat.loc[feat.panel.eq(k)&(feat['rank']<=(100 if k=='H' else n)),'symbol']
  present=st.x.index.intersection(selected)
  if len(present)<.80*len(selected):
   raise ValueError((st.key,k,n,len(present)))
  genes[k]=present
  m[k]=np.log2(st.x.loc[present]+offset).mean(axis=0)
  counts['genes_'+k]=len(present)
 return pd.DataFrame({'N_H':m['N']-m['H'],'R_H':m['R']-m['H'],'B':m['N']-m['R']}),counts,genes
def effects(st,feat,n=25,offset=.5):
 m,cts,g=levels(st,feat,n,offset)
 out=[];cg=[]
 for p,q in pairs(st):
  a=m[st.group.eq(p)]; b=m[st.group.eq(q)]
  x=a.B.values;y=b.B.values
  score=x.mean()-y.mean()
  if st.key.startswith('day') or st.key in ['injury_ad','injury_if']:
   assert len(x)==len(y)
   loo=(sum(x-y)-(x-y))/(len(x)-1)
   unit='paired'
  else:
   loo=np.r_[(x.sum()-x)/(len(x)-1)-y.mean(),x.mean()-(y.sum()-y)/(len(y)-1)]
   unit='separate'
  row=dict(study=st.study,cohort=st.key,kind=st.kind,exposed=p,reference=q,
   n_exposed=len(a),n_reference=len(b),k=n,offset=offset,**cts,
   delta_N_H=a.N_H.mean()-b.N_H.mean(),delta_R_H=a.R_H.mean()-b.R_H.mean(),delta=score,
   mean_exposed=x.mean(),mean_reference=y.mean(),min_exposed=x.min(),max_exposed=x.max(),
   min_reference=y.min(),max_reference=y.max(),deletion=unit,min_loo=loo.min(),max_loo=loo.max())
  assert abs(row['delta_N_H']-row['delta_R_H']-score)<1e-9
  if n==25 and offset==.5:
   # Gene results are dependent measurements, never replicates.
   for panel in ['N','R']:
    z=np.log2(st.x.loc[g[panel]]+offset)
    h=np.log2(st.x.loc[g['H']]+offset).mean(axis=0)
    d=z[a.index].mean(axis=1)-z[b.index].mean(axis=1)
    ratio=d-h[a.index].mean()+h[b.index].mean()
    assert abs(ratio.mean()-row['delta_'+panel+'_H'])<1e-9
    repl=(len(d)*ratio.mean()-ratio)/(len(d)-1)
    shifts=(repl-ratio.mean())*(1 if panel=='N' else -1)+score
    row['loo_gene_min_'+panel]=shifts.min()
    row['loo_gene_max_'+panel]=shifts.max()
    row['positive_'+panel+'_H']=(ratio>0).sum()
    for s in d.index:
     cg.append(dict(study=st.study,cohort=st.key,exposed=p,reference=q,panel=panel,symbol=s,
         change=d[s],change_vs_H=ratio[s]))
   if st.key=='amir':
    row['assignments'],row['as_extreme']=label_test(np.r_[x,y],len(x))
  out.append(row)
 return out,cg
def score(cohorts,features,dest):
 primary=[];sens=[];gene=[]
 for st in cohorts:
  for n,offset in [(25,.5),(10,.5),(50,.5),(25,.1),(25,1)]:
   rows,per_gene=effects(st,features,n,offset)
   if n==25 and offset==.5:
    primary.extend(rows);gene.extend(per_gene)
   else:sens.extend(rows)
 ot(dest/'state_effects.csv',pd.DataFrame(primary))
 ot(dest/'state_sensitivity.csv',pd.DataFrame(sens))
 ot(dest/'state_genes.csv',pd.DataFrame(gene))
