"""M08. Independent challenge with centered log ratios, whole-study exclusion and matched pairs."""
import sys
from pathlib import Path
import numpy as np,pandas as pd
from scipy.stats import rankdata
from train import cpm,ot
from profile_inputs import source,CYCLE
from interventions import PANELS
from assignment import EXCLUDE

KEY='neural_line'
ALT='limb_muscle'
OTHER=['myogenic','pluripotent','other_tumor','fibroblast']
PRIOR=set(EXCLUDE+CYCLE+['Actb','Chga','Chgb','Hprt','Eef1a1'])
for g in PANELS.values():PRIOR.update(g)
def make(data):
 info,item,q,chrom=data
 valid=info[info.main]
 gene=chrom.index
 for name in valid.index:gene=gene.intersection(item[name].index)
 gene=gene.intersection(q.index)
 assert set(CYCLE).issubset(gene)
 r=pd.concat([item[k].loc[gene] for k in valid.index],axis=1)
 r.columns=valid.index
 return info,item,cpm(r),cpm(q.loc[gene]),chrom.loc[gene]
def mask(ref):
 # Learn the mask and expression threshold using reference study groups only.
 cycle=np.log2(ref.loc[CYCLE]+.5).mean().values
 keep=(ref>=1).sum(axis=1)>=2
 keep&=~ref.index.isin(PRIOR)&~ref.index.str.match('^(?:Rpl|Rps|Hist|H[1234]c)')
 x=ref.loc[keep]
 a=rankdata(x.values,axis=1);a-=a.mean(axis=1,keepdims=True)
 b=rankdata(cycle);b-=b.mean()
 rho=a@b/(np.maximum(1e-16,np.linalg.norm(a,axis=1))*np.linalg.norm(b))
 # Stable tie breaking uses the input symbol order.
 order=np.argsort(-np.abs(rho),kind='stable')
 return {frac:x.index[order[int(len(order)*frac/100):]] for frac in [0,25,50]}
def loss(u,v):
 delta=u-v
 return np.minimum(4,np.abs(delta-np.median(delta,axis=0))).mean(axis=0)
def distance(ref,test,genes):
 a=np.log2(ref.loc[genes].values+.5)
 b=np.log2(test.loc[genes].values+.5)
 vals=np.stack([loss(a,b[:,[j]]) for j in range(b.shape[1])])
 return pd.DataFrame(vals,index=test.columns,columns=ref.columns)
def block(fold,info,d,genes,frac):
 out=[]
 for k,row in d.iterrows():
  ordered=row.sort_values(kind='stable')
  cand=info.loc[ordered.index]
  family=cand.family
  target=info.at[k,'family'] if fold else ('neural_line' if k.startswith('W') else 'limb_muscle')
  vals=dict(held_study=fold,cycle_drop_pct=frac,genes=len(genes),query=k,
            expected=target,nearest=ordered.index[0],matched_family=family.iloc[0],
            best_error=ordered.iloc[0],other_label=family[family!=family.iloc[0]].index[0],
            other_error=ordered[family!=family.iloc[0]].iloc[0])
  for label,idx in [('neural',family.eq(KEY)),('muscle',family.eq(ALT)),('other_dividing',family.isin(OTHER))]:
   vals[label+'_error']=ordered[idx].iloc[0]
  out.append(vals)
 return out
def matched(inputs,panel):
 info,item,r,q,chrom=inputs
 rows=[]
 for i,j in [('106999_N2a','106999_mESC'),('263778_imCC','263778_iMEF'),
              ('114285_motor_neurons','114285_mESC'),('313259_NSC34','313259_C2C12')]:
  genes=panel.intersection(item[i].index).intersection(item[j].index)
  # Both comparators use strictly the same gene universe.
  x=pd.concat([item[i].loc[genes],item[j].loc[genes]],axis=1);x.columns=[i,j]
  d=distance(cpm(x),cpm(q.loc[genes]),genes)
  for k in 'WDT':
   a,b=d.loc[d.index.str.startswith(k)].values.T
   rows.append(dict(first=i,second=j,query_group=k,n=len(a),genes=len(genes),
        mean_first=a.mean(),mean_second=b.mean(),closer_to_first=(a<b).sum(),
        min_second_minus_first=(b-a).min(),max_second_minus_first=(b-a).max()))
 return pd.DataFrame(rows)
def getfolds(inputs):
 info,item,r,q,chrom=inputs
 yield 0,r,q
 for fold in sorted(info.loc[r.columns].study.unique()):
  same=info.loc[r.columns].study.eq(fold)
  yield fold,r.loc[:,~same],r.loc[:,same]
def main(data,dest):
 inputs=make(data)
 info,item,r,q,chrom=inputs
 cycle=pd.concat([r,q],axis=1)
 idx=np.log2(cycle.loc[CYCLE]+.5).mean().to_frame('sentinel_mean_log2')
 idx['cycle_percentile_vs_main']=[(idx.iloc[:r.shape[1],0]<v).mean() for v in idx.iloc[:,0]]
 idx.index.name='label'
 ot(dest/'profile_group.csv',info.join(idx).reset_index())
 query=idx.loc[q.columns].copy()
 query['label_group']=query.index.str[0]
 ot(dest/'profile_cycle.csv',query.groupby('label_group').agg(n=('sentinel_mean_log2','size'),
  mean=('sentinel_mean_log2','mean'),min_pct=('cycle_percentile_vs_main','min'),
  max_pct=('cycle_percentile_vs_main','max')).reset_index())
 scores=[];rows=[]
 for fold,ref,test in getfolds(inputs):
  for frac,genes in mask(ref).items():
   d=distance(ref,test,genes)
   rows+=block(fold,info,d,genes,frac)
   if fold==0 and frac==25:
    for k in 'WDT':
     z=d.loc[d.index.str.startswith(k)]
     for key in z.mean().sort_values().index:
      scores.append(dict(query_group=k,label=key,family=info.at[key,'family'],
       n=len(z),mean=z[key].mean(),low=z[key].min(),high=z[key].max()))
    ot(dest/'profile_pairs.csv',matched(inputs,genes))
 summary=pd.DataFrame(rows)
 ot(dest/'profile_query.csv',summary[summary.held_study.eq(0)])
 ot(dest/'profile_cv.csv',summary[summary.held_study.ne(0)])
 ot(dest/'profile_distances.csv',pd.DataFrame(scores))
 return inputs
if __name__=='__main__':main(source(Path(sys.argv[1])),Path(sys.argv[2]))
