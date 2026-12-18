"""M09a. Per-library coverage among the first 100k archived R1 records."""
from pathlib import Path
import itertools,sys
import numpy as np,pandas as pd
from train import ot
from interventions import MUSCLE
def randtest(values,arm):
 values=np.asarray(values);arm=np.asarray(arm)
 def delta(mask):return values[mask].mean()-values[~mask].mean()
 diff=delta(arm)
 tests=[]
 for idx in itertools.combinations(range(len(values)),int(arm.sum())):
  tests.append(delta(np.isin(np.arange(len(values)),idx)))
 return len(tests),np.mean(np.abs(tests)>=abs(diff)-1e-12)

def extract(folder):
 qc=pd.read_csv(folder/'readqc.tsv',sep='\t').set_index('run')
 lens=pd.read_csv(folder/'txlength.tsv',sep='\t').set_index('gene')
 x=pd.read_csv(folder/'positions.tsv',sep='\t')
 assert qc.index.is_unique and len(qc)==24 and lens.index.is_unique
 assert set(x.run)==set(qc.index) and x.groupby('run').group.nunique().eq(1).all()
 assert (x.groupby('run').group.first().reindex(qc.index)==qc.group).all()
 x['all']=x['first']+x.second+x.first_reverse+x.second_reverse
 assert (x.groupby('run')['all'].sum().reindex(qc.index)==qc.mapped).all()
 qc['mean_length']=qc.bases/100000
 qc['gc_fraction']=qc.GC/qc.bases
 qc['read_Q30']=qc.Q30/qc.bases
 qc['usable_fraction']=qc.valid/100000
 qc['distinct_fraction']=qc.distinct/qc.valid
 qc['retained_fraction']=qc.mapped/100000
 qc['opposite_fraction']=qc.reverse/qc.mapped
 qc['ambiguous_fraction']=qc.ambiguous/qc.valid
 qc['short_fraction']=qc.short/qc.valid
 qc['unmapped_fraction']=qc.unmapped/qc.valid
 ends={}
 counts=x.groupby(['run','position'])['all'].sum().unstack()
 qc['all_last_share']=counts[2]/(counts[0]+counts[2])
 for p in [0,2]:
  a=x[x.position==p].set_index(['gene','run'])[['first','second','first_reverse','second_reverse']]
  ends[p]=a.unstack('run',fill_value=0)
 return qc,lens,ends

def compare(qc,lens,ends,groups,mode,threshold,shared=False):
 base,exp=groups
 ref=qc.group.eq(base);alt=qc.group.eq(exp);cols=qc.index[ref|alt]
 if shared:
  use=qc.index[~qc.group.eq('WT')]
 else:use=cols
 totals=[]
 for p in [0,2]:
  z=ends[p]
  include={'first_half':['first','first_reverse'],'second_half':['second','second_reverse'],
   'opposite_only':['first_reverse','second_reverse']}.get(mode,['first','second','first_reverse','second_reverse'])
  totals.append(sum(z[key].loc[:,use] for key in include))
 a,b=totals
 assert a.index.equals(b.index)
 meta=lens.loc[a.index]
 cnt=a+b
 ok=(cnt.min(axis=1)>=threshold)&(a.sum(axis=1)>0)&(b.sum(axis=1)>0)
 if mode=='one_isoform':ok&=meta.transcripts.eq(1)
 if mode=='long':ok&=meta['median']>=3000
 if mode=='very_long':ok&=meta['median']>=6000
 if mode=='shorter':ok&=meta['median']<3000
 if mode=='without_11':ok&=~a.index.isin(MUSCLE)
 if ok.sum()==0:return dict(genes=0),None
 ratio=b.loc[ok,cols]/cnt.loc[ok,cols]
 score=ratio.mean()
 label=alt.loc[cols]
 u=score[~label];v=score[label]
 n,p=randtest(score,label)
 changes=ratio.loc[:,label].mean(axis=1)-ratio.loc[:,~label].mean(axis=1)
 return dict(genes=len(ratio),n_reference=len(u),n_contrast=len(v),mean_reference=u.mean(),min_reference=u.min(),
   max_reference=u.max(),mean_contrast=v.mean(),min_contrast=v.min(),max_contrast=v.max(),
   difference=v.mean()-u.mean(),median_gene_change=changes.median(),
   fraction_genes_positive=(changes>0).mean(),allocations=n,permutation_p=p),score

def run(folder,k):
 qc,lens,ends=extract(folder)
 measures=['mean_length','gc_fraction','read_Q30','usable_fraction','distinct_fraction','retained_fraction',
   'opposite_fraction','ambiguous_fraction','short_fraction','unmapped_fraction','all_last_share']
 contrasts=[('disease','treated'),('ar45_WT','ar45_disease'),('bmp_WT','bmp_disease'),('bmp_disease','bmp_treated')]
 rows=[]
 for left,right in contrasts:
  for mode,count in [('primary',10),('lenient',3),('strict',25),('long',10),('very_long',10),('shorter',10),
       ('one_isoform',10),('without_11',10),('first_half',5),('second_half',5),('opposite_only',10),('shared',5)]:
   result,score=compare(qc,lens,ends,(left,right),mode,count,mode=='shared')
   rows.append(dict(anchor=k,reference=left,contrast=right,mode=mode,min_reads=count,**result))
   if mode=='primary' and left=='disease':
    assert score is not None
    qc['equal_gene_last_share']=score;measures.append('equal_gene_last_share')
   if mode=='shared' and score is not None:
    if 'shared_last_share' not in qc:qc['shared_last_share']=np.nan;measures.append('shared_last_share')
    qc.loc[score.index,'shared_last_share']=score
 # Aggregate values across libraries. Distinct anchors also depend on expression composition.
 summaries=[]
 for label,g in qc.groupby('group'):
  for m in measures:
   if g[m].notna().all():
    v=g[m]
    summaries.append(dict(anchor=k,group=label,metric=m,n_libraries=len(v),mean=v.mean(),low=v.min(),high=v.max()))
 return pd.DataFrame(rows),pd.DataFrame(summaries)
def main(folder,dest):
 coverage=[];quality=[]
 for k in [31,25]:
  a,b=run(folder/f'pos{k}',k);coverage.append(a);quality.append(b)
 ot(dest/'position_coverage.csv',pd.concat(coverage))
 ot(dest/'position_quality.csv',pd.concat(quality))
if __name__=='__main__':main(Path(sys.argv[1]),Path(sys.argv[2]))
