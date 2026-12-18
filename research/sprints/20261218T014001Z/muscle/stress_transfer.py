"""M06 additional non-causal sensitivity and measurement checks."""
from pathlib import Path
import csv,itertools,math,gzip,statistics as st,sys,re
import numpy as np,pandas as pd
from scipy.stats import spearmanr
from acquire import get
from train import mapping,ot
import interventions,assignment,march,transfer_train
def group_delta(study,z):
 a,b=('treated','disease') if study.name=='amir' else ('AR100Q','WT')
 return z.loc[:,study.group==a].mean(axis=1)-z.loc[:,study.group==b].mean(axis=1)
def block_check(z,chosen,dest):
 x=z.log();up=chosen[chosen.sign==1].symbol;down=chosen[chosen.sign==-1].symbol
 score=x.loc[up].mean()-x.loc[down].mean()
 sets=score.index.to_series().str.extract(r'_sal_(\d+)_\d')[0]
 assert sets.notna().all() and sets.nunique()==3
 candidates=[];observed=[]
 for group in sets.unique():
  mask=sets==group
  y=score[mask].to_numpy()
  status=z.group[mask].eq('AR100Q').to_numpy()
  if status.all() or not status.any():continue
  observed.append(y[status].mean()-y[~status].mean())
  null=[]
  for subset in itertools.combinations(range(len(y)),sum(status)):
   which=np.isin(np.arange(len(y)),subset)
   null.append(y[which].mean()-y[~which].mean())
  candidates.append(null)
 estimates=np.array(list(itertools.product(*candidates))).mean(axis=1)
 pooled=np.mean(observed)
 ot(dest/'block_check.csv',pd.DataFrame([dict(mixed_blocks=len(observed),min_delta=min(observed),max_delta=max(observed),
       equally_weighted=pooled,possible_allocations=len(estimates),exact_abs=np.mean(abs(estimates)>=abs(pooled)-1e-9))]))
def archive(folder,dest):
 dfs=[];out=[]
 for key in ['ena_march','ena_raw']:
  a=pd.read_csv(get(key,folder),sep='\t')
  dfs.append(a)
  lengths=a.base_count/a.read_count
  out.append(dict(source=key,runs=len(a),run_min=a.read_count.min(),run_max=a.read_count.max(),
    min_bases_per_pair=lengths.min(),max_bases_per_pair=lengths.max()))
 for k in ['run_accession','experiment_accession','sample_accession','read_count']:
  assert not set(dfs[0][k])&set(dfs[1][k])
 def hashes(a):
  return set(h for v in a.fastq_md5 for h in v.split(';'))
 assert not hashes(dfs[0])&hashes(dfs[1])
 ot(dest/'transfer_archives.csv',pd.DataFrame(out))
def check_cpm(folder,panel,dest):
 # Standard-library reimplementation on GSE193539 without data-frame arithmetic.
 mask={k for k in panel.symbol}
 keep={}
 with gzip.open(get('annot',folder),'rt') as f:
  for ln in f:
   if ln.startswith('#'):continue
   sym=ln.split('gene_name "')[1].split('"')[0]
   if sym in mask:keep[ln.split('gene_id "')[1].split('"')[0].split('.')[0]]=sym
 assert len(set(keep.values()))==100
 total=[0]*8;rows={}
 with gzip.open(get('amir',folder),'rt') as f:
  reader=csv.reader(f,delimiter='\t')
  cols=next(reader)[5:]
  assert [int(k.split('_S')[1]) for k in cols]==[30,31,32,34,35,36,37,38]
  for r in reader:
   vals=[int(k) for k in r[5:]]
   total=[a+b for a,b in zip(total,vals)]
   if r[0] in keep:
    assert keep[r[0]] not in rows
    rows[keep[r[0]]]=vals
 assert len(rows)==100
 signs=panel.set_index('symbol').sign.to_dict()
 vals={k:[math.log2(x/n*1e6+.5) for x,n in zip(v,total)] for k,v in rows.items()}
 scores=[sum(signs[k]*vals[k][i] for k in sorted(mask))/50 for i in range(8)]
 actual=st.fmean(scores[3:])-st.fmean(scores[:3])
 diffs=[]
 for c in itertools.combinations(range(8),3):
  diffs.append(st.fmean(scores[i] for i in range(8) if i not in c)-st.fmean(scores[i] for i in c))
 directions=sum((st.fmean(v[3:])-st.fmean(v[:3]))*signs[k]>0 for k,v in vals.items())
 t=pd.read_csv(dest/'transfer_effects.csv')
 target=t[t.study.eq('amir')&t.exact_abs.notna()].iloc[0]
 count=sum(abs(d)>=abs(actual)-1e-7 for d in diffs)
 assert abs(actual-target.delta)<1e-6 and directions==target.named_direction_agree and abs(count/len(diffs)-target.exact_abs)<1e-7
 print('independent CPM and absolute permutation checked',round(actual,5),directions,count,len(diffs))
def main(folder,dest,old):
 g,ref,_=transfer_train.train(folder,old)
 panel=g[g.model.eq('both')&g['rank'].le(50)]
 check_cpm(folder,panel,dest);archive(folder,dest)
 z,_=march.derive(folder)
 block_check(z[2,'count'],panel,dest)
 target=next(s for s in interventions.load(folder) if s.name=='amir')
 omitted=set(assignment.tables(folder)[3].Symbol)
 x=target.log();treat=group_delta(target,x)
 base=ref[ref.model=='both'].set_index('symbol').reference
 out=[]
 for name,effect in [('11_week',base),('4_week',group_delta(z[1,'count'],z[1,'count'].log())),
        ('8_week',group_delta(z[2,'count'],z[2,'count'].log()))]:
  common=effect.index.intersection(treat.index).intersection(base.index)
  trimmed=common[effect[common].abs()<=effect[common].abs().quantile(.95)]
  for tag,ks in [('all',common),('omit674',common.difference(omitted)),('trim_top5pc',trimmed),
                 ('trim_and_omit',trimmed.difference(omitted))]:
   u,v=effect.loc[ks],treat.loc[ks]
   out.append(dict(reference=name,analysis=tag,n_common=len(ks),sign_fraction=(np.sign(u)==np.sign(v)).mean(),
                   rank_r=spearmanr(u,v).statistic))
 ot(dest/'transfer_sensitivity.csv',pd.DataFrame(out))
 # A source-defined panel using all unique mapped symbols in each March comparison.
 summary=[]
 for age in [1,2]:
  sig=pd.read_excel(get('march',folder),sheet_name=f'DEGs {age}M').set_index('symbol')
  valid=sig[sig.index.notna()&~sig.index.duplicated(keep=False)]
  for drop in (False,True):
   ss=valid[~valid.index.isin(omitted)] if drop else valid
   up=ss.index[ss.log2FoldChange>0].intersection(x.index);dn=ss.index[ss.log2FoldChange<0].intersection(x.index)
   q=x.loc[up].mean()-x.loc[dn].mean()
   a=q[target.group=='treated'];b=q[target.group=='disease']
   summary.append(dict(age=age,omit674=drop,n_published=len(sig),n_valid=len(ss),n_up=len(up),n_down=len(dn),
      n_match=(treat[up]>0).sum()+(treat[dn]<0).sum(),panel=a.mean()-b.mean(),min_between=a.min()-b.max()))
 ot(dest/'transfer_author_panel.csv',pd.DataFrame(summary))
if __name__=='__main__':
 dest=Path(sys.argv[2]);main(Path(sys.argv[1]),dest,pd.read_csv(dest/'features.csv'))
