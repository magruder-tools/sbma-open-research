"""M06. Recover GSE221480 gene counts and test sample grouping on published changes."""
from pathlib import Path
import io,itertools,json,re,sys,tarfile
import numpy as np,pandas as pd
from scipy import stats
from acquire import get
from matrices import build,samples
from train import mapping,ot,cpm
from interventions import qc_markers,cpm_sym
def txmap(folder):
 names=['ens','gene','kind','tx']
 t=pd.read_csv(get('vm25',folder),sep='\t',header=None,usecols=[0,1,2,4],names=names,keep_default_na=False)
 for code in ['tx','ens']:t[code]=t[code].str.split('.').str[0]
 counts=t.groupby('tx').ens.nunique()
 good=t[t.tx.isin(counts[counts==1].index)].drop_duplicates('tx')
 return good.set_index('tx').ens
def derive(folder):
 genemap=txmap(folder);m=mapping(folder);info={}
 for title,des,s in samples(folder,221480):
  name=re.search(r'!Sample_supplementary_file_1 = .*/([^/\n]+)',s)[1]
  genotype=re.search(r'!Sample_characteristics_ch1 = genotype: (.+)',s)[1]
  age=int(re.search(r'!Sample_characteristics_ch1 = age: (\d+)',s)[1])
  assert genotype in title and f'{age}month' in title
  assert (genotype=='AR100Q')==('_100Q_' in name)
  assert (age==1)==('_1M_' in name)
  info[name]=(age,genotype)
 groups={1:{},2:{}}
 frames={1:{},2:{}};tpm={1:{},2:{}};qc=[]
 with tarfile.open(get('salmon',folder)) as tar:
  assert set(tar.getnames())==set(info)
  geneids=None;tid=None
  for src in tar:
   age,genotype=info[src.name]
   with tarfile.open(fileobj=io.BytesIO(tar.extractfile(src).read()),mode='r:gz') as inner:
    target=next(m for m in inner if m.name.endswith('/quant.sf'))
    assert src.name.split('_',1)[1].removesuffix('.tar.gz')==target.name.split('/')[0]
    # Quantifications are read directly. No archive contents are extracted to disk.
    a=pd.read_csv(inner.extractfile(target),sep='\t',usecols=['Name','NumReads','TPM'])
    meta=json.load(inner.extractfile(next(m for m in inner if m.name.endswith('aux_info/meta_info.json'))))
    assert (a[['NumReads','TPM']]>=0).all().all() and a.Name.is_unique
    if tid is None:
     tid=a.Name;geneids=genemap.reindex(tid).to_numpy()
    assert a.Name.equals(tid)
    summed=a[['NumReads','TPM']].groupby(geneids).sum()
    groups[age][src.name]=genotype;frames[age][src.name]=summed.NumReads;tpm[age][src.name]=summed.TPM
    parsed=summed.NumReads.sum()/a.NumReads.sum()
    qc.append(dict(month=age,genotype=genotype,n_tx=len(a),mapped_tx=np.sum(pd.notna(geneids)),
      gene_n=len(summed),retained_fraction=parsed,assignment_rate=meta['percent_mapped'],library_reads=meta['num_processed'],
      length=meta.get('frag_length_mean')))
    assert parsed>.98
 out={}
 for age in [1,2]:
  for mode,obj in [('count',frames),('TPM',tpm)]:
   x=pd.DataFrame(obj[age])
   out[age,mode]=build('march'+str(age),x,m.symbol.reindex(x.index),groups[age])
 return out,pd.DataFrame(qc)
def median_counts(x):
 v=np.log(x[(x>0).all(axis=1)])
 return x/np.exp(v.sub(v.mean(axis=1),axis=0).median())
def compare(st,data,age,unit,mode):
 x=st.X
 n=len(st.group)
 z=median_counts(x) if unit=='count' else x
 choices=range(n)
 idx=x.index.intersection(data.index)
 idx=idx[(x.loc[idx].mean(axis=1)>=5).values]
 target=data.loc[idx,'log2FoldChange'].to_numpy();r=z.loc[idx].to_numpy()
 rows=[]
 for m in sorted({n//2,(n+1)//2}):
  for ix in itertools.combinations(choices,m):
   sel=np.isin(np.arange(n),ix)
   diff=np.log2((r[:,sel].mean(axis=1)+.5)/(r[:,~sel].mean(axis=1)+.5))
   rows.append(dict(month=age,unit=unit,mode=mode,n_disease=m,n_WT=n-m,
     as_labeled=np.array_equal(st.group.eq('AR100Q').values,sel),
     panel_genes=len(data),common=len(idx),spearman=stats.spearmanr(diff,target).statistic,
     sign_agreement=(np.sign(diff)==np.sign(target)).mean(),rmse=np.mean((diff-target)**2)**.5,
     median_abs_error=np.median(abs(diff-target))))
 t=pd.DataFrame(rows).sort_values('rmse')
 r=t[t.as_labeled].iloc[0].to_dict()
 r.update(n_allocations=len(t),better_fit=(t.rmse<r['rmse']-1e-9).sum(),best_n_disease=t.iloc[0].n_disease,
    best_rmse=t.iloc[0].rmse,runnerup_rmse=t.iloc[1].rmse,best_rho=t.iloc[0].spearman,
    best_sign=t.iloc[0].sign_agreement)
 return r
def main(folder,dest):
 studies,qc=derive(folder)
 out=[];marks=[];summ=[]
 for age in [1,2]:
  author=pd.read_excel(get('march',folder),sheet_name='DEGs %dM'%age).set_index('ensembl')
  assert author.index.is_unique
  for unit in ('count','TPM'):
   st=studies[age,unit]
   out.append(compare(st,author,age,unit,'aggregate'))
   if unit=='count':marks+=qc_markers(cpm_sym(st),st.X,st.name,st.group)
  x=qc[qc.month==age]
  for g,v in x.groupby('genotype'):
   summ.append(dict(month=age,genotype=g,libraries=len(v),mapped_tx=v.mapped_tx.min(),n_tx=v.n_tx.max(),
    min_retained=v.retained_fraction.min(),min_assigned=v.assignment_rate.min(),max_assigned=v.assignment_rate.max(),
    min_reads=v.library_reads.min(),max_reads=v.library_reads.max()))
 result=pd.DataFrame(out)
 ot(dest/'march_assignment.csv',result);ot(dest/'march_qc.csv',pd.DataFrame(summ))
 ot(dest/'march_markers.csv',pd.DataFrame(marks))
 return studies,result
if __name__=='__main__':main(Path(sys.argv[1]),Path(sys.argv[2]))
