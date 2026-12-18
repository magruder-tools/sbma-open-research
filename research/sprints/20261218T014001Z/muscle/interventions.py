"""M05. Treatment identities, RNA quality checks and forecast follow-up panels."""
from pathlib import Path
import sys,re,itertools
import numpy as np,pandas as pd
from scipy.stats import spearmanr
from matrices import build,ens,samples
from acquire import get
from train import mapping,ot,cpm,unique
from score import results,measure,pairs
from qc import qc
import assignment
MUSCLE='Acta1 Ttn Ckm Myh1 Myh2 Myh4 Myh7 Neb Atp2a1 Tnnt3 Myl1'.split()
YGENES='Ddx3y Eif2s3y Kdm5d Uty'.split()
PANELS={'muscle':MUSCLE,'Y_markers':YGENES,'Xist':['Xist'],'vascular':['Pecam1','Cdh5','Vwf','Kdr'],
 'adipose':['Adipoq','Lep','Lpl','Ucp1','Pparg'],'liver':['Alb','Ttr','Apoa1','Fga','Fgb'],
 'ECM':['Col1a1','Col1a2','Col3a1','Pdgfra','Dcn'],'immune':['Cd3d','Cd68','Ptprc','Cd74','Lyz2'],
 'neural':['Snap25','Syp','Tubb3','Map2','Elavl3','Rbfox3','Nefl','Gfap','Mbp','Aldh1l1','Slc17a7'],
 'blood':['Hbb-bs','Hba-a1','Hbb-bt','Hba-a2']}
def vector(folder):
 for key,k in [('ar45',166655),('bmp',185977)]:
  x=pd.read_csv(get(key,folder),sep='\t',index_col=0)
  names=x.pop('GeneName')
  group={}
  for t,d,s in samples(folder,k):
   sample=re.search(r'\[(.+)\]',t)[1] if k==185977 else t
   tag=re.search(r'characteristics_ch1 = treatment: (.+)',s)[1]
   tag={'AAV9-AR45':'treated','AAV9-BMP7':'treated','AAV9-GFP':'disease','Untreated':'WT'}[tag]
   assert sample.split('_')[-2]=={'treated':'A','disease':'B','WT':'WT'}[tag]
   group[sample]=tag
  yield build(key,x,names,group)
def load(folder):
 yield from vector(folder)
 x,_=assignment.read(folder)
 labels=[t.split()[1] for t,d,s in samples(folder,193539)]
 assert labels==['WT']*4+['AR100Q']*3+['amiR']*5
 group=dict(zip(x.columns,['WT']*4+['disease']*3+['treated']*5))
 yield build('amir',x,ens(x,mapping(folder)),group)
def cpm_sym(st):
 return st.asgene(cpm(st.X))
def qc_markers(z,matrix,project,group):
 out=[]
 for k in group.unique():
  choice=group==k
  x=z.loc[:,choice]
  raw=matrix.loc[:,choice]
  panels=dict(PANELS)
  for key,prefix in [('ribosome','^Rp[ls][0-9]'),('mitochondrial','^mt-')]:
   panels[key]=x.index[x.index.str.match(prefix)].tolist()
  for marker in MUSCLE+YGENES+'Gapdh Rplp0 Hprt Eef1a1 Actb Chgb Kdm1a Prmt6 Bmp7 Ar'.split():
   panels[marker]=[marker]
  for key,genes in panels.items():
   common=x.index.intersection(genes)
   vals=x.loc[common].sum() if len(common) else None
   out.append(dict(study=project,group=k,metric=key,n_libraries=x.shape[1],n_mapped=len(common),n_features=len(genes),
       mean_cpm=vals.mean() if len(common) else None,min_cpm=vals.min() if len(common) else None,
       max_cpm=vals.max() if len(common) else None))
  vals=raw.apply(lambda s:s.nlargest(10).sum()/s.sum()*1e6)
  out.append(dict(study=project,group=k,metric='top10',n_libraries=x.shape[1],n_mapped=10,n_features=10,
       mean_cpm=vals.mean(),min_cpm=vals.min(),max_cpm=vals.max()))
 return out
def archive_check(folder,studies):
 out=[];ids=[]
 for st,k in zip(studies,[701490,771642,796563]):
  a=pd.read_csv(get('ena'+str(k),folder),sep='\t')
  assert a.sample_title.is_unique and a.sample_accession.is_unique and a.run_accession.is_unique
  titles=[t for t,d,s in samples(folder,{701490:166655,771642:185977,796563:193539}[k])]
  assert sorted(a.sample_title)==sorted(titles)
  query=a.set_index('sample_title').loc[titles]
  ids.extend(query.run_accession.tolist())
  if st.name!='amir':
   cols=[v.split('[')[-1].rstrip(']') for v in titles]
   assert cols==list(st.X.columns)
  total=st.X.sum(axis=0).values
  out.append(dict(study=st.name,n=len(a),run_count_min=a.read_count.min(),run_count_max=a.read_count.max(),
      assigned_min=total.min(),assigned_max=total.max(),rank_r=spearmanr(total,query.read_count).statistic))
 assert len(set(ids))==27
 return out
def duplicates(studies):
 out=[]
 for a,b in itertools.combinations(studies,2):
  ix=a.X.index.intersection(b.X.index)
  assert len(ix)>10000
  x,y=[st.X.loc[ix] for st in (a,b)]
  cc=np.log2(pd.concat([x,y],axis=1)+.5).corr().loc[x.columns,y.columns].to_numpy()
  eq=[(x[k]==y[q]).mean() for k in x for q in y]
  out.append(dict(study_1=a.name,study_2=b.name,n_genes=len(ix),comparisons=len(eq),exact_duplicates=sum(v==1 for v in eq),
       highest_fraction_identical=max(eq),highest_log_count_r=cc.max()))
 return out
def main(folder,dest,features):
 studies=list(load(folder))
 tab=[];cov=[];qcrows=[];mrks=[]
 for st in studies:
  qcrows.append(qc(st)[0])
  mrks.extend(qc_markers(cpm_sym(st),st.X,st.name,st.group))
  pairs[st.name]=[('disease','WT'),('treated','disease'),('treated','WT')]
  scores,coverage=measure(st,features)
  for g in ['Kdm1a','Prmt6','Bmp7']:
   for mode in ['cpm','median']:
    z=st.log(mode)
    scores[g+'_'+mode]=z.loc[g] if g in z.index else np.nan
  tab+=list(results(st,scores));cov+=coverage
 ot(dest/'extension_qc.csv',pd.DataFrame(qcrows))
 ot(dest/'extension_coverage.csv',pd.DataFrame(cov))
 ot(dest/'extension_contrasts.csv',pd.DataFrame(tab))
 ot(dest/'extension_markers.csv',pd.DataFrame(mrks))
 ot(dest/'extension_archives.csv',pd.DataFrame(archive_check(folder,studies)))
 ot(dest/'extension_duplicates.csv',pd.DataFrame(duplicates(studies)))
if __name__=='__main__':
 dest=Path(sys.argv[2])
 main(Path(sys.argv[1]),dest,pd.read_csv(dest/'features.csv'))
