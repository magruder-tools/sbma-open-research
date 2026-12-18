"""Training on GSE216372 and SRP196460 only. No test filenames are opened."""
from pathlib import Path
import gzip, re, sys, csv
import numpy as np
import pandas as pd
from acquire import get
def ot(f,t):t.to_csv(f,index=False,float_format='%.8g',lineterminator='\n')
def attr(s,tag):
 return re.search(f'{tag} "([^"]+)"',s)[1]
def mapping(folder):
 g=[]
 with gzip.open(get('annot',folder),'rt') as f:
  for line in f:
   if line.startswith('#'): continue
   chrom=line.split('\t',1)[0];id0=attr(line,'gene_id')
   g.append([id0,id0.split('.')[0],attr(line,'gene_name'),chrom,attr(line,'gene_type')])
 m=pd.DataFrame(g,columns=['original','ens','symbol','chrom','type']).set_index('ens')
 assert m.index.is_unique and m.original.is_unique
 return m
def unique(names):
 return names.notna() & ~names.duplicated(keep=False)
def as_symbol(x,sym):
 assert x.index.equals(sym.index)
 ok=unique(sym)
 y=x.loc[ok].copy()
 y.index=sym[ok].values
 assert y.index.is_unique and y.columns.is_unique
 return y
def cpm(x):
 assert x.index.is_unique and x.columns.is_unique
 assert (x>=0).all().all() and (x.sum()>0).all()
 return x/x.sum()*1e6
def load_training(folder):
 m=mapping(folder)
 den=pd.read_csv(get('dn',folder),sep='\t',comment='#',index_col=0)
 meta=pd.read_csv(get('mddn',folder),sep='\t').set_index('external_id')
 assert meta.study.eq('SRP196460').all() and set(meta.index)==set(den.columns)
 den=den.rename(columns=meta.library_name.to_dict())
 assert set(den.columns)=={f'{k}-{j}-{i}' for k in ['DN','CTL'] for j in [0,1,3,7,14,30,90] for i in range(1,5)}
 assert set(den.index)==set(m.original)
 den.index=den.index.str.split('.').str[0]
 ar=pd.read_excel(get('arko',folder),sheet_name='all_genes_all_samples_final_add',usecols=[0,*range(1,9),32]).set_index('GeneID')
 sm=ar.pop('Genename')
 assert ar.index.is_unique and sorted(c.split('_')[0] for c in ar)==['ARKO']*4+['WT']*4
 return m,ar,sm,den
def contrast(X,Y=None):
 """Per gene, return mean change, empirical SE and signed minimum leave-one-unit-out magnitude."""
 if Y is None:
  d=X.mean(axis=1)
  se=X.std(axis=1,ddof=1)/np.sqrt(X.shape[1])
  loo=(X.sum(axis=1,keepdims=True)-X)/(X.shape[1]-1)
 else:
  d=X.mean(axis=1)-Y.mean(axis=1)
  se=np.sqrt(X.var(axis=1,ddof=1)/X.shape[1]+Y.var(axis=1,ddof=1)/Y.shape[1])
  loo=np.c_[(X.sum(axis=1,keepdims=True)-X)/(X.shape[1]-1)-Y.mean(axis=1,keepdims=True),
            X.mean(axis=1,keepdims=True)-(Y.sum(axis=1,keepdims=True)-Y)/(Y.shape[1]-1)]
 return d,se,(np.sign(d[:,None])*loo).min(axis=1)
def derive(folder):
 m,ar,sm,den=load_training(folder)
 md=sorted(k for k in den if int(k.split('-')[1]) in (14,30,90))
 a=cpm(ar)
 n=cpm(den[md])
 # All eligible identifiers are one-to-one between independently annotated Ensembl inputs.
 use=m.chrom.str.fullmatch(r'chr(?:[1-9]|1[0-9])') & (m.type=='protein_coding') & unique(m.symbol)
 use &= unique(sm).reindex(m.index,fill_value=False) & (sm.reindex(m.index)==m.symbol)
 use &= (a.median(axis=1).reindex(m.index)>=1)&(n.median(axis=1).reindex(m.index)>=1)
 use &= ~m.symbol.str.match(r'^(?:Rpl\d|Rps\d|Chrn|Eda2r$|Tnfrsf12a$|Eda$)')
 genes=m.index[use]
 z=m.loc[genes,['symbol']].copy()
 a=np.log2(a.loc[genes]+.5); n=np.log2(n.loc[genes]+.5)
 z['A'],z['A_se'],z['A_loo']=contrast(a.filter(regex='^ARKO_').values,a.filter(regex='^WT_').values)
 diffs=[]
 for day in [14,30,90]:
  d=n[[f'DN-{day}-{j}' for j in range(1,5)]].values-n[[f'CTL-{day}-{j}' for j in range(1,5)]].values
  z[f'N{day}']=d.mean(axis=1);diffs.append(d)
 z['N'],z['N_se'],z['N_loo']=contrast(np.hstack(diffs))
 out=[];report=[]
 for axis,other in [('A','N'),('N','A')]:
  stable=(z[f'{axis}_loo']>0)&(z[other].abs()<=.25)
  if axis=='N':
   for day in [14,30,90]:stable &= z[f'N{day}']*z.N>0
  for sign in [1,-1]:
   s=z[stable&(z[axis]*sign>0)].copy()
   s['metric']=s[f'{axis}_loo']/np.sqrt(s[f'{axis}_se']**2+.10**2)
   s['axis']=axis;s['sign']=sign
   s=s.sort_values(['metric','symbol'],ascending=[False,True],kind='stable')
   s['rank']=np.arange(1,len(s)+1)
   report.append(dict(axis=axis,sign=sign,eligible_both=len(z),eligible_direction=len(s),primary_n=min(25,len(s))))
   assert len(s)>=25
   out.append(s.head(50))
 features=pd.concat(out).reset_index().rename(columns={'index':'ens'})
 assert features[features['rank']<=25].symbol.is_unique
 return features,pd.DataFrame(report)
if __name__=='__main__':
 dest=Path(sys.argv[2]);dest.mkdir(exist_ok=True)
 f,r=derive(Path(sys.argv[1]));ot(dest/'features.csv',f);ot(dest/'selection.csv',r)
