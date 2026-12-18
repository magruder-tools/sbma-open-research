"""Read only public matrices and metadata. Keep participant-level records in memory."""
from dataclasses import dataclass
import io,gzip,re
from pathlib import Path
import numpy as np
import pandas as pd
from acquire import get
from train import mapping,unique,ot,cpm
@dataclass
class Study:
 name:str; X:pd.DataFrame; names:pd.Series; group:pd.Series; unit:pd.Series; mode:str='counts'
 def asgene(self,values):
  assert self.X.index.equals(values.index)
  valid=unique(self.names)
  y=values.loc[valid].copy()
  y.index=self.names[valid]
  return y
 def raw(self):return self.asgene(self.X)
 def log(self,method='cpm',pseudo=.5):
  if self.mode=='abundance':val=self.X
  elif method=='cpm':val=cpm(self.X)
  elif method=='median':
   pos=self.X[(self.X>0).all(axis=1)]
   ln=np.log(pos)
   sf=np.exp(ln.sub(ln.mean(axis=1),axis=0).median())
   val=self.X/sf
  elif method=='raw':val=self.X
  else:raise ValueError(method)
  return self.asgene(np.log2(val+pseudo))
def build(name,x,names,group,unit=None,mode='counts'):
 x=x.astype(float)
 assert x.index.is_unique and x.columns.is_unique and (x>=0).all().all() and np.isfinite(x).all().all(),name
 assert set(group)==set(x.columns) and (unit is None or set(unit)==set(group)),name
 groups=pd.Series(group).loc[x.columns]
 units=pd.Series(unit).loc[x.columns] if unit else pd.Series(x.columns,index=x.columns)
 if name!='human':assert (groups.groupby(units).nunique()==1).all()
 sym=pd.Series(names,index=x.index)
 assert len(sym)>0 and (sym.notna().sum()>1000),name
 return Study(name,x,sym,groups,units,mode)
def samples(folder,k):
 text=get(f'GSE{k}',folder).read_text()
 ss=text.split('^SAMPLE = ')[1:]
 assert ss and len(ss)==len(set(s.splitlines()[0] for s in ss))
 for s in ss:
  t=re.search(r'!Sample_title = (.*)',s)[1].strip()
  ds=re.findall(r'!Sample_description = (.*)',s)
  yield t,ds,s
def lib(ds):return next(d.split(': ')[-1].replace('.','-') for d in ds if d.startswith('Library name:'))
def ens(x,m):
 id0=x.index.str.split('.').str[0]
 sym=m['symbol'].reindex(id0)
 sym.index=x.index
 return sym
def load(folder,only=None):
 def include(*names):return not only or any(k in only for k in names)
 def raw(k):return get(k,folder)
 m=mapping(folder)
 for age in [52,26,5]:
  k=f'ar{age}'
  if not include(k):continue
  x=pd.read_csv(raw(k),index_col=0)
  gr={}
  for t,ds,s in samples(folder,305395):
   if not t.startswith(f'{age}w-'):continue
   g=re.fullmatch(r'\d+w-(WT|AR113Q|ASO)\d+',t)[1]
   assert 'genotype: '+('wild-type' if g=='WT' else 'AR113Q') in s
   if age==52:assert 'treatment: '+('ASO' if g=='ASO' else 'vehicle') in s
   gr[lib(ds)]=g
  yield build(k,x.iloc[:,3:],x.external_gene_name,gr)
 if include('dn21ta','dn21edl'):
  x=pd.read_excel(io.BytesIO(gzip.open(raw('dn21'),'rb').read()),engine='xlrd',sheet_name='read.counts').set_index('EnsemblGeneID')
  for region in ['TA','EDL']:
   gr={}
   for t,ds,s in samples(folder,217928):
    r,g=re.search(r'\((TA|EDL)\), (DEN|sham)',t).groups()
    assert 'treatment: '+g in s
    if r==region:gr[ds[0]]=g
   assert len(gr)==8
   yield build('dn21'+region.lower(),x[list(gr)],x.GeneName,gr)
 if include('hu'):
  x=pd.read_excel(raw('hu'),sheet_name='Raw data').set_index('gene_id')
  gr={t:re.search('time point: (\\d+h)',s)[1] for t,ds,s in samples(folder,240814) if 'Sex: Male' in s and ('time point: 0h' in s or 'time point: 168h' in s)}
  assert len(gr)==15
  yield build('hu',x[list(gr)],x.gene_name,gr)
 if include('bac15','bac26'):
  x=pd.read_csv(raw('bac'),index_col=0)
  for age in [15,26]:
   gr={}
   for t,ds,s in samples(folder,296707):
    if not t.startswith(f'{age} '):continue
    g='SBMA' if 'SBMA' in t else 'rescue';c=lib(ds)
    assert ('HSA-Cre' in s)==(g=='rescue') and ('extrasynaptic' in t)==c.endswith('_e')
    gr[c]=g
   unit={c:c[:-2] for c in gr}
   assert len(set(unit.values()))==(7 if age==15 else 8) and all(sorted(c[-1] for c,u in unit.items() if u==key)==['e','p'] for key in set(unit.values()))
   yield build(f'bac{age}',x[list(gr)],ens(x,m),gr,unit)
 if include('human'):
  x=pd.read_csv(raw('hum'),sep='\t',index_col=0)
  gr={};unit={}
  for t,ds,s in samples(folder,297069):
   u=t.split(',')[0].strip()
   assert re.fullmatch(r'(?:SB|H)\d+',u)
   unit[lib(ds)]=u
   gr[lib(ds)]=('case' if u.startswith('SB') else 'control')+('_drug' if 'ARD-1676' in t else '_vehicle')
  assert len(set(unit.values()))==4 and pd.DataFrame({'g':gr,'u':unit}).groupby(['u','g']).size().eq(3).all()
  yield build('human',x.iloc[:,3:],x.external_gene_name.str.upper(),gr,unit)
 if include('indarko'):
  x=pd.read_excel(raw('indarko'),sheet_name='norm.txt')
  sm=x.iloc[:,0]
  gr={t:t.rsplit('_rep',1)[0] for t,ds,s in samples(folder,152756)}
  cols=[c for c in x if '_rep' in c]
  assert len(cols)==12
  yield build('indarko',x[cols],sm,gr,mode='abundance')
 for k in ['orx','dht']:
  if not include(k):continue
  x=pd.read_csv(raw(k),sep='\t',index_col=0)
  gr={c:c.rsplit('_',1)[0] for c in x}
  meta=[t for t,ds,s in samples(folder,299080) if ('tissue: Skeletal Muscle - spinalis' in s)==(k=='dht')]
  if k=='orx':assert set(meta)-set(gr)=={'KO_ORX_R6'} and set(gr)<=set(meta)
  else:assert pd.Series([t.rsplit('_',1)[0] for t in meta]).value_counts().to_dict()==pd.Series(gr).value_counts().to_dict()
  yield build(k,x,ens(x,m),gr)
 if include('dn14'):
  x=pd.read_excel(raw('dn14')).set_index('gene id')
  gr={t.split('[')[-1][:-1]:('DENV' if 'DENV' in t else 'CTL') for t,ds,s in samples(folder,217576)}
  yield build('dn14',x.iloc[:,:6],x['gene name'],gr,mode='abundance')
 if include('prog'):
  x=pd.read_csv(raw('prog'),index_col=0)
  gr={c:('KO' if '-AR-' in c else 'Ctrl') for c in x if c.startswith('PDGFRa-')}
  assert len(gr)==10
  yield build('prog',x[list(gr)],x.ext_gene,gr)
 if include('gc'):
  x=pd.read_csv(raw('gc'),sep='\t',index_col=0)
  gr={t.split(' ')[-1]:t.split(' ')[0] for t,ds,s in samples(folder,202787)}
  assert set(gr)==set(x)
  yield build('gc',x,ens(x,m),gr)
 if include('sca1','r62'):
  x=pd.read_csv(raw('polyq'),index_col=0)
  for mod in ['SCA1','R62']:
   gr={ds[-1].split(': ')[-1]:('WT' if '.WT' in t else 'case') for t,ds,s in samples(folder,329198) if t.startswith(mod)}
   assert len(gr)==(6 if mod=='SCA1' else 8)
   yield build(mod.lower(),x[list(gr)],x.external_gene_name,gr)
