"""M09b/c. Collate existing public mouse bulk muscle cohorts for state comparisons."""
from pathlib import Path
import io,re,tarfile
from dataclasses import dataclass
import numpy as np,pandas as pd
from acquire import get
from train import mapping,cpm,unique
from matrices import load,samples,ens
import interventions,march

ADDITIONAL='dn mddn GSE217928 dn21 GSE296707 bac polyq GSE329198 GSE166655 ar45 GSE185977 bmp GSE221480 salmon'.split()
@dataclass
class Cohort:
 key:str
 study:str
 x:pd.DataFrame
 group:pd.Series
 kind:str='count'
 def select(self,label):
  assert label in self.group.values,(label,self.key)
  return self.x.loc[:,self.group.eq(label)]
def pack(key,study,x,groups,kind='count'):
 assert x.columns.is_unique and x.index.is_unique and x.shape[0]>5000
 assert set(groups)==set(x)
 return Cohort(key,str(study),cpm(x),pd.Series(groups).loc[x.columns],kind)
def archive(folder,n,blank):
 info={}
 for t,ds,s in samples(folder,n):
  file=re.search(r'!Sample_supplementary_file_1 = .*/(.+)',s)[1]
  if n==313229:
   arm,condition,rep=re.fullmatch(r'TA, (Ad Libitum|Intermittent Fasting), (Saline|CTX), rep([0-9]+)',t).groups()
   tag='ad' if arm=='Ad Libitum' else 'if'
   number,side=re.search(r'_([0-9]+)([LR])_HTSeq',file).groups()
   assert side==('L' if condition=='Saline' else 'R')
   info[file]=(tag+'_'+condition,int(number))
  else:
   tag=re.fullmatch(r'GP muscle from (control|KIC|48 hour fasted) mouse (\d+)',t)
   if not tag:continue
   assert 'age: 66 days' in s
   info[file]=({'control':'control','KIC':'KIC','48 hour fasted':'fasted'}[tag[1]],int(tag[2]))
 data={}
 with tarfile.open(get('sev'+str(n),folder)) as tar:
  assert set(info).issubset(tar.getnames())
  for fn in info:
   v=pd.read_csv(tar.extractfile(fn),compression='gzip',sep='\t',header=None if blank else 0,index_col=0)
   assert v.shape[1]==1 and v.index.is_unique
   data[info[fn]]=v.iloc[:,0]
 x=pd.DataFrame(data)
 assert x.shape[1]==len(info) and not x.isna().any().any()
 return x
def symbols(x,m):
 s=ens(x,m)
 ok=unique(s)
 z=x.loc[ok].copy();z.index=s.loc[ok].values
 return z
def rc(folder,n):
 x=pd.read_csv(get('sev'+str(n),folder),index_col=0,sep='\t',comment='#')
 md=pd.read_csv(get('sev'+str(n)+'md',folder),sep='\t',index_col='external_id')
 assert set(x)==set(md.index) and md.sample_title.nunique()==md.sample_name.nunique()
 names={s.splitlines()[0]:t for t,d,s in samples(folder,n)}
 assert set(md.sample_name)==set(names) and md.sample_name.map(names).eq(md.sample_title).all()
 return x.T.groupby(md.sample_title).sum().T
def training(folder):
 m=mapping(folder)
 x=pd.read_csv(get('dn',folder),index_col=0,sep='\t',comment='#')
 md=pd.read_csv(get('mddn',folder),sep='\t',index_col='external_id')
 assert set(md.index)==set(x) and md.study.eq('SRP196460').all()
 x=symbols(x.rename(columns=md.library_name.to_dict()),m)
 for day in [0,1,3,7,14,30,90]:
  g={f'{arm}-{day}-{rep}':arm for arm in ['CTL','DN'] for rep in range(1,5)}
  yield pack('day'+str(day),'SRP196460',x[list(g)],g,'coverage')
 y=symbols(archive(folder,313229,True),m)
 for tag in ['ad','if']:
  a=y[tag+'_Saline'].sort_index(axis=1)
  b=y[tag+'_CTX'].sort_index(axis=1)
  assert list(a)==list(b) and len(a.T)==4
  a.columns=['saline'+str(i) for i in a];b.columns=['injured'+str(i) for i in b]
  z=pd.concat([a,b],axis=1)
  yield pack('injury_'+tag,313229,z,{i:'saline' if i.startswith('saline') else 'injured' for i in z})
def fpkm(folder,m):
 import openpyxl
 titles=[t for t,d,s in samples(folder,261089)]
 assert titles==[f'TA muscle, {phase} Group, CTX Injected, Subject {i}' for phase in ['Proliferation','Differentiation','Maturation'] for i in range(1,5)]+[f'TA muscle, non-CTX Injected, Subject {i}' for i in range(1,4)]
 w=openpyxl.load_workbook(get('sev261089',folder),read_only=True,data_only=True)
 sheets=['Proliferation Stages Values','Differentiation Stage Values','Maturation Stage Values']
 xt=[];ctrl=None
 for sheet,tag in zip(sheets,['PX','DX','MX']):
  sh=w[sheet];rows=sh.iter_rows(min_row=2,values_only=True)
  head=list(next(rows))
  cols=[0,3,4,5,6,9,10,11]
  labels=[head[i] for i in cols]
  assert labels==['gene_id']+[tag+'_'+str(i) for i in range(1,5)]+['U_1','U_2','U_3']
  a=pd.DataFrame([[v[i] for i in cols] for v in rows],columns=labels).set_index('gene_id')
  a=a[a.index.notna()]
  assert a.index.is_unique
  if ctrl is None:ctrl=a.iloc[:,4:]
  else:assert ctrl.equals(a.iloc[:,4:].reindex(ctrl.index))
  xt.append(a.iloc[:,:4])
 w.close()
 y=symbols(pd.concat([ctrl]+xt,axis=1),m)
 return pack('injury_stage',261089,y,{i:i.split('_')[0] for i in y},'FPKM')
def heldout(folder,include_fpkm=True):
 m=mapping(folder)
 z=symbols(rc(folder,136627),m)
 g={t:'control' if t.startswith('WT_VEH_CON') else 'denervation' for t in z if t.startswith('WT_VEH_')}
 assert list(g.values()).count('control')==8 and list(g.values()).count('denervation')==7
 yield pack('surgery14',136627,z[list(g)],g,'coverage')
 y=symbols(rc(folder,127929),m)
 assert set(y)=={t+str(i) for t in ['WT','mdxmTR'] for i in range(1,7)}
 g={c:'WT' if c.startswith('WT') else 'mdx_mTR' for c in y}
 assert len(g)==12 and list(g.values()).count('WT')==6
 yield pack('mdx_mTR',127929,y,g,'coverage')
 z=archive(folder,272083,False)
 z.columns=[a+'_'+str(b) for a,b in z.columns]
 assert len(z.T)==9
 yield pack('cachexia',272083,z,{c:c.split('_')[0] for c in z})
 # Compute within-unit means before any comparison when spatial regions were sampled together.
 stages={'dn21ta':217928,'dn21edl':217928,'bac15':296707,'bac26':296707,
  'ar5':305395,'ar26':305395,'ar52':305395,'gc':202787,'sca1':329198,'r62':329198}
 for st in load(folder,list(stages)):
  x=cpm(st.raw())
  collapsed=x.T.groupby(st.unit).mean().T
  yield pack(st.name,stages[st.name],collapsed,st.group.groupby(st.unit).first().to_dict())
 data,_=march.derive(folder)
 for age in [1,2]:
  st=data[age,'count']
  yield pack(st.name,221480,st.raw(),st.group.to_dict())
 for st in interventions.load(folder):
  x=st.raw();gr=st.group
  if st.name=='amir':
   gr=gr[gr.ne('WT')];x=x[gr.index]
  yield pack(st.name,{'amir':193539,'ar45':166655,'bmp':185977}[st.name],x,gr.to_dict())
 if include_fpkm:yield fpkm(folder,m)
def all_cohorts(folder,include_fpkm=True):
 yield from training(folder)
 yield from heldout(folder,include_fpkm)
