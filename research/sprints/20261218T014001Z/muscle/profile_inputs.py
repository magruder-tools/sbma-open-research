"""M08. Read public mouse reference data using accession-specific label checks."""
from pathlib import Path
import re,sys
import numpy as np,pandas as pd
from acquire import get
from train import unique,mapping,cpm
from matrices import load,samples
import atlas,assignment

# Additional previously hashed inputs used alongside identity_inputs.csv
NEED='annot vm25 amir amirnorm GSE193539 atlas atlasmeta ar52 ar26 ar5 GSE305395 gc GSE202787'.split()
CYCLE='Mki67 Top2a Pcna Cdk1 Ccnb1 Ccnb2 Mcm2 Mcm3 Mcm4 Mcm5 Mcm6 Mcm7 Ube2c Cenpf Birc5'.split()

def source(folder):
 m=mapping(folder)
 ok=m.type.eq('protein_coding')&m.chrom.str.fullmatch(r'chr(?:[1-9]|1[0-9])')&unique(m.symbol)
 gene=m.loc[ok].set_index('symbol').chrom.str[3:].astype(int).sort_index()
 info=[];entries={};query={}
 def read(key,**opts):
  settings={'sep':'\t','index_col':0,'comment':'#'}
  return pd.read_csv(get(key,folder),**{**settings,**opts})
 def sm(x):
  x=x.copy()
  if x.index.str.startswith('ENSMUSG',na=False).mean()>.5:
   x.index=m.symbol.reindex(x.index.str.split('.').str[0]).values
  return x.loc[unique(x.index)&x.index.isin(gene.index)]
 def choose(study,label,kind,x,pattern,n):
  z=x.filter(regex=pattern)
  assert z.shape[1]==n,(study,label,z.columns,n)
  a=sm(z)
  assert a.index.is_unique and a.columns.is_unique and np.isfinite(a.values).all()
  assert (a>=0).all().all() and a.shape[0]>=1000
  # Use the sample, not the number of reads, as the unit when constructing medians.
  prof=cpm(a).median(axis=1)
  name=f'{study}_{label}';assert name not in entries
  entries[name]=prof
  info.append(dict(label=name,study=study,family=kind,n_profiles=n,genes=len(prof),
    available_cycle=len(set(CYCLE)&set(prof.index)),
    main=(len(prof)>=12000 and study!=313259)))
 def desc(n):return list(samples(folder,n))
 def header(n):return [t for t,d,s in desc(n)]
 def rs(n):
  x=read(f'id{n}')
  md=pd.read_csv(get(f'id{n}md',folder),sep='\t').set_index('external_id')
  assert set(md.index)==set(x) and (md.library_strategy=='RNA-Seq').all()
  assert md.sample_title.is_unique and set(md.sample_title)==set(t for t,ds,s in desc(n) if 'library_strategy = RNA-Seq' in s)
  assert set(x.index)==set(m.original)
  return x.rename(columns=md.sample_title.to_dict())
 def group(n,x,rows):
  for label,kind,regex,k in rows:choose(n,label,kind,x,regex,k)
 def individual(n,k,headerless):
  out=[]
  for j,(title,d,s) in enumerate(desc(n)[:k]):
   key=f'id{n}_{j+1}'
   assert get(key,folder).name in s
   f=read(key,header=None)
   if headerless:
    assert n==149934 and f.shape[1]==3 and all(i.startswith('N_') for i in f.index[:4])
    v=f.iloc[4:,0].copy() # STAR unstranded column
   else:
    assert n==125654 and f.shape[1]==1
    v=f.iloc[:,0].copy()
   v.name=title;out.append(v)
  z=pd.concat(out,axis=1)
  assert not z.isna().any().any()
  return z
 # Neural tumor culture backgrounds. The label refers to the reference only.
 x=individual(125654,3,False)
 assert list(x)==['Series#3: siRNA (-)','Series#3: siNC#1','Series#3: siNC#2']
 choose(125654,'NSC34','neural_line',x,'.',3)
 x=read('id268106_1',sep=',')
 assert sum(t.startswith('Neuro2a_control_') for t in header(268106))==3
 choose(268106,'N2a','neural_line',x,'^vehicle',3)
 x=read('id335602_1')
 assert sum(t.startswith('N2A_0hr_') for t in header(335602))==3
 for tag in [0,96]:choose(335602,f'N2A_A5_{tag}h','neural_line',x,f'^T{tag}\\.',3)
 group(106999,rs(106999),[
  ('mESC','pluripotent','_mESC_mDox_',5),('N2a','neural_line','N2A_Untreated',2),
  ('N2a_D2','neural_line','N2A_Day2_Diff_Replicate',2),
  ('N2a_D5','neural_line','N2A_Day5_Diff_Replicate',3),
  ('cortex','development','IUE_shNTC',3)])
 group(87862,rs(87862),[('N2a_UD','neural_line','^WT_UD_',2),('N2a_D','neural_line','^WT_D_',2)])
 # Embryonic differentiation and neuroendocrine challenges.
 group(114285,rs(114285),[
  ('mESC','pluripotent','^ES_',1),('neuroepithelium','development','^D2 ',2),
  ('motor_progenitor','development','^D4 ',2),('motor_neurons','development','^MN ',2),
  ('interneurons','development','^IN ',2)])
 group(72165,rs(72165),[('adrenal_medulla','secretory','^Adrenal',3),('carotid_body','secretory','^Carotid',3)])
 x=read('id263778_1').iloc[:,5:]
 label={ds[0]:t for t,ds,s in desc(263778)}
 assert set(c.split('/')[-2] for c in x)==set(label)
 x.columns=[label[c.split('/')[-2]] for c in x]
 group(263778,x,[('imCC','secretory','^imCC_WT',3),('iMEF','fibroblast','^iMEF_WT',3)])
 # Additional proliferating controls.
 x=individual(149934,12,True)
 for name in ['B16-OVA','MC38-OVA','4T1-HA','EMT6-HA','CT26-HA','Renca-HA']:
  choose(149934,name,'other_tumor',x,'^'+name+' repl',2)
 assert sum('control' in t for t in header(351257))==2
 choose(351257,'NIH3T3','fibroblast',read('id351257_1'),'ctrl',2)
 assert sum('Vehicle' in t for t in header(356281))==5
 choose(356281,'C2C12','myogenic',read('id356281_1'),'^Veh',5)
 for j,stage in [(1,'D'),(2,'UD')]:
  x=read(f'id190029_{j}',sep=',')
  assert set(x.filter(regex='^1hno'))==set(t for t in header(190029) if t.startswith('1hno') and t.endswith('-'+stage))
  choose(190029,'C2C12_'+stage,'myogenic',x,'^1hno',4)
 # Limb muscle and tissue references.
 x=rs(108402)
 for tag,rep in [('E18.5',1),('PN2',1),('PN14',2),('PN28',1),('22wks',1)]:
  choose(108402,tag,'limb_muscle',x,'_'+re.escape(tag)+'( |$)',rep)
 assert sum('Shank3(+/+)' in t for t in header(241812))==4
 choose(241812,'PN0_1','limb_muscle',read('id241812_1'),'^WT',4)
 for st in load(folder,['ar52','ar26','ar5','gc']):
  x=st.raw()
  if st.name=='gc':
   for g in ['Male_VEH','Female_VEH']:
    a=x.loc[:,st.group.eq(g)]
    choose(202787,g,'limb_muscle',a,'.',a.shape[1])
  else:
   a=x.loc[:,st.group.eq('WT')]
   choose(305395,'WT_'+st.name[2:]+'wk','limb_muscle',a,'.',a.shape[1])
 _,young,labels,_=atlas.reference(folder)
 assert labels.nunique()==17
 for tissue,k in labels.value_counts().sort_index().items():
  a=young.loc[:,labels.eq(tissue)]
  choose(132040,tissue,'limb_muscle' if tissue=='Limb_Muscle' else 'other_tissue',a,'.',k)
 # Oxford Nanopore control files. Only detected transcript lists are supplied.
 a=pd.read_csv(get('vm25',folder),sep='\t',usecols=[0,4],header=None,dtype=str)
 a=a.apply(lambda s:s.str.split('.').str[0]).drop_duplicates()
 mp=a.loc[unique(a[4])].set_index(4)[0]
 for j,tag,kind in [(1,'C2C12','myogenic'),(2,'NSC','neural_line')]:
  x=read(f'id313259_{j}')
  ids={d[0].split(': ')[-1] for t,d,s in desc(313259) if 'Control-No co-culture' in t and t.startswith(tag)}
  assert set(x.filter(regex='_C_'))==ids
  x=x.groupby(mp.reindex(x.index.str.split('.').str[0]).values).sum()
  choose(313259,tag if j==1 else 'NSC34',kind,x,'_C_',6)
 # Query identity from M05b allocation checked against metadata and raw headers.
 x,_=assignment.read(folder)
 assert [t.split()[1] for t in header(193539)]==['WT']*4+['AR100Q']*3+['amiR']*5
 assert len(x.T)==12
 for g,z in [('W',x.iloc[:,:4]),('D',x.iloc[:,4:7]),('T',x.iloc[:,7:])]:
  a=cpm(sm(z)).copy()
  a.columns=[g+str(i+1) for i in range(len(z.T))]
  query[g]=a
 return pd.DataFrame(info).set_index('label'),entries,pd.concat(query.values(),axis=1),gene
if __name__=='__main__':
 q,e,x,g=source(Path(sys.argv[1]))
 print(q.groupby('study')[['n_profiles','genes','available_cycle','main']].min())
 print(q.groupby('family').size())
