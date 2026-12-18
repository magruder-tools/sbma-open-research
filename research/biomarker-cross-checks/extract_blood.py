"""Read Fig4 numeric data. Match only 40 proteins. Independently read color values from original figure in PDF, no human records."""
from pathlib import Path
import pandas as pd, numpy as np, fitz, hashlib,sys
I=Path(__file__).resolve().parent/'inputs'
root=Path(sys.argv[1])
def locate(name,sha):
 for f in root.rglob(name):
  if hashlib.sha256(f.read_bytes()).hexdigest()==sha:return f
 raise FileNotFoundError(name)
p=locate('paper.pdf','95e776dad7d573e8ab7dd588668471d3cd8799d0656db723f48acc397fffb7df')
f=locate('supporting_data.xlsx','d79e58a2ffc8ff023d63e66ed729ce14a53f61b1be2b957f7f29100878ac7703')
x=pd.read_excel(f,sheet_name='Fig4',header=1)
s=pd.read_excel(f,sheet_name='Fig2 B.D+Fig3',header=1)
x['trait']=x.Trait.replace({'Creatinine.Kinase':'CK','Creatine.Kinase':'CK'})
panel=set(x[x.Study=='NIH'].Protein);assert len(panel)==40 and len(x)==1220
s=s[s.Protein.isin(panel)].copy()
s.to_csv(I/'blood_case_control.csv',index=False)
d=x[x.Protein.isin(panel)].copy()
assert len(d)==1120 and not d.duplicated(['Study','Protein','trait']).any()
names='Insulin Glucose NGRN ENO3 MYBPC2 SORBS1 MYL1 MYLPF HSPA2 CORO6 TTN CHCHD10 FABP3 HSPB6 NOS1 IDI2 DUSP29 NEB DTNB CSRP3 MB DMD RBFOX3 ACTN2 MYBPC1 CA3 NDUFS6 USP28 MYL3 EDA2R PHOSPHO1 KLHL41 GOT1 THOP1 TPM3 ALT CAPN3 MYOM3 MYOM2 CK MEGF10 AST RGMA MSTN ART3 Creatinine'.split()
assert panel<set(names)
doc=fitz.open(p); pm=fitz.Pixmap(doc,doc[6].get_images()[0][0])
im=np.frombuffer(pm.samples,np.uint8).reshape(1160,2103,3)
traits={'NIH':['Creatinine','CK','Thigh.MRI.Muscle.Fat.Fraction','ALT','AST','HOMA.IR','Glucose','Insulin'],'UCL':'Creatinine CK ALT AST Glucose Breathing Tongue Cheeks Speech Salivation Swallow Writing Eating Dressing Sitting Supine Bowing Walking Stairs 6MWT'.split()}
def value(r):
 a=round(60.5+39.78*names.index(r.Protein));b=round((81 if r.Study=='NIH' else 346)+31.6*traits[r.Study].index(r.trait))
 box=im[b-9:b+10,a-13:a+14].reshape(-1,3)
 rgb,freq=np.unique(box,axis=0,return_counts=True);R,G,B=map(int,rgb[freq.argmax()])
 return R-B+np.sign(R-B)*(255-G)
d['pixel_index']=d.apply(value,axis=1)
print(d.groupby('Study').apply(lambda t:pd.Series([t.r.corr(t.pixel_index,method='spearman'),sum(t.r*t.pixel_index<0),sum(t.pixel_index==0)])))
print(d[(d.Protein=='EDA2R')&(d.trait=='Creatinine')].to_string(index=False))
d.to_csv(I/'blood_table.csv',index=False)
m=pd.read_excel(f,sheet_name='Fig5 F',header=1).merge(pd.read_excel(f,sheet_name='Fig5 D',header=1)[['Protein','Log2FoldChange','P']].rename(columns={'P':'P_group'}),on='Protein',validate='1:1',how='left')
assert len(m)==92
m.to_csv(I/'mouse_proteins.csv',index=False)
import openpyxl
rows=[]
for file,contrasts in [('jci.insight.203215.sdt4.xlsx',['AR52','ASO52']),('kt6.xlsx',['AR26','AR5']),('kt7.xlsx',['SCA1','R6'])]:
 w=openpyxl.load_workbook(next(root.rglob(file)),read_only=True,data_only=True)
 for sh,tag in zip(w,contrasts):
  u=sh.values; cols=next(u); q=pd.DataFrame(u,columns=cols)
  q=q.loc[q.gene.isin(m.Protein),['gene','log2FoldChange','padj','diffexpressed']].copy()
  assert not q.gene.duplicated().any()
  q['contrast']=tag;rows.append(q)
pd.concat(rows).to_csv(I/'mouse_lookup.csv',index=False)
full=pd.read_excel(f,sheet_name='Fig2 B.D+Fig3',header=1)
b=full[full.Protein.isin(set(m.Protein.str.upper())|{'TNFSF12','EDA','RGMA','EDA2R','EDAR'})].copy()
print('Duplicates',b[b.duplicated(['Protein','Study'],False)].Protein.unique())
b.to_csv(I/'blood_extension.csv',index=False)
