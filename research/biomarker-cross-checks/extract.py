"""Rebuild compact analysis inputs from local unmodified public files. See SOURCES.csv.
Run python extract.py <path-to-tree-containing-original-files>. Names are case sensitive.
"""
from pathlib import Path
import sys,pandas as pd,numpy as np,gzip,io,re,hashlib,csv,json,glob,openpyxl as op
I=Path(__file__).resolve().parent/'inputs';I.mkdir(exist_ok=True)
src=Path(sys.argv[1]); read={}
def get(name):
 if name not in read:
  paths=[x for x in src.rglob(name) if 'Cross_Model_Research' not in str(x) and 'Verification-Kit' not in str(x)]
  if not paths:raise FileNotFoundError(name)
  assert len({hashlib.sha256(x.read_bytes()).hexdigest() for x in paths})==1,paths
  read[name]=paths[0]
 return read[name]
def write(x,name):x.to_csv(I/(name+'.csv'),index=False,float_format='%.15g')
genes='Ar Eda Eda2r Edar Rgma Mstn Megf10 Art3 Mymx Mymk Myh3 Myh8 Myog Myod1 Myf5 Pax7 Nfkb2 Map3k14 Relb Fbxo32 Trim63 Tnfsf12 Tnfrsf12a Cdkn1a Cdkn2a'.split()
idx=[]; vals=[]; sets=[]
def target(D,X,g,symbol,studyinfo='counts'):
 assert X.index.is_unique and X.columns.is_unique
 assert X.shape[1]==len(g)
 assert not X.isna().any().any()
 names=pd.Series(symbol,index=X.index)
 mask=names.isin(genes)
 assert names[mask].is_unique and names[mask].isin(['Eda2r','Eda']).sum()==2,(D,names[mask])
 Z=X[mask].copy(); Z.index=names[mask].values
 pos=np.log(X[(X>0).all(axis=1)])
 f=np.exp(pos.sub(pos.mean(axis=1),axis=0).median());tot=X.sum()
 for col,(group,unit) in zip(X,g):
  vals.append(dict(study=D,source_unit=studyinfo,sample=col,arm=group,unit=unit,library_sum=tot[col],median_factor=f[col],**Z[col].to_dict()))
 print(D,X.shape,flush=True)
def soft(name):
 a=get(name).read_text().split('^SAMPLE = ')[1:]
 return [(s.splitlines()[0],re.search('!Sample_title = (.+)',s)[1].strip(),re.search('!Sample_description = Library name: (.+)',s)[1].strip().replace('.','-')) for s in a]
labels=soft('GSE305395_family.soft')
for age,id in [(52,'07587-ZY_gene_expected_count.csv.gz'),(26,'11413-CK_gene_expected_count.4v4.csv.gz'),(5,'12625-CK_gene_expected_count.csv.gz')]:
 x=pd.read_csv(get('GSE305395_'+id)).set_index('gene_id')
 m={c:t.split('-')[1] for _,t,c in labels if t.startswith(str(age)+'w')}
 assert set(m)==set(x.columns[3:])
 if age==52:ref=x.external_gene_name
 target(f'AR{age}',x[list(m)],[(re.sub(r'\d+$','',t) if not t.startswith('AR') else 'AR113Q',c) for c,t in m.items()],x.external_gene_name)
a=soft('GSE297069_family.soft');x=pd.read_csv(get('GSE297069_gene_expected_count.annot.txt.gz'),sep='\t').set_index('gene_id')
m={c:('drug' if 'ARD-1676' in t else 'vehicle',t.split(',')[0].strip()) for _,t,c in a}
assert set(m)==set(x.columns[3:])
target('human',x[list(m)],list(m.values()),x.external_gene_name.str.capitalize().replace({'Eda2r':'Eda2r'}),'human RSEM, symbols case-adjusted')
a=soft('GSE296707_family.soft');x=pd.read_csv(get('GSE296707_counts_master.csv.gz')).set_index('Geneid'); x.index=x.index.str.split('.').str[0]
for age in [15,26]:
 m={c:('SBMA' if 'SBMA' in t else 'muscle_rescue',c[:-2]) for _,t,c in a if t.startswith(str(age)+' ')}
 assert all(sorted(c[-1] for c in m if c[:-2]==key)==['e','p'] for _,key in m.values())
 target('BAC'+str(age),x[list(m)],list(m.values()),ref.reindex(x.index))
x=pd.read_excel(get('GSE216372_all_genes_all_samples_ARKO_vs_WT.xlsx')).set_index('GeneID')
X=x.iloc[:,:8];target('ARKO',X,[(c.split('_')[0],c) for c in X],x.Genename)
x=pd.read_excel(get('GSE217576_bulk_RNA-seq_DENVvsCTL.xlsx')).set_index('gene id')
X=x.iloc[:,:6];target('DN14',X,[(c[:-1],c) for c in X],x['gene name'],'workbook abundances: ratio only')
x=pd.read_excel(get('unload.xlsx'),sheet_name='Raw data').set_index('gene_id')
mm=pd.DataFrame({'!Sample_title': ['41_S36', '46_S26', '38_S32', '37_S30', '42_S38', '43_S40', '39_S34', '53_S39', '49_S31', '52_S37', '48_S29', '51_S35', '54_S41', '55_S27', '50_S33'], 'time point': ['0h', '0h', '0h', '0h', '0h', '0h', '0h', '168h', '168h', '168h', '168h', '168h', '168h', '168h', '168h']})
X=x[mm['!Sample_title']];target('unload',X,[(t,c) for c,t in zip(X,mm['time point'])],x['gene_name'])
x=pd.read_csv(get('sra.gene_sums.SRP196460.M023.gz'),sep='\t',comment='#',index_col=0)
mp={}
for l in gzip.open(get('mouse.gene_sums.M023.gtf.gz'),'rt'):
 if 'gene_name "' in l:mp[re.search('gene_id "([^"]+)"',l)[1]]=re.search('gene_name "([^"]+)"',l)[1]
md=pd.read_csv(get('sra.sra.SRP196460.MD.gz'),sep='\t').set_index('external_id').library_name
target('DNtime',x,[(md[c].rsplit('-',1)[0],md[c].split('-',1)[1]) for c in x],pd.Series(mp).reindex(x.index),'recount3 coverage')
x=pd.read_excel(io.BytesIO(gzip.open(get('GSE217928_counts_RPMs_RPKMs.xls.gz'),'rb').read()),sheet_name='read.counts',engine='xlrd').set_index('EnsemblGeneID')
with gzip.open(get('GSE217928_series_matrix.txt.gz'),'rt') as f:
 d={r[0]:r[1:] for r in csv.reader(f,delimiter='\t') if r and r[0] in ('!Sample_description','!Sample_title')}
gr={c:re.search(r'\((TA|EDL)\), (DEN|sham)',t).groups() for c,t in zip(d['!Sample_description'],d['!Sample_title'])}
for region in ['TA','EDL']:
 X=x[[c for c in gr if gr[c][0]==region]];target('DN21'+region,X,[(gr[c][1],c) for c in X],x.GeneName)
write(pd.DataFrame(vals),'gene_data')
panel=pd.read_excel(get('supporting_data.xlsx'),sheet_name='Fig4',header=1)
blood=set(panel[panel.Study=='NIH'].Protein.str.capitalize())
assert len(blood)==40
cl=pd.read_excel(get('kt3.xlsx'),sheet_name=None)
mx=pd.concat([t[['cluster','gene','pct.1','pct.2','avg_log2FC']].dropna(subset=['gene']) for k,t in cl.items() if k!='Top25ClusterMarkers'],ignore_index=True)
write(mx[mx.gene.isin(set(genes)|blood)],'markers')
write(pd.read_excel(get('kt2.xlsx')),'nucleus_proportions')
write(pd.read_excel(get('kt1.xlsx')),'nucleus_published')
models=[]
for f,contrasts in [('jci.insight.203215.sdt4.xlsx',['AR52','ASO52']),('kt6.xlsx',['AR26','AR5']),('kt7.xlsx',['SCA1','R6'])]:
 w=op.load_workbook(get(f),read_only=True,data_only=True)
 for sheet,tag in zip(w,contrasts):
  t=sheet.values;cols=next(t);a=pd.DataFrame(t,columns=cols)
  a=a.loc[a.gene.isin(set(genes)|blood),['gene','baseMean','log2FoldChange','lfcSE','pvalue','padj','diffexpressed']].copy()
  assert a.gene.is_unique
  a['contrast']=tag;a['sheet']=sheet.title;models.append(a)
write(pd.concat(models),'source_models')
for n in ['sn_raw.tar','sn_features.gz','geoquick.txt','s1p.pdf','supporting_data.xlsx']:get(n)
write(pd.DataFrame([dict(filename=k,sha256=hashlib.sha256(v.read_bytes()).hexdigest(),bytes=v.stat().st_size) for k,v in read.items()]),'source_hashes')
