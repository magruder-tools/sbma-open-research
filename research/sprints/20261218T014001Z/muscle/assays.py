"""Check mouse qPCR summaries against bulk RNA on the published actin scale."""
import gzip,io,sys
from pathlib import Path
from zipfile import ZipFile
import numpy as np,pandas as pd,openpyxl,pymupdf
from acquire import get
from train import ot,mapping
from matrices import ens
from assignment import read
def actin(folder):
 # Determine the gene represented by the mouse Actin row without emitting sequences.
 with pymupdf.open(get('source1',folder)) as pdf:
  v=' '.join(pdf[19].get_text().split())
 b=v.split('Actin ')[1].split(' AR ')[0];first,last,other=b.split()[:3]
 first+=last;other=other.translate(str.maketrans('ATCG','TAGC'))[::-1]
 genes={}
 with gzip.open(get('refgene',folder),'rt') as f:
  for line in f:
   fields=line.split('\t')
   if fields[12] in {'Acta1','Actb','Actc1','Actg1','Acta2','Actg2','Actbl2'}:genes[fields[1]]=fields[12]
 seqs={}
 with gzip.open(get('mrna',folder),'rt') as f:
  for line in f:
   if line.startswith('>'):key=line.split()[0][1:]
   elif key in genes:seqs[key]=seqs.get(key,'')+line.strip().upper()
 assert set(genes[k] for k,s in seqs.items() if first in s and other in s)=={'Actb'}
def main(folder,dest):
 actin(folder)
 x,y=read(folder);sym=ens(x,mapping(folder))
 wt=np.arange(4);dis=np.arange(4,7);treat=np.arange(7,12)
 with ZipFile(get('source6',folder)) as z:
  filename=next(k for k in z.namelist() if k.lower().startswith('source data') and k.endswith('xlsx'))
  w=openpyxl.load_workbook(io.BytesIO(z.read(filename)),data_only=True,read_only=True)
 def nums(fig,idx,s,e):
  row=next(w[f'FIGURE {fig}'].iter_rows(min_row=idx,max_row=idx,values_only=True))
  return np.array([float(v) for v in row[s-1:e] if v is not None])
 def row(m,name):
  values=m[sym==name].values;assert values.shape==(1,12)
  return values[0,:]
 out=[]
 def one(fig,gene,start,end,r1,r2,condition):
  a,b=nums(fig,r1,start,end),nums(fig,r2,start,end)
  assert a.min()>0 and b.min()>0
  num,den=(treat,dis) if condition=='treated_disease' else (dis,wt)
  def ratio(v):return np.log2(v[num].mean()/v[den].mean())
  def contrast(v):return v[num].mean()-v[den].mean()
  v=row(x,gene);actb=row(x,'Actb')
  out.append(dict(figure=fig,gene=gene,contrast=condition,sheet_rows=f'{r1}/{r2}',n1=len(a),n0=len(b),
       qPCR_numerator=a.mean(),qPCR_denominator=b.mean(),qPCR_log2=np.log2(a.mean()/b.mean()),
       RNA_actb_log2=ratio((v+.5)/(actb+.5)),RNA_actb_log_mean=contrast(np.log2((v+.5)/(actb+.5))),
       RNA_cpm=ratio((v+.5)/x.sum().values),RNA_median_ratio=ratio(row(y,gene)+.5),
       actb_median_ratio=ratio(row(y,'Actb')+.5)))
 one(1,'Kdm1a',2,5,27,26,'disease_WT');one(1,'Prmt6',8,11,27,26,'disease_WT')
 one(6,'Kdm1a',4,11,111,110,'treated_disease');one(6,'Prmt6',4,11,106,105,'treated_disease')
 for gene,r in [('Musk',194),('Myog',200),('Ncam1',206)]:
  one(8,gene,3,11,r+1,r,'disease_WT');one(8,gene,3,11,r+2,r+1,'treated_disease')
 ot(dest/'assay_check.csv',pd.DataFrame(out))
if __name__=='__main__':main(Path(sys.argv[1]),Path(sys.argv[2]))
