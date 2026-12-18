"""Checks against the source authors' DESeq2 tables. Same specimens, independent calculations."""
import openpyxl as op,sys,pandas as pd
from pathlib import Path
from acquire import get
from train import ot
from score import EXTRA
def main(folder,dest):
 out=[];fs=pd.read_csv(dest/'features.csv')
 selected=set(EXTRA)|set(fs.symbol)
 summary=[]
 for k,contrasts in [('kub',['ar52','aso52']),('kur',['ar26','ar5']),('kx',['sca1','r62'])]:
  wb=op.load_workbook(get(k,folder),read_only=True,data_only=True)
  assert len(wb.worksheets)==len(contrasts)
  for ws,c in zip(wb.worksheets,contrasts):
   it=ws.values;cols=next(it)
   rows=[]
   for j,row in enumerate(it,2):
    if row[1] not in selected:continue
    d=dict(zip(cols,row))
    rows.append(dict(file=k,sheet=ws.title,row=j,contrast=c,**{q:d[q] for q in ['gene','baseMean','log2FoldChange','lfcSE','pvalue','padj']}))
   q=pd.DataFrame(rows)
   out.extend([r for r in rows if r['gene'] in EXTRA])
   for axis in ['A','N']:
    for ntop in [10,25,50]:
     sub=fs[(fs.axis==axis)&(fs['rank']<=ntop)]
     x=sub.merge(q.loc[~q.gene.duplicated(keep=False)],left_on='symbol',right_on='gene')
     d=x.groupby('sign').log2FoldChange
     summary.append(dict(contrast=c,axis=axis,ntop=ntop,mapped_up=d.count().loc[1],mapped_down=d.count().loc[-1],delta=d.mean().loc[1]-d.mean().loc[-1]))
  wb.close()
 ot(dest/'source_checks.csv',pd.DataFrame(out));ot(dest/'source_scores.csv',pd.DataFrame(summary))
if __name__=='__main__':main(Path(sys.argv[1]),Path(sys.argv[2]))
