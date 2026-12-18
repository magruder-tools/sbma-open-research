"""M06. Compare reported effect signs directly from the two supplementary workbooks."""
import csv,sys
from pathlib import Path
from zipfile import ZipFile
from xml.etree import ElementTree as E
import openpyxl,numpy as np,pandas as pd
from scipy.stats import spearmanr
from acquire import get
from train import ot
from check_rescue import rows
def by_xml(file,idx):
 with ZipFile(file) as z:
  strings=[''.join(item.itertext()) for item in E.fromstring(z.read('xl/sharedStrings.xml'))]
  d={}
  for j,q in rows(z,idx,strings):
   if j==1:
    col=next(k for k,v in q.items() if v in ('ensembl','ensembl_gene_id'))
    sig=next(k for k,v in q.items() if v=='log2FoldChange')
    continue
   if col in q:
    assert q[col] not in d
    d[q[col]]=float(q[sig])
  return d
def calc(folder,dest,panel):
 f=get('amirdata',folder);g=get('march',folder)
 a=pd.read_excel(f,sheet_name=2).set_index('ensembl_gene_id')
 rescued=pd.read_excel(f,sheet_name=3).set_index('ensembl_gene_id')
 panel=panel[panel.model.eq('both')&panel['rank'].le(50)].set_index('symbol')
 assert len(panel)==100
 raw=by_xml(f,3);assert len(raw)==len(a)
 assert all(np.isclose(raw[k],x) for k,x in a.log2FoldChange.items())
 out=[]
 for age in [1,2]:
  b=pd.read_excel(g,sheet_name=f'DEGs {age}M').set_index('ensembl')
  alt=by_xml(g,6+age)
  assert len(alt)==len(b) and all(np.isclose(alt[k],x) for k,x in b.log2FoldChange.items())
  common=b.index.intersection(a.index)
  for tag,k in [('all',common),('q05_both',common[b.loc[common].padj.le(.05).values & a.loc[common].padj.le(.05).values]),('symbol_match',common[a.loc[common].Symbol.values==b.loc[common].symbol.values])]:
   x=b.loc[k].log2FoldChange.values;y=a.loc[k].log2FoldChange.values
   agree=np.sign(x)==np.sign(y)
   assert int(agree.sum())==sum(int(alt[i]*raw[i]>0) for i in k)
   out.append(dict(age_month=age,subset=tag,source_march=len(b),source_treated=len(a),shared=len(k),
     same_up=((x>0)&(y>0)).sum(),same_down=((x<0)&(y<0)).sum(),opposite=(~agree).sum(),same_fraction=agree.mean(),
     rho=spearmanr(x,y).statistic,match_symbol=(a.loc[k].Symbol.values==b.loc[k].symbol.values).sum(),
     classified_rescued=k.isin(rescued.index).sum(),same_rescued=(agree&k.isin(rescued.index)).sum()))
 ot(dest/'workbook_overlap.csv',pd.DataFrame(out))
 panel=panel.join(a.set_index('Symbol')[['log2FoldChange']],how='left')
 panel['rescued']=panel.index.isin(rescued.Symbol)
 sums=[]
 for sign,t in panel.groupby('sign'):
  sums.append(dict(sign=sign,panel_genes=len(t),reported_treatment=t.log2FoldChange.count(),
       in_rescue=t.rescued.sum(),same_treatment=(np.sign(t.log2FoldChange)==sign).sum(),
       same_and_rescued=((np.sign(t.log2FoldChange)==sign)&t.rescued).sum()))
 ot(dest/'workbook_panel.csv',pd.DataFrame(sums))
if __name__=='__main__':
 dst=Path(sys.argv[2]);dst.mkdir(exist_ok=True,parents=True)
 calc(Path(sys.argv[1]),dst,pd.read_csv(Path(__file__).resolve().parent/'results'/'transfer_features.csv'))
