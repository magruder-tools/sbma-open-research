"""Supplementary Table 4 in Öijerstedt et al., ALS comparator only."""
from pathlib import Path
from zipfile import ZipFile
from lxml import etree
from itertools import combinations,permutations
import docx,numpy as np,pandas as pd
from scipy import stats
from acquire import get
from train import ot
from score import shift
def main(folder,dest):
 file=get('alssupp',folder)
 d=docx.Document(file)
 t=d.tables[3]
 rows=[[c.text.strip() for c in r.cells] for r in t.rows]
 with ZipFile(file) as z: root=etree.fromstring(z.read('word/document.xml'))
 ns={'w':'http://schemas.openxmlformats.org/wordprocessingml/2006/main'}
 table=root.xpath('//w:tbl',namespaces=ns)[3]
 alt=[[''.join(c.xpath('.//w:t/text()',namespaces=ns)).strip() for c in tr.xpath('w:tc',namespaces=ns)] for tr in table.xpath('w:tr',namespaces=ns)]
 assert rows==alt and rows[0][1:9]==['WT']*4+['SOD1']*4
 assert len(rows)==7 and rows[2][1:]==['n.d.']*8+['NA']
 checks=[];tissue={}
 for row in rows[1:]:
  if row[-1]=='NA':continue
  y,x=np.array(row[1:-1],float).reshape(2,4)
  tissue[row[0]]=(x,y)
  assert len(set(x)|set(y))==8
  # Enumerate exact two-sided rank-sum probabilities with ranks 1 through 8.
  p=stats.mannwhitneyu(x,y,alternative='two-sided',method='exact').pvalue
  order=np.argsort(np.argsort(np.r_[x,y]))+1
  null=[abs(sum(s)-18) for s in combinations(range(1,9),4)]
  assert abs(p-np.mean(np.asarray(null)>=abs(sum(order[:4])-18)))<1e-10
  a,b=np.log2(x),np.log2(y)
  checks.append(dict(metric=row[0],printed=row[-1],exact_p=p,mutant_larger_pairs=(x[:,None]>y).sum(),
       mutant_mean=x.mean(),wt_mean=y.mean(),ratio=x.mean()/y.mean(),
       median_ratio=np.median(x)/np.median(y),**shift(a,b),
       welch_log_p=stats.ttest_ind(a,b,equal_var=False).pvalue))
 out=pd.DataFrame(checks)
 ps=out.exact_p.values
 adj=stats.false_discovery_control(ps,method='bh')
 manual=[min(1,min(q*len(ps)/sum(ps<=q) for q in ps if q>=p)) for p in ps]
 assert np.allclose(adj,manual)
 out['exact_BH5']=adj
 out['equal_as_printed']=[round(p,len(raw.split('.')[1]))==float(raw) for p,raw in zip(adj,out.printed)]
 ot(dest/'als_mice.csv',out)
 gradients=[]
 for metric in ['cTnT','cTnI']:
  x,y=tissue['Biceps-'+metric];a,b=tissue['GA-'+metric]
  # No reliance on column matching. Allow every assignment within genotype.
  r=x/np.asarray(list(permutations(a)))
  s=y/np.asarray(list(permutations(b)))
  minimums=np.min(r,axis=1)[:,None]-np.max(s,axis=1)[None,:]
  diffs=np.log2(r).mean(axis=1)[:,None]-np.log2(s).mean(axis=1)[None,:]
  assert np.ptp(diffs)<1e-10
  gradients.append(dict(metric=metric,paired_assignments=minimums.size,
    complete_separations=(minimums>0).sum(),minimum_pair_gap=minimums.min(),
    log2_ratio_of_ratios=diffs.mean(),ratio_of_geometric_means=2**diffs.mean()))
 ot(dest/'als_gradient.csv',pd.DataFrame(gradients))
if __name__=='__main__':
 import sys
 main(Path(sys.argv[1]),Path(sys.argv[2]))
