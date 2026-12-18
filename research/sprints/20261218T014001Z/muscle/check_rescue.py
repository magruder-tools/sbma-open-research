"""Independent OpenXML reconstruction and source row locators for M05b."""
import csv,sys
from zipfile import ZipFile
from pathlib import Path
from xml.etree import ElementTree as et
from acquire import get
def rows(z,i,strings):
 ns='{http://schemas.openxmlformats.org/spreadsheetml/2006/main}'
 for _,node in et.iterparse(z.open('xl/worksheets/sheet%d.xml'%i)):
  if node.tag!=ns+'row':continue
  out={}
  for cell in node:
   val=cell.find(ns+'v')
   if val is None:continue
   raw=val.text
   out[cell.get('r')[0]]=strings[int(raw)] if cell.get('t')=='s' else raw
  yield int(node.get('r')),out
  node.clear()
def run(folder,dest):
 sheets=[]
 with ZipFile(get('amirdata',folder)) as z:
  strings=[''.join(item.itertext()) for item in et.fromstring(z.read('xl/sharedStrings.xml'))]
  for i in [1,2,3,4]:
   frame={}
   for j,q in rows(z,i,strings):
    if j==1:
     assert q['D']=='ensembl_gene_id'
     if i!=4:
      fc=next(k for k,v in q.items() if v=='log2FoldChange')
      p=next(k for k,v in q.items() if v=='padj')
     continue
    if 'D' not in q:continue
    key=q['D']
    assert key not in frame
    if i==4:frame[key]=(q['E'],j)
    elif abs(float(q[fc]))>2 and float(q[p])<.01:frame[key]=(float(q[fc]),j)
   sheets.append(frame)
 a,b,c,s=sheets
 obs={g for g in set(a)&set(c) if a[g][0]*c[g][0]<0}
 assert obs==set(s)
 partial=obs&set(b)
 total=obs-set(b)
 published={g for g in s if s[g][0]=='Totally rescued'}
 with (dest/'rescue_discrepancy.csv').open() as f:reported={r['gene_id'] for r in csv.DictReader(f)}
 assert published^total==reported
 assert not total-published
 assert all(a[g][0]*b[g][0]<0 for g in reported)
 with (dest/'rescue_rows.csv').open('w') as f:
  writer=csv.writer(f,lineterminator='\n')
  writer.writerow(['gene_id','sheet1_row','sheet2_row','sheet3_row','sheet4_row'])
  for g in sorted(reported):writer.writerow([g]+[q[g][1] for q in sheets])
 print('source sheets, partial, total, overcrossing',*[len(q) for q in sheets],len(partial),len(total),len(reported),flush=True)
if __name__=='__main__':run(Path(sys.argv[1]),Path(sys.argv[2]))
