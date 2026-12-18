"""M04. Count vector symbols and verify aggregates. No participant data are emitted."""
from pathlib import Path
import sys,collections,itertools
import numpy as np,pandas as pd,pymupdf,pdfplumber,docx
from lxml import etree
from zipfile import ZipFile
from train import ot
from acquire import get
LABELS=['TNNC1','TNNC2','TNNI1','TNNI2','TNNI3','TNNI3K','TNNT1','TNNT2','TNNT3']
def graphics(file):
 with pymupdf.open(file) as pdf:
  page=pdf[5]
  assert 'FIGURE 3' in page.get_text()
  ds=page.get_drawings()
 assert len(ds)==522
 with pdfplumber.open(file) as pdf:
  page=pdf.pages[5]
  rings=[c for c in page.curves if c['top']>490 and len(c['pts'])==5 and 1.2<c['width']<1.4]
  # Exclude the repeated vertex at the end of each closed curve.
  pts=np.array([np.array(c['pts'][:4]).mean(axis=0) for c in rings])
 out=[]
 for panel,start,bar,ticks in [('A',454,439,451),('B',496,481,493)]:
  ys=np.array(sorted(item[1].y for item in ds[ticks]['items']))
  assert len(ys)==4
  tick=np.polyfit(ys,[8.,4.,0.,-4.],1)
  assert np.abs(np.polyval(tick,ys)-[8.,4.,0.,-4.]).max()<.002
  for j,label in enumerate(LABELS):
   r=ds[bar+j]['rect'];ctr=(r.x0+r.x1)/2
   val=np.polyval(tick,[r.y0,r.y1]);height=val[np.argmax(abs(val))]
   assert min(abs(val))<.005
   err=ds[start+3*j-1]['rect'].height*abs(tick[0])*.5
   items=ds[start+3*j]['items']
   assert set(a[0] for a in items)=={'c'} and len(items)%4==0
   circles=np.array([[[p.x,p.y] for p in item[1:]] for item in items]).reshape(-1,4,4,2)
   assert np.max(abs(circles[:,:,3,:]-np.roll(circles[:,:,0,:],-1,axis=1)))<.005
   dims=np.ptp(circles[:,:,0,:],axis=1)
   assert dims.min()>1.2 and dims.max()<1.4
   centers=circles.mean(axis=(1,2))
   ys1=np.polyval(tick,centers[:,1]);c2=pts[np.abs(pts[:,0]-ctr)<6.5]
   assert len(centers)==len(c2)
   assert np.max(np.abs(np.sort(centers[:,1])-np.sort(c2[:,1])))<.01
   sub={}
   if panel=='A':
    # Stress-test arbitrary removal of up to seven points. Exhaustive
    # enumeration and order statistics should yield identical extrema.
    q=np.array(list(itertools.combinations(ys1,9))).mean(axis=1)
    sub=dict(lowest_mean9=np.sort(ys1)[:9].mean(),highest_mean9=np.sort(ys1)[-9:].mean())
    assert np.allclose([q.min(),q.max()],list(sub.values()),atol=1e-8,rtol=0)
   out.append(dict(**sub,panel=panel,isoform=label,circles=len(centers),independent_count=len(c2),
       distinct_centers=len(np.unique(np.round(centers,3),axis=0)),bar_log2=height,
       average_of_points=np.mean(ys1),half_whisker=err,sd_of_points=np.std(ys1,ddof=1),
       mean_error=abs(height-np.mean(ys1)),sd_error=abs(err-np.std(ys1,ddof=1))))
 g=pd.DataFrame(out);assert g.circles.sum()==len(rings) and g.mean_error.max()<.01 and g.sd_error.max()<.01
 return g
def age(file):
 t=docx.Document(file).tables[0]
 grid=[[c.text.strip() for c in r.cells] for r in t.rows]
 assert len(grid)==14 and grid[0][5]=='Age' and grid[0][3]=='Gene'
 # Compare above values with raw OpenXML extraction. Output is aggregate only.
 with ZipFile(file) as z:
  root=etree.fromstring(z.read('word/document.xml'))
 ns={'w':'http://schemas.openxmlformats.org/wordprocessingml/2006/main'}
 table=root.xpath('//w:tbl',namespaces=ns)[0]
 alt=[[''.join(c.xpath('.//w:t/text()',namespaces=ns)).strip() for c in tr.xpath('w:tc',namespaces=ns)] for tr in table.xpath('w:tr',namespaces=ns)]
 assert grid==alt
 assert set(r[1] for r in grid[1:])=={'M'}
 assert set(r[3] for r in grid[1:])=={'AR',''}
 cases=[r for r in grid[1:] if r[3]=='AR']
 refs=[r for r in grid[1:] if r[3]=='']
 assert len(cases)==9 and len(refs)==4 and all(row[4].isdigit() for row in cases)
 rows=[];quant=[]
 for site in ['any','vastus lateralis']:
  x,y=[np.array([int(r[5]) for r in vals if site=='any' or r[2]==site]) for vals in (cases,refs)]
  rows.append(dict(site=site,n_case=len(x),n_control=len(y),mean_case=x.mean(),mean_control=y.mean(),
      median_case=np.median(x),median_control=np.median(y),sd_case=x.std(ddof=1),sd_control=y.std(ddof=1),
      age_difference=x.mean()-y.mean(),older_case_pairs=(x[:,None]>y).sum(),n_pairs=len(x)*len(y),
      cases_in_control_span=np.sum((x>=y.min())&(x<=y.max()))))
  if site=='any':
   for var,v in [('case_age',x),('reference_age',y),('case_CAG',[int(r[4]) for r in cases])]:
    for method in ['linear','weibull','hazen','median_unbiased','averaged_inverted_cdf']:
     a,b,c=np.quantile(v,[.25,.5,.75],method=method)
     quant.append(dict(quantity=var,method=method,q1=a,median=b,q3=c))
 counts=pd.DataFrame([dict(group=k,**collections.Counter(r[2] for r in grp)) for k,grp in [('case',cases),('control',refs)]]).fillna(0)
 return pd.DataFrame(rows),pd.DataFrame(quant),counts
def main(folder,dest):
 g=graphics(get('ctntpdf',folder));ot(dest/'figure3.csv',g)
 a,b,c=age(get('forouhan',folder))
 ot(dest/'biopsy_age.csv',a);ot(dest/'biopsy_quantiles.csv',b);ot(dest/'biopsy_sites.csv',c)
if __name__=='__main__':main(Path(sys.argv[1]),Path(sys.argv[2]))
