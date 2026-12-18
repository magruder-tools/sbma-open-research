"""M03. Reconstruct aggregate correlations from a published nine-marker scatter plot. No row outputs."""
from pathlib import Path
from zipfile import ZipFile
import io,itertools,math,sys,hashlib
import numpy as np,pandas as pd
from scipy import ndimage as nd,stats
from PIL import Image
from train import ot
from acquire import get
def centers(folder,method):
 with ZipFile(get('hijikata',folder)) as w:
  image=Image.open(io.BytesIO(w.read('word/media/image3.png'))).convert('RGB')
 assert image.size==(399,492)
 rgb=np.asarray(image).astype(float)
 y,x=np.indices(rgb.shape[:2])
 area=(70<=x)&(x<390)&(y>90)&(y<333)
 r,g,b=rgb.transpose(2,0,1)
 channels=[255-rgb.mean(axis=2),b-r,r-b]
 masks=[(rgb.max(axis=2)-rgb.min(axis=2)<25),b-r>10,r-b>10]
 out=[]
 for j,(mass,gate) in enumerate(zip(channels,masks)):
  binary=area&gate&(mass > ([70,25,25][j] if method!='strict' else [120,48,65][j]))
  assignment,n=nd.label(binary,np.ones((3,3)))
  items=[]
  for ix,box in enumerate(nd.find_objects(assignment),1):
   m=assignment==ix
   height,width=[a.stop-a.start for a in box]
   if width>14 or height>22 or m.sum()<20:continue
   if j==0 and nd.binary_fill_holes(m).sum()-m.sum()<4:continue
   # The two adjacent blue dots are separated at their shared waist.
   if height>13:
    assert j==1 and 16<=height<=20
    cut=(box[0].start+box[0].stop)/2
    items.extend([m&(y<cut),m&(y>=cut)])
   else:items.append(m)
  assert len(items)==3 and all(22<m.sum()<96 for m in items),[(m.sum()) for m in items]
  for m in items:
   if method=='box':cx,cy=[(q[m].min()+q[m].max())/2 for q in [x,y]]
   elif method=='weighted':cx,cy=[np.average(q[m],weights=mass[m]) for q in [x,y]]
   else:cx,cy=x[m].mean(),y[m].mean()
   out.append([cx,-cy])
 return np.array(out)
def operators():
 eye=np.eye(9);met=np.kron(np.eye(3),np.full((3,3),1/3))
 return eye-np.full((9,9),1/9),eye-met,met-np.full((9,9),1/9)
def permutations():
 return np.array([sum(p,()) for p in itertools.product(*[list(itertools.permutations(range(start,start+3))) for start in [0,3,6]])])
def perturb(t):
 x,y=t.T;mean,within,other=operators()
 runs=permutations()
 xt,yt=mean@x,mean@y
 xw,yw=within@x,within@y
 xx=xw@xw;yy=yw@yw
 tt=xt@yt;num=xw@yw;den=math.sqrt(xx*yy)
 inside=yw[runs]@xw
 p=(abs(inside)>=abs(num)-1e-8).mean()
 rr=stats.pearsonr(x,y)
 a,b=np.linalg.lstsq(np.c_[np.eye(3).repeat(3,axis=0),x],y,rcond=None)[:2]
 assert np.isclose(a[-1],num/xx)
 assert np.isclose(num/den,np.corrcoef(xw,yw)[0,1])
 assert np.isclose(tt,num+x@other@y)
 assert np.isclose(rr.statistic,xt@yt/math.sqrt((xt@xt)*(yt@yt)))
 assert np.isclose(p,(np.abs(y[runs]@xw)>=abs(y@xw)-1e-8).mean())
 omit=[];blocks=[];solo=[]
 for g in range(3):
  idx=(np.arange(9)//3)==g
  v=t[idx]
  c=v-v.mean(axis=0)
  solo.append(np.corrcoef(c.T)[0,1])
  blocks.append(np.corrcoef(xw[~idx],yw[~idx])[0,1])
  for i in np.flatnonzero(idx):
   z=t.copy()
   z[i]=np.mean(t[idx&(np.arange(9)!=i)],axis=0)
   omit.append(np.corrcoef((within@z).T)[0,1])
 return dict(n=len(x),r_all=rr.statistic,p_pearson=rr.pvalue,r_rounded_paper=.776,p_rounded_paper=.014,
      between_share=(x@other@y)/tt,within_share=num/tt,r_within=num/den,perm_extreme=round(p*len(runs)),allocations=len(runs),
      p_within=p,r_range_omit_one_low=min(omit),r_range_omit_one_high=max(omit),
      r_range_omit_diagnosis_low=min(blocks),r_range_omit_diagnosis_high=max(blocks),
      r_in_control=solo[0],r_in_ALS=solo[1],r_in_SBMA=solo[2])
def main(folder,dest):
 rows=[]
 for method in ['weighted','centroid','box','strict']:
  t=centers(folder,method)
  rows.append(dict(method=method,**perturb(t)))
 ot(dest/'hijikata_correlation.csv',pd.DataFrame(rows))
if __name__=='__main__':main(Path(sys.argv[1]),Path(sys.argv[2]))
