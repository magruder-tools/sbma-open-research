"""Group alignment to a published 3+3 mouse RNA figure. Produces only summary fit statistics."""
from subprocess import check_output
from io import BytesIO
from PIL import Image
from pathlib import Path
import pandas as pd,numpy as np,itertools as it
from scipy.stats import rankdata
import sys
def rows():
 def itms(name,l):return [name+str(i) for i in l]
 a=itms("Ndufa",[1,2,3,4,"4l2",*range(5,14)])+itms("Ndufaf",range(1,5))+itms("Ndufb",[10,11,*range(2,10)])+itms("Ndufc",[1,2])+itms("Ndufs",range(1,9))+itms("Ndufv",[1,2,3])
 b=itms("Sdh","abcd")+['Cyc1','Uqcrfs1']+itms('Uqcr',['c1','c2','h','b','q',10,11])+itms("Cox",['4i1','5a','5b','6a1','6b1','7a2l','7b','7c','8a'])+itms('Coq',['10b',2,3,5,6,7,9])+itms('Cox',[11,15,16,17,18])+itms('Atp5',['a1','b','c1','d','e','o','g1','g2','g3','h','j','j2','l','k'])
 c='Acaa2 Acacb Acadl Acads Acadsb Acly Acox1 Acsbg1 Acsl6 Cd36 Decr1 Ech1 Echdc1 Echs1 Eci1 Fasn Hadha Hadhb Pcx Scd1'.split()
 assert list(map(len,(a,b,c)))==[41,48,20]
 return [a,b,c]
def fit(m,C):
 # Sum centered pair products over genes and libraries after centering each gene.
 def normalize(X):
  t=X-X.mean(axis=1,keepdims=True)
  return t/np.linalg.norm(t)
 d=normalize(m).T @ normalize(C)
 perms=np.array(list(it.permutations(range(6))))
 q=d[np.arange(6),perms].sum(1)
 return q,perms
def main(folder):
 source=pd.read_csv('GSE230546_S22186_read_counts.txt.gz',sep='\t',index_col=0,na_filter=False)
 source=source[~source.index.duplicated(keep=False)]
 Y=source.values.astype(float)
 sub=Y[Y.min(1)>0]
 sf=np.exp(np.median(np.log(sub)-np.log(sub).mean(1)[:,None],axis=0))
 pid=next(Path('.').glob('41467_2024_47846_MOESM2_ESM.pdf'))
 buf=check_output(['pdftoppm','-f','9','-l','9','-r','300','-x','295','-y','315','-W','1400','-H','1560','-singlefile','-png',str(pid)])
 img=np.array(Image.open(BytesIO(buf)).convert('RGB')).astype(float)
 results=[]
 for dx,dy in [(0,0),(4,4),(-4,-4)]:
  profiles=[]
  for genes,x0 in zip(rows(),[50,467,1090]):
   label=[];rr=[]
   for i,g in enumerate(genes):
    if g not in source.index: continue
    y=round(194+28.05*i)+dy
    def color(x):
     c=img[y-2:y+3,x-2:x+3].mean(axis=(0,1))
     return (c[0]-c[-1])/255
    rr.append([color(round(x0+j*28.05)+dx) for j in range(6)])
    label.append(g)
   profiles.append((source.loc[label].values,np.asarray(rr)))
  for norm,f in [('median_ratio',sf),('total',Y.sum(0)/Y.sum(0).mean()),('none',np.ones(6))]:
   for transform in ['log','rank']:
    panels=[]
    for A,B in profiles:
     E=np.log2(A/f+0.5)
     if transform=='rank':
      E=rankdata(E,axis=1)
      B=rankdata(B,axis=1)
     q,P=fit(E,B)
     panels.append((q,P,len(E)))
    best=panels[0][0].argmax()
    for name,(q,P,n) in zip(['I','other_respiratory','lipid'],panels):
     # P[i,k] is the plotted column assigned to count column k.
     arm=np.sum((P<3)[:,:3],axis=1)==3
     groups={tuple(sorted(np.flatnonzero(p<3))):None for p in P}
     maxima=sorted([(q[[tuple(sorted(np.flatnonzero(p<3)))==k for p in P]].max(),k) for k in groups],reverse=True)
     results.append(dict(section=name,genes=n,offset=dx,normalization=norm,transform=transform,
       order_from_I='-'.join(map(str,P[best]+1)),order_here='-'.join(map(str,P[np.argmax(q)]+1)),
       score_of_I_order=q[best],rank_of_I_order=1+(q>q[best]).sum(),
       score_best=q.max(),best_other_group_score=q[~arm].max(),
       rank_of_first_three_as_controls=1+sum(t[0]>q[arm].max() for t in maxima)))
 r=pd.DataFrame(results)
 print(r.head(6).to_string(index=False));print(r.groupby(['section','order_here','rank_of_first_three_as_controls']).size())
 r.to_csv(folder/'alignment.csv',index=False,float_format='%.9g')
if __name__=='__main__':main(Path(sys.argv[1]))
