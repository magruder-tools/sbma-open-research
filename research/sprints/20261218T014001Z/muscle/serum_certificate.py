"""M07. An independent exact integer certificate on the two missing raw correlations.
No floating-point arithmetic enters the proof. The only reported outcome rows needed
are modified QMG and grip. Correlations with modified QMG are sign reversed here.
"""
from pathlib import Path
import csv,sys
D=10_000_000
UNIT=D*D
def uncertain(x):return (x*10000-5000,x*10000+5000)
def mul(a,b):
 x,y=a;u,v=b
 pairs=(x*u,x*v,y*u,y*v)
 return min(pairs),max(pairs)
def sq(a):
 x,y=a
 return (0 if x<=0<=y else min(x*x,y*y)),max(x*x,y*y)
def sub(a,b):return (a[0]-b[1],a[1]-b[0])
def scale(a):return (D*a[0],D*a[1])
def one_minus_square(a):return sub((UNIT,UNIT),sq(a))
def inputs():
 with (Path(__file__).resolve().parent/'serum_pairs.csv').open() as f:
  src={(x['measure'],x['outcome']):x['r'] for x in csv.DictReader(f)}
 def reported(x,y):
  return int(src[(x,y)].replace('.',''))
 tx=reported('Creatinine','ALST')
 r,a,b=[-reported(x,'modified_QMG') for x in ['Creatinine','ALST','CysC']]
 f,g,c=[reported(x,'Grip') for x in ['Creatinine','ALST','CysC']]
 assert (tx,r,a,b,f,g,c)==(424,499,226,109,525,583,63)
 return tuple(map(uncertain,(tx,r,a,b,f,g,c)))
def certify(source,q,h,num,den):
 # q = Cor(ALST, CysC), h = Cor(Creatinine, CysC)
 t,r,a,b,f,g,c=source
 rem=one_minus_square(q)
 def projected(x,y):
  # y - q*x where y=Cor(variable,CysC), x=Cor(variable,ALST)
  z=sub(scale(y),mul(q,x))
  d=sub(mul(one_minus_square(x),rem),sq(z))
  return z,d
 hc,dc=projected(t,h)
 if dc[1]<0:return 'Cr_infeasible'
 cy,dy=projected(a,b)
 if dy[1]<0:return 'QMG_infeasible'
 n=sub(mul(sub(scale(r),mul(t,a)),rem),mul(hc,cy))
 if n[0]>0 and n[0]**2*den**2>num**2*dc[1]*dy[1]:return 'certified'
 cc,dg=projected(g,c)
 if dg[1]<0:return 'grip_infeasible'
 nk=sub(mul(sub(scale(f),mul(t,g)),rem),mul(hc,cc))
 if sq(nk)[0]>dc[1]*dg[1]:return 'joint_infeasible'
 return None
def proof(num=233,den=1000,limit=100000):
 source=inputs()
 bins=[((-D,D),(-D,D),0)]
 counts={x:0 for x in ['certified','Cr_infeasible','QMG_infeasible','grip_infeasible','joint_infeasible','unresolved']}
 seen,max_depth,area=0,0,0
 while bins:
  q,h,depth=bins.pop()
  max_depth=max(depth,max_depth)
  why=certify(source,q,h,num,den)
  seen+=1
  if why is None:
   if seen>limit or min(q[1]-q[0],h[1]-h[0])<2:
    why='unresolved'
   else:
    u=(q[0]+q[1])//2;v=(h[0]+h[1])//2
    bins.extend((x,y,depth+1) for x in [(q[0],u),(u,q[1])] for y in [(h[0],v),(v,h[1])])
    continue
  counts[why]+=1
  area+=(q[1]-q[0])*(h[1]-h[0])
 assert area==4*D**2
 return dict(min_numerator=num,denominator=den,boxes_tested=seen,max_depth=max_depth,**counts)
def main(folder,dest):
 row=proof()
 assert row['unresolved']==0,row
 with (dest/'serum_certificate.csv').open('w') as fp:
  out=csv.DictWriter(fp,fieldnames=row.keys(),lineterminator='\n');out.writeheader();out.writerow(row)
if __name__=='__main__':main(Path(sys.argv[1]),Path(sys.argv[2]))
