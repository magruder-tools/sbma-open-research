"""M07. Hypothetical latent mass sensitivity under exact sample orthogonality."""
from pathlib import Path
import sys,csv
from serum_certificate import D,UNIT,sub,mul,sq,inputs,scale
def test(source,lam,q,h,num,den):
 # Replace ALST by a latent standardized M. corr(M,V) = corr(ALST,V)/sqrt(lambda).
 # q denotes the observed ALST-cystatin correlation. w = serum Cr-cystatin correlation.
 t,r,a,b,f,g,c=source
 weight=scale(lam)
 rem=sub(weight,sq(q))
 if rem[1]<=0:return 'infeasible'
 def projection(x,y):
  z=sub(mul(lam,y),mul(q,x))
  d=sub(mul(sub(weight,sq(x)),rem),sq(z))
  return z,d
 hc,dc=projection(t,h)
 if dc[1]<=0:return 'infeasible'
 cy,dy=projection(a,b)
 if dy[1]<=0:return 'infeasible'
 n=sub(mul(sub(mul(lam,r),mul(t,a)),rem),mul(hc,cy))
 if n[0]>0 and (n[0]*den)**2>num*num*dc[1]*dy[1]:return 'certified'
 cc,dg=projection(g,c)
 if dg[1]<=0:return 'infeasible'
 nk=sub(mul(sub(mul(lam,f),mul(t,g)),rem),mul(hc,cc))
 if sq(nk)[0]>dc[1]*dg[1]:return 'infeasible'
 return None
def prove(start=33,num=230,den=1000,limit=200000):
 source=inputs()
 lam0=D*start//100
 stack=[(((lam0,D),(-D,D),(-D,D)),0)]
 result={'certified':0,'infeasible':0,'unknown':0}
 visits,maximum,volume=0,0,0
 while stack:
  box,depth=stack.pop()
  visits+=1;maximum=max(maximum,depth)
  outcome=test(source,*box,num,den)
  widths=[v-u for u,v in box]
  if outcome is None:
   dim=widths.index(max(widths));lo,hi=box[dim];mid=(lo+hi)//2
   if mid==lo or visits>limit:outcome='unknown'
   else:
    for pair in [(lo,mid),(mid,hi)]:
     stack.append((box[:dim]+(pair,)+box[dim+1:],depth+1))
    continue
  result[outcome]+=1
  volume+=widths[0]*widths[1]*widths[2]
 assert volume==(D-lam0)*(2*D)**2
 return dict(lambda_start=start/100,numerator=num,denominator=den,boxes=visits,max_depth=maximum,**result)
def main(folder,dest):
 rows=[prove(start=80),prove(start=33)]
 assert all(r['unknown']==0 for r in rows),rows
 with (dest/'serum_reliability.csv').open('w') as fp:
  out=csv.DictWriter(fp,fieldnames=rows[0].keys(),lineterminator='\n');out.writeheader();out.writerows(rows)
if __name__=='__main__':main(Path(sys.argv[1]),Path(sys.argv[2]))
