"""Comparison with adjacent periods over the same participants."""
from transition import *
def overlap(k,a,visits):
 # All entrants have week-24 data (complete initial population).
 return 98-sum(98-V[k,a,w]['n'] for w in visits if w>=48)
def bounds(k,w,n,mode):
 x,y=(V[k,a,w] for a in arms)
 if mode=='sum':
  r=[subset_mean(k,a,w,m) for a,m in zip(arms,n)]
  return span([u-v for u,v in product(*r)])
 # Rounded intervals for the group contrast itself. Add composition bounds.
 f=[x['change_AP']-.05,x['change_AP']+.05]
 for m,d,sign in zip(n,(x,y),(1,-1)):
  missed=d['n']-m
  v=[sign*missed/m*(d['change_m']+shift-q) for shift,q in product((-.05,.05),(d['lo'],d['hi']))]
  f[0]+=min(v);f[1]+=max(v)
 return f
def check():
 for k in metrics:
  for label,W,C in [('previous',(24,48,72),(-1,2,-1)),('next',(48,72,96),(1,-2,1)),
                    ('both',(24,48,72,96),(-.5,1.5,-1.5,.5))]:
   n=[overlap(k,a,W) for a in arms]
   m=sum(c*md(k,w) for c,w in zip(C,W))
   row=[k,label,*n,m]
   for mode in ('sum','rounded'):
    sets=[bounds(k,w,n,mode) for w in W]
    row+=list(span([sum(a*b for a,b in zip(z,C)) for z in product(*sets)]))
   yield row
def serial():
 k='QOL';W=(24,48,72);C=(-1,2,-1)
 nt=[overlap(k,a,W) for a in arms]
 est=sum(c*md(k,w) for c,w in zip(C,W))
 lo,hi=list(check())[0][5:7]
 for rho in (0,.25,.50,.75,.90,.95,.99,None):
  var=0
  for n,a in zip(nt,arms):
   r=[V[k,a,w] for w in W]
   x=[d['change_sd']*c for d,c in zip(r,C)]
   if rho is None:
    var+=(sum(abs(c)*(d['change_sd']+.005)*sqrt((d['n']-1)/(n-1)) for c,d in zip(C,r)))**2/n
   else:var+=((1-rho)*sum(u*u for u in x)+rho*sum(x)**2)/n
  se=sqrt(var);h=t.ppf(.975,min(nt)-1)*se
  yield ['max' if rho is None else rho,est,se,est-h,est+h,lo-h,hi+h]
if __name__=='__main__':
 write('curvature','metric adjacent nA_min nP_min crude_difference sum_lower sum_upper printed_lower printed_upper',check())
 write('curvature_uncertainty','rho crude_difference se lo95 hi95 subset_outer_lo subset_outer_hi',serial())
