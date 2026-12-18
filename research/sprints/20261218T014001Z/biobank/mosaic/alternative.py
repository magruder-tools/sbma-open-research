from check import *
def probe(n,G):
 a,b,c=(invert(p,n-2) for p in (P_XM,*UK['onset']))
 aa=G*b/c
 bb=a*c/G
 cc=G*b/a
 result=[]
 for k,(old,proposed,y,z) in enumerate([(a,aa,b,c),(b,bb,a,c),(c,cc,a,b)]):
  if not (proposed<1 and 1+2*proposed*y*z-proposed**2-y*y-z*z>0):
   result.append((None,)*3);continue
  result.append((proposed,proposed-old,tail(proposed,n-2)))
 return result
if __name__=='__main__':
 for n in [15,20,25,30,35,37,39]:
  print(n,'a or b or c')
  print([[(round(v,6) if v is not None else None) for v in t] for t in probe(n,.371877)])
