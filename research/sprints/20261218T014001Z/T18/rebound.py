"""Test whether an absolute rise and an increased arm gap coexist."""
from contrast import *
T=dict(read("active"))
comparisons=[(A,12,24,None),(A,36,48,None),(B,24,48,None),(B,24,48,42)]
def diff(s,w,u,db,total):
 c={w:-1,u:1}
 n,m,lo,hi,se=combine(s,c,'level',db,total)
 _,a,b,d,t=combine(s,c,'delta',db,total)
 # On the common set the level change is identical to the difference in changes.
 best=(n,m,max(lo,b),min(hi,d),min(se,t))
 assert best[2]<=best[3]
 median=db[s,u]['level_median']-db[s,w]['level_median']
 return best,[a,median]
def interval():
 for s,w,u,total in comparisons:
  tv,tq=diff(s,w,u,T,total)
  pv,pq=diff(s,w,u,R,None)
  gap=(min(tv[0],pv[0]),tv[1]-pv[1],tv[2]-pv[3],tv[3]-pv[2],np.hypot(tv[4],pv[4]))
  for arm,est,alternate in [('T',tv,tq),('P',pv,pq),('T_minus_P',gap,np.subtract(tq,pq))]:
   yield [s,w,u,total or T[s,0]['n'],arm,*alternate,*bounds(est)]
def sensitive():
 # Removing only the largest active post-trough value checks whether a tail can dominate.
 for s,w,u,total in comparisons[:3]:
  h=T[s,u];d=T[s,w];e=bias(s)
  for k in (0,1,2,3,4):
   kept=h['n']-k
   lower=(h['n']*(h['level']-e)-k*(h['level_max']+10*e))/kept
   upper=(h['n']*(h['level']+e)-k*(h['level_min']-10*e))/kept
   # For k=1 deleting the highest value is fully bounded by the range rounding.
   if k==1:upper=(h['n']*(h['level']+e)-(h['level_max']-10*e))/kept
   yield [s,w,u,k,max(0,lower)-d['level']-e,upper-d['level']+e]
if __name__=='__main__':
 write('rebounds','study trough next active_universe group delta_difference median_level_difference n_min_or_smaller mean_level_difference min max se_max lo95 hi95 lo_bonf4 hi_bonf4',interval())
 write('upper_tail','study trough next deleted_at_next lower upper',sensitive())
