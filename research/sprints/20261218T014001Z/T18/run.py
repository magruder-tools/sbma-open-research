"""Regenerate tables and figure, check inputs, and verify key claims."""
import runpy
from contrast import *
from rebound import T
def run():
 for name in ('contrast','season','counts','rebound','checks','other_trials','figure'):
  runpy.run_path(str(BASE/(name+'.py')),run_name='__main__')
 for db in (R,T):
  for (s,w),d in db.items():
   for attr in ('level','delta'):
    q=[d[attr+'_'+v] for v in ('min','p25','median','p75','max')]
    assert sorted(q)==q and q[0]<=d[attr]<=q[-1]
   if db[s,0]['n']==d['n']:
    assert abs(d['level']-db[s,0]['level']-d['delta'])<3*bias(s)
 def lines(name):
  with (BASE/(name+'.csv')).open() as f:return list(DictReader(f))
 assert abs(two(midpoint)[1]-1.2235)<1e-7
 assert abs(float(lines('midpoint')[-1]['lo95'])-.32844)<1e-5
 assert all(float(d['lo_bonf4'])>0 for d in lines('midpoint') if not (d['study']==A and d['center']=='24'))
 assert sum(int(d['n_certain']) for d in lines('signs')[:2])-R[A,0]['n']==48
 assert max(int(d['n_both_min']) for d in lines('quantile_pairs'))==49
 assert 2.23<float(lines('annual')[1]['lo95'])<2.24
 for d in lines('rebounds'):
  sign=1 if d['group']!='T_minus_P' else -1
  assert all(sign*float(d[x])>0 for x in ['median_level_difference','mean_level_difference','delta_difference'])
 print('Rebuilt T18. Input, schedule contrast, interval and direction checks passed.')
if __name__=='__main__':run()
