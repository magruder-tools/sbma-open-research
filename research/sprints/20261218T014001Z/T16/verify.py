"""Alternative calculations from the printed input rows and output CSVs."""
from csv import DictReader
from pathlib import Path
from math import sqrt
from scipy.stats import t
import numpy as np
base=Path(__file__).resolve().parent
def rows(name):
 with (base/(name+'.csv')).open() as f:return list(DictReader(f))
src={(r['visit'],r['arm'],r['metric']):r for r in rows('measurements')}
arms=('A','P')
assert len(src)==28
# K107 printed p.131 arm-specific 90% intervals. Permit two sources of rounding.
for k,eps,ci in [('walk_m',.11,((-59.6,-34.2),(-63.8,-42.7))),
                 ('increment',.011,((-.23,.62),(-.28,.60))),
                 ('pulse_increment',.11,((-1.7,2.9),(-2.9,2.9)))]:
 for a,expected in zip(arms,ci):
  r=src['144',a,k]
  z=t.interval(.90,87,loc=float(r['change_m']),scale=float(r['change_sd'])/sqrt(88))
  assert np.max(np.abs(np.subtract(z,expected)))<eps
# Blind-end and week-144 aggregate contrasts. Estimate covariance between pre and increment directly.
for r in rows('contrast'):
 visit=r['visit']
 q=[src[visit,a,k] for a in arms for k in ('pre','increment','post')]
 X,Y,Z=np.array([[float(d['change_m']),float(d['change_sd'])**2/float(d['n'])] for d in q]).reshape(2,3,2).sum(axis=0)
 x,y,z=X[0]/2,Y[0]/2,Z[0]/2
 vx,vy,vz=X[1]/4,Y[1]/4,Z[1]/4
 cxy=(vz-vx-vy)/2
 assert abs(x+y-z)<1e-8
 d=x-y
 se=sqrt(vx+vy-2*cxy)
 crit=t.ppf(.975,min(float(t0['n']) for t0 in q)-1)
 assert abs(d-crit*se-float(r['lo95']))<1e-6
 for col in ('fieller_lo95','fieller_hi95'):
  u=float(r[col])
  w=1-u
  assert abs((w*x-u*y)**2-crit**2*(w*w*vx+u*u*vy-2*u*w*cxy))<1e-6
# Baseline adjustment calculated instead on the final value and converted back.
for r in rows('sequence'):
 d=[src[r['visit'],a,r['metric']] for a in arms]
 cov=sum((float(p['n'])-1)*(float(p['baseline_sd'])**2+float(p['final_sd'])**2-float(p['change_sd'])**2)/2 for p in d)
 var=sum((float(p['n'])-1)*float(p['baseline_sd'])**2 for p in d)
 beta=cov/var
 delta=np.subtract(*[float(p['change_m'])+(1-beta)*float(p['baseline_m']) for p in d])
 assert abs(delta-float(r['adjusted_A_minus_P']))<1e-6
for r in rows('subsets'):
 assert float(r['cauchy_lo'])<=float(r['grid_outer_lo'])<=float(r['grid_outer_hi'])<=float(r['cauchy_hi'])
 assert (float(r['cauchy_hi'])<0)==(r['metric']=='walk_m')
for r in rows('quartiles'):
 assert int(r['min_also_post_ge1'])+int(r['possible_universe_n'])==110
for r in rows('ratio'):
 if r['group']!='both':continue
 sums=lambda k,time:sum(float(src['144',a,k][time+'_m']) for a in arms)
 u=sums(r['metric'],'final')*sums('walk_m','baseline')
 v=sums('walk_m','final')*sums(r['metric'],'baseline')
 assert abs(u/v-float(r['ratio']))<1e-6
print('OK. Input arithmetic, dossier intervals, pre/increment contrasts, Fieller roots, sequence adjustment, bounds and pooled ratios verified.')
