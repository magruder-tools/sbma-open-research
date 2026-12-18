"""Independent 1D checks of timing, attenuation and missingness."""
from csv import DictReader
from pathlib import Path
from math import isclose,sqrt
from scipy.stats import t
base=Path(__file__).resolve().parent
def read(stem):
 with (base/(stem+'.csv')).open() as f:return list(DictReader(f))
def equal(a,b,eps=1e-6):
 assert abs(float(a)-float(b))<eps,(a,b)
x=read('ranges')
assert len(x)==21 and all(int(d['options_truncated'])>=1 for d in x)
for r in x:
 if r['metric']=='FRS' and r['week'] in ('48','72','96'):
  expected={48:-15,72:-4,96:-65}[int(r['week'])]
  for k in ('P_sum_lo','P_sum_hi'):equal(r[k],expected)
shape=read('correlation')[0]
equal(shape['midpoint_best_vs_line'],((15-4)-(4-65))/(2*98))
equal(shape['min_after_one_deletion'],(72-12-7-22)/(2*97))
for r in read('tipping'):
 n=98-int(r['missing_extension'])
 N=n+int(r['missing_all'])
 s=int(r['sum144'])
 start={'A':-39,'P':-15}[r['arm']]
 equal((s+(N-n)*float(r['needed_cumulative_all']))/N,3*float(r['goal_per48']))
 equal((s-start+(98-n)*float(r['needed_cumulative_extension']))/98,2*float(r['goal_per48']))
 if r['comparison']=='later_placebo':
  assert float(r['needed_cumulative_extension'])< -25
  if r['arm']=='P':assert float(r['mean_final_score_max_all'])<0
for r in read('levels'):assert float(r['later_loss_min'])>0
# Source confidence intervals at 144 weeks, approximate because means were rounded.
for r in read('visits'):
 if r['metric']=='FRS' and r['week']=='144':
  n=int(r['n'])
  low,high=t.interval(.95,n-1,loc=float(r['change_m']),scale=float(r['change_sd'])/sqrt(n))
  expected=-1.8 if r['arm']=='A' else -1.6
  assert abs(low-expected)<.1 and abs(high+.5)<.1
print('OK. Truncated-p fits, corresponding 98-person midperiod, missing-score tipping, endpoint levels, nominal intervals.')
