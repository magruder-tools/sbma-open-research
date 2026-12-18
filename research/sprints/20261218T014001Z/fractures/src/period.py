"""B08h. Aggregate temporal contrast and a conditional upper bound.
The event intervals overlap in participants. These checks do not estimate a drug effect.
"""
import math
import numpy as np
from scipy.optimize import brentq
from scipy.stats import binom,betabinom
from phase import fr,f,n,save

# 06DB first-phase vs cumulative arms in K105 (56,60), K107 (49), K108 (1).
# Each vector is first early, first delayed, cumulative early, cumulative delayed.
events=np.array([f[i] for i in [0,1,4,5]])
def term(k):return np.array([fr[k][i][1] for i in [0,1,4,5]])
soc=np.array([42,29,136,109])
ae=np.array([380,273,1054,940])
contusion=np.array([16,6,48,29])
series={'fractures':events,'nonfoot':events-term('foot'),
        'nonfoot_nonankle':events-term('foot')-term('ankle'),'foot':term('foot'),
        'any_injury_class':soc,'other_injury_class':soc-events,
        'contusion':contusion,'joint_sprain':np.array([4,4,14,20]),
        'all':ae,'all_except_fracture':ae-events}
def parts(x):
    return x[:2],x[2:]-x[:2]
assert list(parts(events)[1])==[17,21]
rows=[]
for label,v in series.items():
    first,later=parts(v)
    for arm,s,t,n1,n2 in [('early',first[0],later[0],100,98),('delayed',first[1],later[1],99,98),
                          ('total',first.sum(),later.sum(),199,196)]:
        rows.append([label,arm,s,t,s/n1,t/n2/2,t/n2/2*n1/s if s else ''])
save('period_events','series arm first_48 later_96 first_per_entrant later_per_entrant_per_48 later_over_first_nominal',rows)

# Categories 1 and 2 from K102 p. 36. For pooled active, 33 distinct people and 42 codes.
# Every 48-week pooled arm has four events in four people. 11DB adds two active.
pool=33
cum_active_06=pool-f[2]
assert cum_active_06==31
extension_lo=pool-f[6]
extension_hi=cum_active_06
ever_lo=cum_active_06
ever_hi=cum_active_06+f[1]
assert (extension_lo,extension_hi,ever_lo,ever_hi)==(29,31,31,33)
# The early 144-week group has at most 18 memberships and the delayed active group
# at most 17 after subtracting first-phase delayed memberships term by term in the pool.
early_max=n[4]
delayed_max=n[7]-n[4]-n[2]
assert (early_max,delayed_max)==(18,17)
# Two of the early group's foot codes are initially in distinct people. No repeat foot
# term in that arm over the entire study (eight people with eight events).
assert fr['foot'][4]==(8,8)
assert f[0]==fr['foot'][0][1]==2
bounds=[['later_people',extension_lo,extension_hi],['ever_people',ever_lo,ever_hi],
        ['early_later',cum_active_06-delayed_max-f[0],early_max-f[0]],
        ['delayed_later',cum_active_06-early_max,delayed_max],
        ['first_recorded_only_later',ever_lo-4,ever_hi-4]]
save('person_bounds','quantity lower upper',bounds)
# Foot people all in 06DB/07OP. Three ankle people in active pool, one from 11DB.
dropfoot=ever_lo-fr['foot'][7][0]
dropankle=dropfoot-(fr['ankle'][7][0]-fr['ankle'][2][0])
assert (dropfoot,dropankle)==(18,16)
def exact(s,m,q=2):
    # Integer verification at integral q.
    return sum(math.comb(m,j)*q**(m-j) for j in range(s+1))/(1+q)**m
def test(s,m,ratio=2):
    return float(binom.cdf(s,m,1/(1+ratio)))
rows=[]
for name,x,m in [('fractures_min',4,ever_lo),('fractures_mid',4,32),('fractures_max',4,ever_hi),
                  ('looser_lower',4,29),('no_foot',1,dropfoot),('no_foot_or_ankle',1,dropankle),
                  ('contusion',13+4,29+21),('all_injury_class',20+22,47+56),('all_events',76+77,93+96)]:
    assert abs(exact(x,m)-test(x,m))<1e-12
    tipping=brentq(lambda z:test(x,m,z)-.05,0.0001,10)
    for r in [2,2.1,2.25,2.5,3]:
        rows.append([name,x,m,r,1/(1+r),test(x,m,r),tipping])
save('period_person','endpoint first ever_or_minimum later_bound_ratio minimum_first_share lower_tail_upper ratio_at_05',rows)
rows=[]
for added in range(6):
    for m in [31,32,33]:
        rows.append([added,m,test(4+added,m),test(4+added,m+added)])
save('period_tipping','extra_first initial_ever move_to_first newly_observed_first',rows)
# A shared first-detection fraction is a sensitivity, not part of the bound.
rows=[]
for rho in [0,.01,.025,.05,.10,.20]:
    for nblocks in [1,3,7,14,31]:
        domain=[31//nblocks+int(i<31%nblocks) for i in range(nblocks)]
        p=np.array([1.])
        for d in domain:
            x=np.arange(d+1)
            if not rho:t=binom.pmf(x,d,1/3)
            else:
                a=(1/rho-1)/3
                t=betabinom.pmf(x,d,a,2*a)
            p=np.convolve(p,t)
        assert abs(sum(p)-1)<1e-9
        rows.append([rho,nblocks,max(domain),sum(p[:5])])
save('period_clustering','rho hypothetical_groups maximum_size Pr_at_most_4',rows)
# Exposure sensitivities from the numbers of injections, K102 Table 2.7.4.1-6.
a1=[1,1,3,42,1,2,6,91,0,0,0,93]
a2=[1,1,1,139];p2=[0,1,0,140]
assert [sum(x) for x in [a1,a2,p2]]==[240,142,141]
doses=lambda v:sum((i+1)*a for i,a in enumerate(v))
# K105 p.35 one person per arm discontinued after two doses, one active after four.
# K106 p.22 two naive active discontinuations after one and three doses.
trial06=(99*4+2)+(98*4+2)
trial11=1+3+40*4+42*4
assert doses(a2)+doses(p2)==trial06+trial11
later=doses(a1)-doses(a2)
assert (trial06,trial11,later)==(792,332,1521)
save('period_doses','injections_11DB first_injections later_injections crude_codes_ratio_per_injection',
      [[trial11,trial06,later,38/later*trial06/4]])
